"""Per-process bulk ledger: who changed each molecule, by how much, and when.

Every biological process in v2ecoli returns its bulk update from
``invoke()`` as ``(index, delta)`` pairs before the composite reconciles and
applies them. :class:`LedgerRecorder` wraps ``invoke`` on the v2ecoli process
base classes, so each writer's deltas are recorded *before* they are summed
with anyone else's. Nothing in the model changes; the recorder only reads.

The ledger is verified, not trusted: the run proceeds in chunks, the full bulk
count array is snapshotted after each chunk, and ``initial + recorded deltas``
must reproduce every snapshot exactly. The result is stored in ``meta.json``.

Run it with::

    python -m v2ecoli.browser.ledger --cache out/cache --duration 2700 \\
        --out out/browser/runs/basal_seed0

It also records the *order* of things within each tick:

* every process call, in sequence (``invoke_*``);
* every point where accumulated updates were applied to the bulk store
  (a "batch"), detected by watching the counts change between calls. The
  change at each batch must equal the sum of the deltas recorded since the
  previous batch -- checked exactly, per batch, and stored as ``verified``;
* for partitioned processes, what each requester asked for and what the
  allocator granted, per molecule (``req_*`` / ``grant_*``);
* unique molecules (active ribosomes, RNAP, RNAs, replisomes, genes, ...):
  how many entries each process created (``add``) and removed (``delete``)
  per tick (``uniq_*``). Verified like bulk: the initial number of active
  entries plus creations minus removals must equal the live number at every
  checkpoint.

Output directory:
    meta.json    run provenance, writers, bulk ids, closure verification,
                 batch verification summary
    ledger.npz   the deltas, grouped by molecule (CSR: ``offsets`` into
                 ``tick`` / ``writer`` / ``delta`` / ``batch``), the tick
                 times, checkpoint snapshots, the batch and invoke tables, and
                 requests / grants (each grouped by molecule the same way)
    parquet/     the standard v2ecoli parquet emitter output for the same run
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import os
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

LEDGER_VERSION = 3   # 2: invoke order, verified batches, requests/grants; 3: unique molecules


def _process_classes():
    import v2ecoli.library.ecoli_step as es
    import v2ecoli.steps.base as sb
    return (es.EcoliStep, es.EcoliProcess, sb.V2Step)


def _sparse(pairs):
    """``[(index, value), ...]`` (scalars or arrays) -> (unique idx, summed values)."""
    idx_parts, val_parts, bad = [], [], 0
    for item in pairs:
        try:
            idx, val = item
        except (TypeError, ValueError):
            bad += 1
            continue
        idx = np.atleast_1d(np.asarray(idx))
        if idx.dtype == bool:
            idx = np.nonzero(idx)[0]
        val = np.broadcast_to(np.asarray(val), idx.shape)
        idx_parts.append(idx.astype(np.int64, copy=False))
        val_parts.append(val)
    if not idx_parts:
        return np.zeros(0, np.int64), np.zeros(0), bad
    idx = np.concatenate(idx_parts)
    val = np.concatenate(val_parts).astype(np.float64, copy=False)
    if idx.size == 0:
        return np.zeros(0, np.int64), np.zeros(0), bad
    uniq, inv = np.unique(idx, return_inverse=True)
    return uniq, np.bincount(inv, weights=val, minlength=uniq.size), bad


class _Rows:
    """Append-only columnar buffer."""

    def __init__(self, **dtypes):
        self.dtypes = dtypes
        self.parts = {k: [] for k in dtypes}
        self.n = 0

    def add(self, **cols):
        n = None
        for k, v in cols.items():
            v = np.asarray(v, dtype=self.dtypes[k])
            n = v.size if v.ndim else n
            self.parts[k].append(v)
        n = max(np.size(v) for v in cols.values())
        for k in cols:   # broadcast scalars
            if self.parts[k][-1].ndim == 0:
                self.parts[k][-1] = np.full(n, self.parts[k][-1], dtype=self.dtypes[k])
        self.n += n

    def arrays(self):
        return {k: (np.concatenate(v) if v else np.zeros(0, self.dtypes[k]))
                for k, v in self.parts.items()}


def writer_label(path: tuple) -> str:
    """"agents/0/ecoli-polypeptide-elongation_evolver" -> "polypeptide elongation"."""
    name = str(path[-1])
    for pre in ("ecoli-",):
        if name.startswith(pre):
            name = name[len(pre):]
    for suf in ("_evolver",):
        if name.endswith(suf):
            name = name[: -len(suf)]
    return name.replace("-", " ").replace("_", " ")


def _find_cell(state: dict):
    """The single cell's (agent id, agent state) under ``agents``."""
    agents = state.get("agents") or {}
    for aid, s in agents.items():
        if isinstance(s, dict) and "bulk" in s:
            return aid, s
    return None, None


def _walk_instances(node, path=()):
    if isinstance(node, dict):
        if "instance" in node and ("address" in node or "_type" in node):
            yield path, node["instance"], node
            return
        for k, v in node.items():
            yield from _walk_instances(v, path + (str(k),))


def _unique_count_of(update) -> tuple[int, int]:
    """(entries added, entries deleted) in one unique-store update."""
    if not isinstance(update, dict):
        return 0, 0
    added = 0
    add = update.get("add")
    if isinstance(add, dict) and add:
        first = next(iter(add.values()))
        added = int(np.size(first, 0)) if np.ndim(first) else 1
    elif isinstance(add, (list, tuple)):
        added = len(add)
    deleted = 0
    dele = update.get("delete")
    if dele is not None:
        arr = np.atleast_1d(np.asarray(dele))
        if arr.dtype == bool:
            deleted = int(arr.sum())
        elif arr.size:
            deleted = int(np.unique(arr).size)
    return added, deleted


class LedgerRecorder:
    """Record every process's bulk deltas, attributed to its composite path."""

    def __init__(self, comp):
        self.comp = comp
        aid, cell = _find_cell(comp.state)
        if cell is None:
            raise RuntimeError("no cell with a bulk store under 'agents'")
        self.agent_id = aid
        self.bulk_ids = [str(i) for i in cell["bulk"]["id"]]
        self.n_bulk = len(self.bulk_ids)
        self.writers: list[tuple] = []
        self._writer_of: dict[int, int] = {}
        self.unique_types = sorted(k for k, v in (cell.get("unique") or {}).items()
                                   if getattr(v, "dtype", None) is not None)
        self._uports: dict[int, dict[str, int]] = {}    # writer -> {port: unique type idx}
        for path, inst, node in _walk_instances(cell, ("agents", aid)):
            w = len(self.writers)
            self._writer_of[id(inst)] = w
            self.writers.append(path)
            ports = {}
            for port, target in (node.get("outputs") or {}).items():
                if (isinstance(target, (list, tuple)) and len(target) == 2
                        and target[0] == "unique" and target[1] in self.unique_types):
                    ports[port] = self.unique_types.index(target[1])
            if ports:
                self._uports[w] = ports
        # tick bookkeeping: one tick per distinct global_time seen
        self.times: list[float] = []
        self._last_time = None
        # accumulated rows (chunks of arrays)
        self._tick, self._writer, self._idx, self._delta = [], [], [], []
        self._chunk_batch: list[int] = []      # batch id per delta chunk (-1 = pending)
        self.n_rows = 0
        self.non_integral = 0
        self.unparsed = 0
        self._orig = {}
        # order within a tick
        self.invokes = _Rows(tick=np.int32, seq=np.int16, writer=np.int16)
        self._seq_tick, self._seq = None, 0
        # applied-update batches, detected by the bulk counts changing
        self.batches: list[dict] = []
        self._last_counts = self.bulk_counts()
        self._pending_net = np.zeros(self.n_bulk, np.int64)
        self._pending_writers: dict[int, None] = {}
        self._pending_first_chunk = 0
        # partitioned processes: requests and grants per molecule
        self.requests = _Rows(tick=np.int32, writer=np.int16, idx=np.int32, amount=np.int64)
        self.grants = _Rows(tick=np.int32, writer=np.int16, proc=np.int16, idx=np.int32, amount=np.int64)
        self.grant_procs: list[str] = []
        # unique molecules: entries created / removed per writer per tick
        self.uniq = _Rows(tick=np.int32, writer=np.int16, utype=np.int8,
                          added=np.int64, removed=np.int64)

    # -- hooking -------------------------------------------------------------

    def install(self):
        rec = self
        for cls in _process_classes():
            orig = cls.__dict__.get("invoke")
            if orig is None:
                continue
            self._orig[cls] = orig

            def make(orig):
                def invoke(inst, *a, **k):
                    w = rec._writer_of.get(id(inst))
                    if w is not None:
                        rec._check_batch()
                        rec._log_invoke(w)
                    out = orig(inst, *a, **k)
                    if w is not None:
                        upd = getattr(out, "update", None)
                        if isinstance(upd, dict):
                            if upd.get("bulk"):
                                rec._record(w, upd["bulk"])
                            req = upd.get("request")
                            if isinstance(req, dict) and isinstance(req.get("bulk"), list):
                                rec._record_request(w, req["bulk"])
                            alloc = upd.get("allocate")
                            if isinstance(alloc, dict) and alloc:
                                rec._record_grants(w, inst, alloc)
                            for port, ut in rec._uports.get(w, {}).items():
                                if port in upd:
                                    a_, d_ = _unique_count_of(upd[port])
                                    if a_ or d_:
                                        rec.uniq.add(tick=rec._now(), writer=w, utype=ut,
                                                     added=a_, removed=d_)
                    return out
                return invoke
            cls.invoke = make(orig)
        return self

    def uninstall(self):
        for cls, orig in self._orig.items():
            cls.invoke = orig
        self._orig.clear()

    def __enter__(self):
        return self.install()

    def __exit__(self, *exc):
        self.uninstall()

    # -- recording -----------------------------------------------------------

    def _now(self) -> int:
        t = float(self.comp.state.get("global_time", 0.0))
        if t != self._last_time:
            self.times.append(t)
            self._last_time = t
        return len(self.times) - 1

    def _log_invoke(self, w: int):
        tick = self._now()
        if tick != self._seq_tick:
            self._seq_tick, self._seq = tick, 0
        self.invokes.add(tick=tick, seq=self._seq, writer=w)
        self._seq += 1

    def _check_batch(self):
        """If the bulk counts changed since the last look, a batch of updates
        was applied: close it, and verify it equals the deltas recorded since."""
        aid, cell = _find_cell(self.comp.state)
        if cell is None or aid != self.agent_id:
            return
        cur = np.asarray(cell["bulk"]["count"])
        if np.array_equal(cur, self._last_counts):
            return
        diff = cur.astype(np.int64) - self._last_counts
        verified = bool(np.array_equal(diff, self._pending_net))
        bid = len(self.batches)
        self.batches.append({
            "tick": self._seq_tick if self._seq_tick is not None else 0,
            "after_seq": self._seq,            # applied before the call with this seq
            "writers": list(self._pending_writers),
            "verified": verified,
            "n_species": int(np.count_nonzero(diff)),
        })
        for c in range(self._pending_first_chunk, len(self._chunk_batch)):
            self._chunk_batch[c] = bid
        self._pending_first_chunk = len(self._chunk_batch)
        self._pending_net[:] = 0
        self._pending_writers = {}
        self._last_counts = cur.astype(np.int64).copy()

    def flush_batch(self):
        self._check_batch()

    def _record_request(self, w: int, pairs):
        uniq, summed, bad = _sparse(pairs)
        self.unparsed += bad
        keep = summed != 0
        if keep.any():
            self.requests.add(tick=self._now(), writer=w, idx=uniq[keep], amount=np.rint(summed[keep]))

    def _record_grants(self, w: int, inst, alloc: dict):
        mol_idx = getattr(inst, "molecule_idx", None)
        tick = self._now()
        for proc, d in alloc.items():
            arr = np.asarray(d.get("bulk") if isinstance(d, dict) else d)
            if arr.ndim != 1 or not arr.size:
                continue
            nz = np.nonzero(arr)[0]
            if not nz.size:
                continue
            if proc not in self.grant_procs:
                self.grant_procs.append(proc)
            bulk_idx = np.asarray(mol_idx)[nz] if mol_idx is not None else nz
            self.grants.add(tick=tick, writer=w, proc=self.grant_procs.index(proc),
                            idx=bulk_idx, amount=arr[nz])

    def _record(self, w: int, bulk_update):
        uniq, summed, bad = _sparse(bulk_update)
        self.unparsed += bad
        if not uniq.size:
            return
        rounded = np.rint(summed)
        self.non_integral += int(np.count_nonzero(np.abs(summed - rounded) > 1e-9))
        keep = rounded != 0
        if not keep.any():
            return
        n = int(keep.sum())
        tick = self._now()
        self._tick.append(np.full(n, tick, dtype=np.int32))
        self._writer.append(np.full(n, w, dtype=np.int16))
        self._idx.append(uniq[keep].astype(np.int32))
        self._delta.append(rounded[keep].astype(np.int64))
        self._chunk_batch.append(-1)
        np.add.at(self._pending_net, uniq[keep], rounded[keep].astype(np.int64))
        self._pending_writers[w] = None
        self.n_rows += n

    # -- results -------------------------------------------------------------

    def unique_counts(self) -> np.ndarray | None:
        """Live number of active entries per unique type (``_entryState``)."""
        aid, cell = _find_cell(self.comp.state)
        if cell is None or aid != self.agent_id:
            return None
        u = cell.get("unique") or {}
        out = []
        for t in self.unique_types:
            arr = u.get(t)
            names = getattr(getattr(arr, "dtype", None), "names", None) or ()
            out.append(int(np.asarray(arr["_entryState"]).sum()) if "_entryState" in names
                       else int(np.size(arr, 0)) if arr is not None else 0)
        return np.asarray(out, np.int64)

    def bulk_counts(self) -> np.ndarray | None:
        aid, cell = _find_cell(self.comp.state)
        if cell is None or aid != self.agent_id:
            return None
        return np.asarray(cell["bulk"]["count"], dtype=np.int64).copy()

    def arrays(self):
        cat = lambda parts, dt: np.concatenate(parts) if parts else np.zeros(0, dt)
        return (cat(self._tick, np.int32), cat(self._writer, np.int16),
                cat(self._idx, np.int32), cat(self._delta, np.int64))

    def batch_per_row(self) -> np.ndarray:
        if not self._idx:
            return np.zeros(0, np.int32)
        return np.concatenate([np.full(len(c), b, np.int32)
                               for c, b in zip(self._idx, self._chunk_batch)])

    def net_since_start(self, upto_rows: int) -> np.ndarray:
        _, _, idx, delta = self.arrays()
        return np.bincount(idx[:upto_rows], weights=delta[:upto_rows],
                           minlength=self.n_bulk).astype(np.int64)


# --------------------------------------------------------------------------- #
# running
# --------------------------------------------------------------------------- #

def _git_commit() -> str | None:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
    except Exception:
        return None


def _atomic_write_json(path: Path, obj):
    fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    with os.fdopen(fd, "w") as fh:
        json.dump(obj, fh, indent=1)
    with open(tmp) as fh:
        json.load(fh)
    os.replace(tmp, path)


def record_run(cache_dir, out_dir, duration=2700.0, seed=0, chunk=60.0,
               parquet=True, log=print, build=None, generation=1, agent_id="1",
               extra_meta=None) -> dict:
    """Run the baseline cell with the ledger recorder; write ``out_dir``.

    Stops at ``duration`` seconds or at division, whichever comes first.
    Returns the meta dict (also written to ``meta.json``).

    ``build`` (optional) returns the composite to record, and is called inside
    the parquet-emitter context so the emitter attaches to it -- used to replay
    one generation of an existing lineage from its saved state (see
    ``scripts/replay_generation.py``). ``generation`` / ``agent_id`` label the
    parquet partition; ``extra_meta`` is merged into ``meta.json``.
    """
    from v2ecoli import build_composite
    from v2ecoli.browser.name_index import file_sha256

    cache_dir, out_dir = Path(cache_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if (out_dir / "meta.json").exists():
        raise FileExistsError(f"{out_dir} already holds a recorded run")

    emit_ctx = None
    if parquet:
        from v2ecoli.composites._helpers import parquet_emitter
        emit_ctx = parquet_emitter(out_dir=str(out_dir / "parquet"),
                                   experiment_id=out_dir.name, lineage_seed=seed,
                                   generation=generation, agent_id=agent_id)
        emit = emit_ctx.__enter__()
    try:
        # without parquet, build with the null emitter: the default emitter would
        # otherwise write a stray config file under <workspace>/.pbg/parquet-runs
        if build is not None:
            comp = build()
        else:
            # the model's defaults, as any other run gets them: an Explorer recording shows what
            # the model records, nothing more
            comp = build_composite("ecoli_baseline", cache_dir=str(cache_dir), seed=seed,
                                   **({} if parquet else {"emitter": "null"}))
        if parquet:
            emit.bind(comp)
        rec = LedgerRecorder(comp)
        initial = rec.bulk_counts()
        u_initial = rec.unique_counts()
        checkpoints = [(0.0, 0, initial)]          # (time, rows so far, counts)
        u_checkpoints = [(0, u_initial)]           # (unique rows so far, active counts)
        divided = False
        t0 = time.time()
        with rec:
            done = 0.0
            while done < duration - 1e-9:
                step = min(chunk, duration - done)
                try:
                    comp.run(step)
                except Exception as exc:        # division can surface as an error (as in the
                    msg = str(exc)               # multigen runner); anything else is real
                    if "divide" in msg.lower() or "_add" in msg or "_remove" in msg \
                            or not (comp.state.get("agents") or {}):
                        divided = True
                        log(f"  division during chunk ending t={done + step:.0f}s; stopping")
                        rec.flush_batch()
                        break
                    raise
                done += step
                rec.flush_batch()
                counts = rec.bulk_counts()
                if counts is None:
                    divided = True
                    log(f"  division during chunk ending t={done:.0f}s; stopping")
                    break
                checkpoints.append((float(comp.state.get("global_time", done)), rec.n_rows, counts))
                u_checkpoints.append((rec.uniq.n, rec.unique_counts()))
                log(f"  t={done:6.0f}s  rows={rec.n_rows:,}  wall={time.time() - t0:.0f}s")
    finally:
        if emit_ctx is not None:
            emit_ctx.__exit__(None, None, None)

    # ---- verify: initial + recorded deltas == every snapshot ---------------
    tick, writer, idx, delta = rec.arrays()
    closure = []
    for t, rows, counts in checkpoints[1:]:
        recon = initial + rec.net_since_start(rows)
        bad = np.nonzero(recon != counts)[0]
        closure.append({"time": t, "rows": int(rows), "mismatched_species": int(bad.size),
                        "examples": [rec.bulk_ids[i] for i in bad[:10]]})
    closed = all(c["mismatched_species"] == 0 for c in closure)

    # ---- verify unique molecules the same way ------------------------------
    uq = rec.uniq.arrays()
    u_closure = []
    for (t, _, _), (rows, ucounts) in zip(checkpoints[1:], u_checkpoints[1:]):
        net = np.bincount(uq["utype"][:rows].astype(np.int64),
                          weights=(uq["added"][:rows] - uq["removed"][:rows]),
                          minlength=len(rec.unique_types)).astype(np.int64)
        bad = np.nonzero(u_initial + net != ucounts)[0]
        u_closure.append({"time": t, "mismatched_types": int(bad.size),
                          "examples": {rec.unique_types[i]: {"expected": int(u_initial[i] + net[i]),
                                                             "actual": int(ucounts[i])} for i in bad[:5]}})
    u_closed = all(c["mismatched_types"] == 0 for c in u_closure)

    # ---- store, grouped by molecule ----------------------------------------
    def by_molecule(mol_idx):
        order = np.argsort(mol_idx, kind="stable")   # stable keeps time order
        per = np.bincount(mol_idx, minlength=rec.n_bulk)
        return order, np.concatenate([[0], np.cumsum(per)]).astype(np.int64)

    order, offsets = by_molecule(idx)
    batch = rec.batch_per_row()
    req, grt = rec.requests.arrays(), rec.grants.arrays()
    r_order, r_off = by_molecule(req["idx"])
    g_order, g_off = by_molecule(grt["idx"])
    inv = rec.invokes.arrays()
    b = rec.batches
    tmp = out_dir / "ledger.tmp.npz"
    np.savez_compressed(
        tmp,
        offsets=offsets, tick=tick[order], writer=writer[order], delta=delta[order],
        batch=batch[order],
        batch_tick=np.asarray([x["tick"] for x in b], np.int32),
        batch_after_seq=np.asarray([x["after_seq"] for x in b], np.int16),
        batch_verified=np.asarray([x["verified"] for x in b], bool),
        invoke_tick=inv["tick"], invoke_seq=inv["seq"], invoke_writer=inv["writer"],
        req_offsets=r_off, req_tick=req["tick"][r_order], req_writer=req["writer"][r_order],
        req_amount=req["amount"][r_order],
        grant_offsets=g_off, grant_tick=grt["tick"][g_order], grant_writer=grt["writer"][g_order],
        grant_proc=grt["proc"][g_order], grant_amount=grt["amount"][g_order],
        uniq_tick=uq["tick"], uniq_writer=uq["writer"], uniq_type=uq["utype"],
        uniq_added=uq["added"], uniq_removed=uq["removed"], uniq_initial=u_initial,
        uniq_checkpoint_counts=np.stack([c[1] for c in u_checkpoints]),
        times=np.asarray(rec.times, dtype=np.float64),
        initial=initial,
        checkpoint_times=np.asarray([c[0] for c in checkpoints], dtype=np.float64),
        checkpoint_counts=np.stack([c[2] for c in checkpoints]),
    )
    os.replace(tmp, out_dir / "ledger.npz")

    meta = {
        "ledger_version": LEDGER_VERSION,
        "created": _dt.datetime.now().isoformat(timespec="seconds"),
        "git_commit": _git_commit(),
        "cache_dir": str(cache_dir.resolve()),
        "sim_data_sha256": file_sha256(cache_dir / "simData.cPickle"),
        "seed": seed,
        "generation": generation,
        "parquet_agent_id": agent_id if parquet else None,
        "requested_duration_s": duration,
        "simulated_s": float(checkpoints[-1][0]),
        "divided": divided,
        "agent_id": rec.agent_id,
        "n_ticks": len(rec.times),
        "n_rows": int(rec.n_rows),
        "writers": [{"path": "/".join(p), "label": writer_label(p)} for p in rec.writers],
        "bulk_ids": rec.bulk_ids,
        "closure": {"verified": closed, "checkpoints": closure},
        "non_integral_deltas": rec.non_integral,
        "unparsed_update_items": rec.unparsed,
        "parquet_dir": str((out_dir / "parquet").resolve()) if parquet else None,
        "batches": {
            "n": len(b),
            "verified": int(sum(x["verified"] for x in b)),
            "unassigned_rows": int((batch < 0).sum()),
        },
        "grant_procs": rec.grant_procs,
        "unique_types": rec.unique_types,
        "unique_closure": {"verified": u_closed, "checkpoints": u_closure},
    }
    meta.update(extra_meta or {})
    _atomic_write_json(out_dir / "meta.json", meta)
    return meta


def main(argv=None):
    p = argparse.ArgumentParser(description="Record a per-process bulk ledger for one cell")
    p.add_argument("--cache", required=True)
    p.add_argument("--out", required=True, help="new output directory for this run")
    p.add_argument("--duration", type=float, default=2700.0, help="seconds (stops early at division)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--chunk", type=float, default=60.0, help="seconds between verification snapshots")
    p.add_argument("--no-parquet", action="store_true", help="skip the standard parquet emitter output")
    a = p.parse_args(argv)
    meta = record_run(a.cache, a.out, a.duration, a.seed, a.chunk, parquet=not a.no_parquet)
    c = meta["closure"]
    print(f"recorded {meta['simulated_s']:.0f}s, {meta['n_rows']:,} rows, "
          f"{len(meta['writers'])} writers; divided={meta['divided']}; "
          f"closure verified={c['verified']} over {len(c['checkpoints'])} checkpoints; "
          f"batches verified {meta['batches']['verified']}/{meta['batches']['n']}; "
          f"unique molecules verified={meta['unique_closure']['verified']}")


if __name__ == "__main__":
    main()
