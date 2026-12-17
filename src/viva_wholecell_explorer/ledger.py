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

    python -m viva_wholecell_explorer.ledger --cache out/cache --duration 2700 \\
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
from collections.abc import Mapping

LEDGER_VERSION = 4   # 2: invoke order, verified batches, requests/grants; 3: unique molecules; 4: every tick checked


def _process_classes():
    # every class that exists in the code being recorded (an exact replay records an older
    # commit's model, which may predate one of them)
    import v2ecoli.library.ecoli_step as es
    import v2ecoli.steps.base as sb
    return tuple(c for c in (getattr(es, "EcoliStep", None), getattr(es, "EcoliProcess", None),
                             getattr(sb, "V2Step", None)) if c is not None)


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


def _find_cell(state: dict, agent_id: "str | None" = None):
    """The cell's (agent id, agent state) under ``agents``: ``agent_id``'s, else the first."""
    agents = state.get("agents") or {}
    if agent_id is not None:
        s = agents.get(agent_id)
        return (agent_id, s) if isinstance(s, Mapping) and "bulk" in s else (None, None)
    for aid, s in agents.items():
        if isinstance(s, Mapping) and "bulk" in s:
            return aid, s
    return None, None


def _walk_instances(node, path=()):
    if isinstance(node, Mapping):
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
    """Record every process's bulk deltas, attributed to its composite path.

    ``HOOK`` is the method each process's call goes through (v2ecoli's ``invoke``); a subclass for
    another framework names its own and the classes to hook (``_hook_classes``)."""

    HOOK = "invoke"

    def _hook_classes(self):
        return _process_classes()

    def __init__(self, comp, agent_id: "str | None" = None):
        self.comp = comp
        aid, cell = _find_cell(comp.state, agent_id)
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
        # every tick checked: the counts the recorded changes add up to, kept as they are recorded,
        # compared with the cell's own after each tick (``check_tick``): bulk and unique molecules
        self._recon = None if self._last_counts is None else self._last_counts.astype(np.int64).copy()
        u0 = self.unique_counts()
        self._u_recon = None if u0 is None else u0.astype(np.int64).copy()
        self._open_tick = None          # the tick whose calls are under way
        self._checked = -1              # the last tick checked
        self.tick_checks = _Rows(tick=np.int32, bulk=np.int8, unique=np.int8)
        self.tick_failures: list[dict] = []

    # -- hooking -------------------------------------------------------------

    def install(self):
        rec = self
        hook = self.HOOK
        active: set = set()             # instances inside a hooked call: only the outermost one records
        for cls in self._hook_classes():
            orig = cls.__dict__.get(hook)
            if orig is None:
                continue
            self._orig[cls] = orig

            def make(orig):
                def invoke(inst, *a, **k):
                    w = rec._writer_of.get(id(inst))
                    if w is not None and id(inst) in active:     # a subclass calling its parent's: counted once
                        return orig(inst, *a, **k)
                    if w is not None:
                        rec._check_batch()
                        rec._tick_boundary()
                        rec._log_invoke(w)
                        active.add(id(inst))
                    try:
                        out = orig(inst, *a, **k)
                    finally:
                        active.discard(id(inst))
                    if w is not None:
                        # the update: returned as a dict (vivarium-core), or carried as .update (v2ecoli)
                        upd = out if isinstance(out, dict) else getattr(out, "update", None)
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
                                        if rec._u_recon is not None:
                                            rec._u_recon[ut] += a_ - d_
                    return out
                return invoke
            setattr(cls, hook, make(orig))
        return self

    def uninstall(self):
        for cls, orig in self._orig.items():
            setattr(cls, self.HOOK, orig)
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
        aid, cell = _find_cell(self.comp.state, self.agent_id)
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

    def _tick_boundary(self):
        """At a process call: if it opens a new tick, the one before has finished -- check it."""
        tick = self._now()
        if self._open_tick is not None and tick != self._open_tick:
            self.check_tick(self._open_tick)
        self._open_tick = tick

    def check_tick(self, tick: "int | None" = None) -> bool:
        """After ``tick`` has finished (its updates applied): the cell's counts must equal the
        initial counts plus every change recorded so far, for bulk and unique molecules. Records
        one pass/fail per tick (checked once); False if the cell is gone."""
        tick = self._open_tick if tick is None else tick
        if tick is None or tick <= self._checked:
            return True
        cur, ucur = self.bulk_counts(), self.unique_counts()
        if cur is None:
            return False
        ok_b = self._recon is not None and bool(np.array_equal(cur, self._recon))
        ok_u = self._u_recon is None or ucur is None or bool(np.array_equal(ucur, self._u_recon))
        self.tick_checks.add(tick=tick, bulk=int(ok_b), unique=int(ok_u))
        if (not ok_b or not ok_u) and len(self.tick_failures) < 20:
            bad = [] if ok_b else np.nonzero(cur != self._recon)[0][:10]
            ubad = [] if ok_u else np.nonzero(ucur != self._u_recon)[0][:5]
            self.tick_failures.append({"tick": int(tick), "time": float(self.times[tick]),
                                       "bulk_mismatched": [self.bulk_ids[i] for i in bad],
                                       "unique_mismatched": [self.unique_types[i] for i in ubad]})
        self._checked = tick
        return True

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
        if self._recon is not None:
            np.add.at(self._recon, uniq[keep], rounded[keep].astype(np.int64))
        self._pending_writers[w] = None
        self.n_rows += n

    # -- results -------------------------------------------------------------

    def unique_counts(self) -> np.ndarray | None:
        """Live number of active entries per unique type (``_entryState``)."""
        aid, cell = _find_cell(self.comp.state, self.agent_id)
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
        aid, cell = _find_cell(self.comp.state, self.agent_id)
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
    with open(tmp, encoding="utf-8") as fh:
        json.load(fh)
    os.replace(tmp, path)


class Recording:
    """A ledger recording of one composite, driven by whoever runs it: ``record_run``'s own
    loop, or the multigen runner's generation loop (``scripts/replay_generation.py``). Call
    ``checkpoint()`` after each stretch of simulated time, ``division()`` when the cell
    divided mid-stretch, and ``finish()`` to verify and write ``ledger.npz`` + ``meta.json``."""

    def __init__(self, comp, log=print, agent_id: "str | None" = None, recorder=None):
        self.comp, self.log = comp, log
        self.rec = (recorder or LedgerRecorder)(comp, agent_id)
        self.initial = self.rec.bulk_counts()
        self.u_initial = self.rec.unique_counts()
        self.checkpoints = [(0.0, 0, self.initial)]       # (time, rows so far, counts)
        self.u_checkpoints = [(0, self.u_initial)]        # (unique rows so far, active counts)
        self.divided = False
        self.t0 = time.time()
        # the simulated time it started at: 0 for a runner's generation (each generation's clock
        # restarts), the time since the lineage began for a workbench run's (one clock throughout)
        self.start_s = float(comp.state.get("global_time", 0.0) or 0.0)

    def __enter__(self):
        self.rec.__enter__()
        return self

    def __exit__(self, *exc):
        return self.rec.__exit__(*exc)

    def checkpoint(self, done: float) -> bool:
        """After a stretch ending at ``done`` s: store the counts. False if the cell is gone."""
        rec = self.rec
        rec.flush_batch()
        counts = rec.bulk_counts()
        if counts is None:
            self.division(done)
            return False
        rec.check_tick()                  # the stretch's last tick has finished
        self.checkpoints.append((float(self.comp.state.get("global_time", done)), rec.n_rows, counts))
        self.u_checkpoints.append((rec.uniq.n, rec.unique_counts()))
        self.log(f"  t={done:6.0f}s  rows={rec.n_rows:,}  wall={time.time() - self.t0:.0f}s")
        return True

    def division(self, done: float):
        if not self.divided:
            self.rec.flush_batch()
            self.divided = True
            self.log(f"  division during chunk ending t={done:.0f}s; stopping")

    def finish(self, out_dir, *, cache_dir, seed, generation, agent_id, duration,
               parquet_dir=None, extra_meta=None) -> dict:
        """Verify the recording against its checkpoints and write it to ``out_dir``."""
        from viva_wholecell_explorer.name_index import file_sha256
        rec, initial, u_initial = self.rec, self.initial, self.u_initial
        checkpoints, u_checkpoints, divided = self.checkpoints, self.u_checkpoints, self.divided
        cache_dir, out_dir = Path(cache_dir), Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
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
        tc = rec.tick_checks.arrays()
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
            tick_check_tick=tc["tick"], tick_check_bulk=tc["bulk"], tick_check_unique=tc["unique"],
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
            # where the build lists each gene, unit, protein and factor: a later build with the same layout reads
            # this run's per-gene records (a rebuild writes a different file even from the same inputs)
            "layout": build_layout(cache_dir),
            "seed": seed,
            "generation": generation,
            "parquet_agent_id": agent_id if parquet_dir else None,
            "requested_duration_s": duration,
            "simulated_s": float(checkpoints[-1][0]) - (self.start_s if len(checkpoints) > 1 else 0.0),
            "start_time_s": self.start_s,
            "divided": divided,
            "agent_id": rec.agent_id,
            "n_ticks": len(rec.times),
            "n_rows": int(rec.n_rows),
            "writers": [{"path": "/".join(p), "label": writer_label(p)} for p in rec.writers],
            "bulk_ids": rec.bulk_ids,
            "closure": {"verified": closed, "checkpoints": closure},
            "non_integral_deltas": rec.non_integral,
            "unparsed_update_items": rec.unparsed,
            "parquet_dir": str(Path(parquet_dir).resolve()) if parquet_dir else None,
            "batches": {
                "n": len(b),
                "verified": int(sum(x["verified"] for x in b)),
                "unassigned_rows": int((batch < 0).sum()),
            },
            "grant_procs": rec.grant_procs,
            "unique_types": rec.unique_types,
            "unique_closure": {"verified": u_closed, "checkpoints": u_closure},
            # every tick checked (``LedgerRecorder.check_tick``): the tick a cell divided in is not,
            # as it never finished
            "tick_checks": {"n": int(tc["tick"].size), "bulk_failed": int((tc["bulk"] == 0).sum()),
                            "unique_failed": int((tc["unique"] == 0).sum()),
                            "last_tick": int(tc["tick"].max()) if tc["tick"].size else None,
                            "failures": rec.tick_failures},
        }
        meta.update(extra_meta or {})
        _atomic_write_json(out_dir / "meta.json", meta)
        return meta


def record_options(family) -> dict:
    """What a recording of a model ``family`` can turn on (its builder's ``RECORD``): {"options": [...], "media": bool,
    "conditions": {"cache", "build"} or None}; nothing when the model declares none. Only the family's own builder:
    another family that draws with this one's panels (the ParCa lineage) records with its own recorder, which takes
    none of these."""
    import importlib
    import importlib.util
    name = f"viva_wholecell_explorer_builders.{family}.whole_cell"
    rec = (getattr(importlib.import_module(name), "RECORD", None) if family and importlib.util.find_spec(name) else None) or {}
    return {"options": list(rec.get("options") or []), "media": bool(rec.get("media")),
            "conditions": rec.get("conditions") or None}


def resolve_options(family, keys) -> dict:
    """The recording options ``keys`` of a model ``family``, as the recorder applies them: the store paths to keep,
    the model's own settings, and each option's key and label (said in meta.json). An option the model does not
    declare is refused (ValueError)."""
    decl = {o["key"]: o for o in record_options(family)["options"]}
    unknown = [k for k in keys if k not in decl]
    if unknown:
        raise ValueError(f"this model offers no recording option {', '.join(map(repr, unknown))} "
                         f"(it offers: {', '.join(decl) or 'none'})")
    paths, config, said = [], {}, []
    for k in dict.fromkeys(keys):                      # each once, in the order given
        o = decl[k]
        paths += [list(x) for x in o.get("emit_paths") or [] if list(x) not in paths]
        config.update(o.get("config") or {})
        said.append({"key": k, "label": o.get("label", k)})
    return {"emit_paths": paths or None, "config": config or None, "options": said}


def _cache_media(cache_dir) -> "str | None":
    """The medium a cache was built for, as the model reads it from the cache's own record
    (``v2ecoli.core.cache_fixed_media``: a condition's cache pins it; a generic cache says none). Without it the
    composite's default medium would replace the cache's, and a condition's cell would grow in the wrong one."""
    try:
        from v2ecoli.core import cache_fixed_media
    except ImportError:                     # a model build without the reader: its own default
        return None
    return cache_fixed_media(str(cache_dir))


def record_run(cache_dir, out_dir, duration=2700.0, seed=0, chunk=60.0,
               parquet=True, log=print, build=None, generation=1, agent_id="1",
               extra_meta=None, emit_paths=None, media=None, config_overrides=None, options=None) -> dict:
    """Run the baseline cell with the ledger recorder; write ``out_dir``.

    Stops at ``duration`` seconds or at division, whichever comes first.
    Returns the meta dict (also written to ``meta.json``).

    ``build`` (optional) returns the composite to record, and is called inside
    the parquet-emitter context so the emitter attaches to it. ``generation`` /
    ``agent_id`` label the parquet partition; ``extra_meta`` is merged into
    ``meta.json``. ``emit_paths``: store paths this recording's parquet output keeps besides the model's
    own set (each molecule on its own: ``--per-molecule``); said in ``meta.json``. ``media``: one of the cache's saved
    media to grow the cell in instead of the cache's own (a shift: the cell starts as the cache made it); said too.
    ``config_overrides``: the model's own '<process>.<key>' settings to build with (a recording option turning on more
    output); ``options``: the recording options asked for ([{key, label}]), said in ``meta.json`` as ``record_options``. (A replay of a lineage's generation runs the lineage's own
    runner instead, with a :class:`Recording` attached: scripts/replay_generation.py.)
    """
    from v2ecoli import build_composite

    cache_dir, out_dir = Path(cache_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if (out_dir / "meta.json").exists():
        raise FileExistsError(f"{out_dir} already holds a recorded run")

    emit_ctx = None
    if parquet:
        from v2ecoli.composites import _helpers
        from v2ecoli.composites._helpers import parquet_emitter
        emit_ctx = parquet_emitter(out_dir=str(out_dir / "parquet"),
                                   experiment_id=out_dir.name, lineage_seed=seed,
                                   generation=generation, agent_id=agent_id)
        emit = emit_ctx.__enter__()
        if emit_paths:
            # the emitter the composite is built with reads this override; its emit_paths are the model's
            # own way to keep more stores (v2ecoli's _merge_emit_paths)
            over = getattr(_helpers, "_PARQUET_EMITTER_OVERRIDE", None)
            if not isinstance(over, dict):
                raise RuntimeError("this model's parquet emitter takes no extra emit paths")
            over["emit_paths"] = [list(x) for x in emit_paths]
            extra_meta = {**(extra_meta or {}), "emit_paths": [list(x) for x in emit_paths]}
    try:
        # without parquet, build with the null emitter: the default emitter would
        # otherwise write a stray config file under <workspace>/.pbg/parquet-runs
        if build is not None:
            comp = build()
        else:
            # the model's defaults, as any other run gets them: an Explorer recording shows what
            # the model records, nothing more. Its medium: a shift's, else the one the cache was built for (a
            # condition's cache pins it), as the model's own runner does; left to the model's default otherwise
            grow_in = media or _cache_media(cache_dir)
            comp = build_composite("ecoli_baseline", cache_dir=str(cache_dir), seed=seed,
                                   **({} if parquet else {"emitter": "null"}), **({"media": grow_in} if grow_in else {}),
                                   **({"config_overrides": dict(config_overrides)} if config_overrides else {}))
        if parquet:
            emit.bind(comp)
        r = Recording(comp, log=log)
        with r:
            done = 0.0
            while done < duration - 1e-9:
                step = min(chunk, duration - done)
                try:
                    comp.run(step)
                except Exception as exc:        # division can surface as an error (as in the
                    msg = str(exc)               # multigen runner); anything else is real
                    if "divide" in msg.lower() or "_add" in msg or "_remove" in msg \
                            or not (comp.state.get("agents") or {}):
                        r.division(done + step)
                        break
                    raise
                done += step
                if not r.checkpoint(done):
                    break
    finally:
        if emit_ctx is not None:
            emit_ctx.__exit__(None, None, None)
    if media:
        extra_meta = {**(extra_meta or {}), "media": media}
    if options or config_overrides:
        extra_meta = {**(extra_meta or {}), "record_options": list(options or []),
                      "config_overrides": dict(config_overrides or {})}
    return r.finish(out_dir, cache_dir=cache_dir, seed=seed, generation=generation, agent_id=agent_id,
                    duration=duration, parquet_dir=(out_dir / "parquet") if parquet else None,
                    extra_meta=extra_meta)


def build_layout(cache_dir) -> "str | None":
    """The layout (regulation.layout_of) of the model build in ``cache_dir``, from its regulation table, built here
    (the recorder runs in the model's own environment; a few seconds). None when the model gives no such table."""
    import importlib
    from viva_wholecell_explorer import regulation
    from viva_wholecell_explorer_builders import NotProvided, view_module
    try:
        return regulation.layout_of(importlib.import_module(view_module("regulation")).build(Path(cache_dir)))
    except NotProvided:
        return None
    except Exception as e:                    # noqa: BLE001 -- a recording is not lost for want of its layout
        print(f"the build's layout could not be taken ({type(e).__name__}: {e}); the run is kept without it")
        return None


def backfill_layout(run_dir, index_dir=None, cache=None, force=False) -> dict:
    """Give a run recorded before runs kept their layout the layout of its own model build, so an Explorer whose build
    has the same layout reads its per-gene records. From the regulation tables the Explorer kept of the run's own
    build (named by its build file's hash: exact); else, given ``cache``, from that build, which should be the run's
    made again (said so in the run). Never replaces a layout the run has, unless ``force``. Returns what it wrote."""
    import json as _json
    from viva_wholecell_explorer import builders, regulation
    run_dir = Path(run_dir)
    meta_path = run_dir / "meta.json"
    meta = _json.loads(meta_path.read_text(encoding="utf-8"))
    if meta.get("layout") and not force:
        return {"layout": meta["layout"], "layout_from": meta.get("layout_from"), "kept": True}
    sha = meta.get("sim_data_sha256") or ""
    views = sorted((builders.index_dir(index_dir) / "views").glob(f"regulation_{sha[:16]}_*.json")) if sha else []
    if views:
        lays = {regulation.layout_of(_json.loads(v.read_text(encoding="utf-8"))) for v in views}
        if len(lays) != 1:
            raise SystemExit(f"the kept tables of {run_dir.name}'s build disagree on its layout: not written")
        lay, frm = lays.pop(), {"how": "the run's own build's regulation table, kept by the Explorer", "table": views[0].name}
    elif cache is not None:
        lay = build_layout(cache)
        if lay is None:
            raise SystemExit(f"{cache} gives no regulation table to take a layout from")
        own = file_sha256(Path(cache) / "simData.cPickle") == sha
        frm = {"how": "the run's own build" if own else
               "a build made again (the run's own is gone): its layout is the run's only if made from the same inputs",
               "cache": str(Path(cache).resolve())}
    else:
        raise SystemExit(f"no regulation table of {run_dir.name}'s own build is kept here: give --cache with its build "
                         f"made again (the run was recorded at commit {meta.get('git_commit')})")
    frm["date"] = _dt.date.today().isoformat()
    meta.update(layout=lay, layout_from=frm)
    tmp = meta_path.with_suffix(".json.tmp")
    tmp.write_text(_json.dumps(meta, indent=1), encoding="utf-8")
    os.replace(tmp, meta_path)
    return {"layout": lay, "layout_from": frm, "kept": False}


def main(argv=None):
    p = argparse.ArgumentParser(description="Record a per-process bulk ledger for one cell")
    p.add_argument("--cache", help="the model build to record with (with --backfill-layout: the run's build, made again)")
    p.add_argument("--out", help="new output directory for this run")
    p.add_argument("--backfill-layout", metavar="RUN_DIR", nargs="+",
                   help="give runs recorded before runs kept their build's layout that layout (from the Explorer's kept "
                        "tables of their own build, else --cache), so a later build with the same layout reads them")
    p.add_argument("--index-dir", default=None, help="with --backfill-layout: the Explorer's index folder")
    p.add_argument("--duration", type=float, default=2700.0, help="seconds (stops early at division)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--chunk", type=float, default=60.0, help="seconds between verification snapshots")
    p.add_argument("--no-parquet", action="store_true", help="skip the standard parquet emitter output")
    p.add_argument("--per-molecule", action="store_true",
                   help="also keep each molecule on its own (the model's declared per-molecule output): the Cell "
                        "player then draws each transcript on its own RNA polymerase and each ribosome on its own mRNA")
    p.add_argument("--option", action="append", default=[], metavar="KEY",
                   help="turn on one of the model's declared recording options (repeat for several); "
                        "--list-options shows them")
    p.add_argument("--list-options", action="store_true", help="list this model's recording options and stop")
    p.add_argument("--media", default=None,
                   help="grow the cell in one of the cache's saved media instead of its own (e.g. minimal_plus_amino_acids)")
    a = p.parse_args(argv)
    if a.backfill_layout:
        for d in a.backfill_layout:
            got = backfill_layout(d, a.index_dir, a.cache)
            print(f"{Path(d).name}: layout {got['layout'][:12]}… " + ("(it had one)" if got["kept"] else f"from {got['layout_from']['how']}"))
        return
    if not (a.cache and a.out):
        p.error("--cache and --out are needed to record a run")
    from viva_wholecell_explorer import checkout
    family = checkout.family_of(checkout.default())
    if a.list_options:
        for o in record_options(family)["options"]:
            print(f"{o['key']}: {o.get('label', '')} — {o.get('size', '')}")
        return
    keys = list(a.option) + (["per_molecule"] if a.per_molecule else [])
    try:
        got = resolve_options(family, keys)
    except ValueError as e:
        raise SystemExit(str(e))
    meta = record_run(a.cache, a.out, a.duration, a.seed, a.chunk, parquet=not a.no_parquet, emit_paths=got["emit_paths"],
                      media=a.media, config_overrides=got["config"], options=got["options"])
    c = meta["closure"]
    print(f"recorded {meta['simulated_s']:.0f}s, {meta['n_rows']:,} rows, "
          f"{len(meta['writers'])} writers; divided={meta['divided']}; "
          f"closure verified={c['verified']} over {len(c['checkpoints'])} checkpoints; "
          f"batches verified {meta['batches']['verified']}/{meta['batches']['n']}; "
          f"unique molecules verified={meta['unique_closure']['verified']}")


if __name__ == "__main__":
    main()
