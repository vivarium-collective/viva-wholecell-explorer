"""Read a recorded ledger run (see :mod:`viva_wholecell_explorer.ledger`) for the browser.

For one model species this answers: what was its count over time, which
processes made or used it (gross and net), and when -- and, for runs recorded
with ledger version 2, in what order things happen within a tick: the sequence
of process calls, where bulk updates were applied (each batch verified), and
what partitioned processes requested, were granted, and used.
"""
from __future__ import annotations

import collections

import json
import re
from pathlib import Path

import numpy as np

from viva_wholecell_explorer import molecule_ids



def _checked(run, files):
    """A run's parquet history files, as it wrote them (integrity.check_parquet), or ChangedOutput."""
    from viva_wholecell_explorer.integrity import check_parquet
    return check_parquet(run.meta["parquet_dir"], files, name=getattr(run, "name", None))

def _generation_files(files, meta: dict) -> list:
    """The recorded cell's history files: its generation and agent, not the
    daughters written after division. Partition values are matched exactly
    ('generation=1' must not match 'generation=14')."""
    gen = str(meta.get("generation", 1))
    agent = meta.get("parquet_agent_id")
    keep = [f for f in files if f"generation={gen}" in Path(f).parts]
    if agent is not None:
        own = [f for f in keep if f"agent_id={agent}" in Path(f).parts]
        keep = own or keep
    return keep or list(files)


class NotRecorded(ValueError):
    """What is asked for is not in the run's output: said to the reader as it is, not as a fault of the Explorer."""


def said(exc) -> str:
    """An error as the page says it: a column the run did not record in words, anything else with its kind."""
    if isinstance(exc, NotRecorded):
        return str(exc)
    gone = re.search(r'Field "([^"]+)" does not exist in schema', str(exc)) if isinstance(exc, KeyError) else None
    return f"not recorded in this run: {gone.group(1)}" if gone else f"{type(exc).__name__}: {exc}"


def is_missing(exc) -> bool:
    """Whether an error says that the run did not record something."""
    return isinstance(exc, NotRecorded) or said(exc).startswith("not recorded in this run")


def history_table(run, columns):
    """The run's own per-tick output for these columns, sorted by time.

    A recorded run (replay or Explorer recording) reads the parquet history of
    its generation; a generation opened straight from a lineage
    (``recorded.RecordedRun``) supplies ``read_history`` -- from the lineage's
    full history, or from its ``distilled.pq``."""
    if hasattr(run, "read_history"):
        return run.read_history(columns)
    import pyarrow as pa
    import pyarrow.parquet as pq
    files = _checked(run, _generation_files(sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq")), run.meta))
    return pa.concat_tables([pq.read_table(f, columns=[c for c in columns if c in set(pq.read_schema(f).names)])
                             for f in files], promote_options="permissive").sort_by("global_time")


def history_batches(run, columns, batch_size=64):
    """The run's own per-tick output for these columns, a few ticks at a time (pyarrow record batches, in file
    order; not sorted): for columns too large to hold for every tick at once. Columns a file lacks are left out
    of its batches. A run that supplies ``read_history`` (a generation opened from a lineage) is read whole."""
    if hasattr(run, "read_history"):
        yield from run.read_history(columns).to_batches(batch_size)
        return
    import pyarrow.parquet as pq
    files = _checked(run, _generation_files(sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq")), run.meta))
    for f in files:
        pf = pq.ParquetFile(f)
        have = set(pf.schema_arrow.names)
        cols = [c for c in columns if c in have]
        if "global_time" not in cols:
            continue
        yield from pf.iter_batches(batch_size=batch_size, columns=cols)


def declared(run) -> dict:
    """What the model that made a run declares about its output (its ``whole_cell`` module): the model of the checkout
    the run's build lies in, else the Explorer's own. {} where there is none."""
    from viva_wholecell_explorer import checkout, units
    cache = (getattr(run, "meta", None) or {}).get("cache_dir")
    try:
        repo = (checkout.find(cache) if cache else None) or checkout.default()
        return units.whole_cell(checkout.family_of(repo), repo) or {}
    except checkout.NoCheckout:
        return {}


class RunLedger:
    def __init__(self, run_dir):
        self.dir = Path(run_dir)
        self.meta = _read_meta(self.dir / "meta.json")
        z = np.load(self.dir / "ledger.npz")
        self.offsets = z["offsets"]
        self.tick = z["tick"]
        self.writer = z["writer"]
        self.delta = z["delta"]
        all_times = z["times"]
        # Serve only what a check covered, up to the last tick that passed:
        # - every tick, where the recorder checked every tick (ledger v4: the cell's bulk and
        #   unique counts equal the initial counts plus every recorded change, after each tick);
        # - else, for bulk molecules, every batch: each applied update was checked to equal the
        #   changes recorded since the one before, so from the initial counts the counts are right
        #   after every batch -- up to the last batch, when every batch passed and every recorded
        #   row was in one; for unique molecules, the snapshots (``closure``), every 60 s or so.
        # A run that divided has a last tick that never finished: the v4 check leaves it out.
        cps = self.meta["closure"]["checkpoints"]
        cp_until = float(cps[-1]["time"]) if cps else 0.0
        self.last_recorded = float(all_times[-1]) if len(all_times) else 0.0
        self.verified_until, self.unique_verified_until = cp_until, cp_until
        self.checked_every_tick = "tick_check_tick" in z.files and z["tick_check_tick"].size > 0
        if self.checked_every_tick:
            tt = z["tick_check_tick"]
            for kind, ok in (("bulk", z["tick_check_bulk"]), ("unique", z["tick_check_unique"])):
                bad = np.flatnonzero(ok == 0)
                if bad.size:                              # the first failure stops the window there
                    first = int(tt[bad[0]])
                    t = float(all_times[first - 1]) if first > 0 else 0.0
                else:
                    t = max(cp_until, float(all_times[int(tt.max())]))
                if kind == "bulk":
                    self.verified_until = t
                else:
                    self.unique_verified_until = t
        # bulk molecules: every applied update checked, up to the last batch -- this also covers the
        # tick a cell divided in, which never finished, so no tick check covers it
        tick_failed = self.checked_every_tick and bool((z["tick_check_bulk"] == 0).any())
        if not tick_failed and "batch_verified" in z.files and z["batch_tick"].size \
                and (self.meta.get("batches") or {}).get("unassigned_rows", 1) == 0:
            bv, bt = z["batch_verified"], z["batch_tick"]
            bad = np.flatnonzero(~bv)
            last = int(bt.max()) if not bad.size else int(bt[bad[0]]) - 1
            if last >= 0:
                self.verified_until = max(self.verified_until, float(all_times[last]))
        self.times = all_times[all_times <= self.verified_until]
        # unique molecules can be checked over less of the run than bulk ones
        self._n_unique = int((all_times <= min(self.unique_verified_until, self.verified_until)).sum())
        self._n_unique_known = None
        # only the step the cell divided in is left, and no step failed: the model's own counts may cover it
        self._last_step_open = (self.checked_every_tick and bool((z["tick_check_unique"] != 0).all())
                                and self._n_unique == len(self.times) - 1)
        self.initial = z["initial"]
        # whole molecules (the E. coli models), or amounts a model keeps as real numbers (viva-mgen's
        # proteins): a recording says which (meta "counts"); counts are shown as the model keeps them
        self.continuous = self.meta.get("counts") == "continuous" or self.delta.dtype.kind == "f"
        self.bulk_ids = self.meta["bulk_ids"]
        self.species_index = molecule_ids.positions(self.bulk_ids)      # an id listed twice has no count
        self.repeated_ids = molecule_ids.repeated(self.bulk_ids)
        self.writers = self.meta["writers"]
        # a recorder that writes its per-tick output as measurements.npz, not parquet (viva-mgen's: its
        # environment has no pyarrow) -- read as the run's own output, as a lineage's is (read_history)
        if self.meta.get("measurements") and (self.dir / self.meta["measurements"]).is_file():
            self.read_history, self.history_schema = self._read_measurements, self._measurements_schema
        self.name = self.dir.name
        self.version = int(self.meta.get("ledger_version", 1))
        self.has_order = self.version >= 2 and "invoke_tick" in z.files
        if self.has_order:
            for k in ("batch", "batch_verified", "invoke_tick", "invoke_seq", "invoke_writer",
                      "req_offsets", "req_tick", "req_writer", "req_amount",
                      "grant_offsets", "grant_tick", "grant_writer", "grant_proc", "grant_amount"):
                setattr(self, k, z[k])
            self.grant_procs = self.meta.get("grant_procs", [])
            self._order = None
        self.has_unique = self.version >= 3 and "uniq_tick" in z.files
        if self.has_unique:
            for k in ("uniq_tick", "uniq_writer", "uniq_type", "uniq_added", "uniq_removed", "uniq_initial"):
                setattr(self, k, z[k])
            self.unique_types = self.meta["unique_types"]

    @property
    def n_unique_ticks(self) -> int:
        """How many ticks the unique molecules are checked for: those the recorder checked, and the one the cell
        divided in (which the recorder cannot check: the cell is gone) when the model's own counts confirm it."""
        n = self._n_unique_known                      # set once worked out: another thread never reads a half answer
        if n is None:
            n = self._n_unique_known = self._n_unique + int(self._last_step_open and self._model_confirms_last_step())
        return n

    @property
    def ends(self) -> "dict | None":
        """Whether its output reaches the end of the recording (endings.of_run)."""
        if not hasattr(self, "_ends"):
            from viva_wholecell_explorer import endings
            self._ends = endings.of_run(self)
        return self._ends

    def _model_confirms_last_step(self) -> bool:
        """Whether the model's own count of every kind of unique molecule, recorded each tick (the column its
        ``whole_cell`` declares), equals the recorded changes added up, at every tick with the last one."""
        column = (declared(self).get("totals") or {}).get("machinery")
        if not column or not getattr(self, "has_unique", False):
            return False
        cols = {t: column.format(t) for t in self.unique_types}
        try:
            t = history_table(self, ["global_time", *cols.values()])
        except Exception:                            # noqa: BLE001 -- no output to check by: the last step stays unchecked
            return False
        if not set(cols.values()) <= set(t.column_names) or not np.array_equal(t["global_time"].to_numpy(), self.times):
            return False
        return all(np.array_equal(t[c].to_numpy(zero_copy_only=False), self._unique_series(u, len(self.times)))
                   for u, c in cols.items())

    def verify_output(self):
        """Its recorder's files and its own output still as the Explorer first read them (integrity.py), or
        ChangedOutput. Asked for every request about the run: most pages draw from what is in memory, or from a
        series made earlier, and would not notice. Cheap: a file is read again only when it was written to."""
        from viva_wholecell_explorer.integrity import check_recorder
        names = ["ledger.npz", self.meta.get("measurements"), self.meta.get("reaction_fluxes")]
        check_recorder(self.dir, [self.dir / n for n in names if n], name=self.name)
        out = self.meta.get("parquet_dir")
        if out and Path(out).is_dir():
            _checked(self, _generation_files(sorted(Path(out).glob("**/history/**/*.pq")), self.meta))

    def _measurements(self):
        if getattr(self, "_meas", None) is None:
            z = np.load(self.dir / self.meta["measurements"])
            self._meas = ([str(c) for c in z["columns"]], z["values"])
        return self._meas

    def _read_measurements(self, columns):
        import pyarrow as pa
        names, values = self._measurements()
        pos = {c: i for i, c in enumerate(names)}
        cols = [c for c in dict.fromkeys(columns) if c in pos]
        if "global_time" not in cols:
            cols = ["global_time"] + cols
        return pa.table({c: values[:, pos[c]] for c in cols}).sort_by("global_time")

    def _measurements_schema(self):
        import pyarrow as pa
        names, _ = self._measurements()
        return pa.schema([(c, pa.float64()) for c in names])

    def _as_counts(self, v) -> list:
        """Binned changes as the model keeps amounts: whole numbers, or real ones (never truncated)."""
        return v.tolist() if getattr(self, "continuous", False) else v.astype(np.int64).tolist()

    def count(self, x):
        """A count as the model keeps it: a whole number, or a real one for a continuous-count model."""
        return float(x) if getattr(self, "continuous", False) else int(round(float(x)))

    # -- order within a tick ----------------------------------------------------

    def _kind(self, w: int) -> str:
        name = self.writers[w]["path"].rsplit("/", 1)[-1]
        if name.startswith("unique_update"):
            return "unique update"
        if name.endswith("_requester"):
            return "requester"
        if name.startswith("allocator"):
            return "allocator"
        if name.endswith("_evolver"):
            return "evolver"
        if "listener" in name or name.endswith("deriver") or name in ("counts_deriver",):
            return "listener"
        return "process"

    def order(self) -> dict:
        """The most common sequence of process calls per tick (verified window)."""
        if self._order is not None:
            return self._order
        n_ticks = len(self.times)
        m = self.invoke_tick < n_ticks
        ticks, writers = self.invoke_tick[m], self.invoke_writer[m]
        seqs = collections.Counter()
        starts = np.flatnonzero(np.diff(np.concatenate([[-1], ticks])) != 0)
        bounds = np.append(starts, ticks.size)
        for a, b in zip(bounds[:-1], bounds[1:]):
            seqs[tuple(writers[a:b].tolist())] += 1
        seq, n_same = seqs.most_common(1)[0] if seqs else ((), 0)
        calls = np.bincount(writers, minlength=len(self.writers))
        self._order = {
            "steps": [{"writer": w, "label": self.writers[w]["label"],
                       "path": self.writers[w]["path"], "kind": self._kind(w),
                       "called_in_ticks": int(calls[w])} for w in seq],
            "ticks_with_this_order": int(n_same),
            "n_ticks": int(n_ticks),
            "n_distinct_orders": len(seqs),
            "batches_verified": int(self.batch_verified.sum()),
            "batches": int(self.batch_verified.size),
        }
        return self._order

    def _slice(self, offsets, i, *arrays):
        lo, hi = int(offsets[i]), int(offsets[i + 1])
        return [a[lo:hi] for a in arrays]

    def partition(self, species_id: str) -> list[dict]:
        """Requested vs granted vs used, per partitioned process, for one species."""
        if not self.has_order:
            return []
        i = self.species_index.get(species_id)
        if i is None:
            return []
        n_ticks = len(self.times)
        rt, rw, ra = self._slice(self.req_offsets, i, self.req_tick, self.req_writer, self.req_amount)
        gt, gp, ga = self._slice(self.grant_offsets, i, self.grant_tick, self.grant_proc, self.grant_amount)
        rk, gk = rt < n_ticks, gt < n_ticks
        rw, ra, gp, ga = rw[rk], ra[rk], gp[gk], ga[gk]
        by_name = {w["path"].rsplit("/", 1)[-1]: k for k, w in enumerate(self.writers)}
        lo, hi = int(self.offsets[i]), int(self.offsets[i + 1])
        keep = self.tick[lo:hi] < n_ticks
        dw, dd = self.writer[lo:hi][keep], self.delta[lo:hi][keep]
        out = []
        for p, proc in enumerate(self.grant_procs):
            req_w = by_name.get(proc + "_requester")
            evo_w = by_name.get(proc + "_evolver")
            requested = int(ra[rw == req_w].sum()) if req_w is not None else 0
            granted = int(ga[gp == p].sum())
            used = int(-dd[(dw == evo_w) & (dd < 0)].sum()) if evo_w is not None else 0
            if requested or granted or used:
                out.append({"process": self.writers[evo_w]["label"] if evo_w is not None else proc,
                            "requester": req_w, "evolver": evo_w,
                            "requested": requested, "granted": granted, "used": used})
        return out

    def tick_trace(self, species_id: str, tick: int) -> dict | None:
        """The species' count through one tick, call by call."""
        if not self.has_order:
            return None
        n_ticks = len(self.times)
        tick = int(min(max(tick, 0), n_ticks - 1))
        i = self.species_index.get(species_id)
        if i is None:
            return None
        lo, hi = int(self.offsets[i]), int(self.offsets[i + 1])
        t, w, d = self.tick[lo:hi], self.writer[lo:hi], self.delta[lo:hi]
        before = self.count(self.initial[i] + d[t < tick].sum())
        at = t == tick
        change = collections.defaultdict(int)
        for ww, dd in zip(w[at].tolist(), d[at].tolist()):
            change[ww] += dd
        m = self.invoke_tick == tick
        seq = self.invoke_writer[m].tolist()
        rt, rw, ra = self._slice(self.req_offsets, i, self.req_tick, self.req_writer, self.req_amount)
        gt, gp, ga = self._slice(self.grant_offsets, i, self.grant_tick, self.grant_proc, self.grant_amount)
        req = {int(x): int(a) for x, a in zip(rw[rt == tick], ra[rt == tick])}
        grant = {self.grant_procs[int(p)]: int(a) for p, a in zip(gp[gt == tick], ga[gt == tick])}
        steps, count = [], before
        for ww in seq:
            dlt = change.get(ww, 0)
            name = self.writers[ww]["path"].rsplit("/", 1)[-1]
            g = grant.get(name[: -len("_evolver")]) if name.endswith("_evolver") else None
            steps.append({"writer": ww, "label": self.writers[ww]["label"], "kind": self._kind(ww),
                          "delta": dlt, "before": count, "after": count + dlt,
                          "requested": req.get(ww), "granted": g})
            count += dlt
        return {"tick": tick, "time": float(self.times[tick]), "before": before,
                "after": count, "steps": steps}

    def summary(self) -> dict:
        m = self.meta
        return {
            "name": self.name,
            "seed": m["seed"],
            "simulated_s": m["simulated_s"],
            "verified_until_s": self.verified_until,
            "unique_verified_until_s": min(self.unique_verified_until, self.verified_until),
            "checked_every_tick": self.checked_every_tick,
            "last_recorded_s": self.last_recorded,
            "divided": m["divided"],
            "ends": self.ends,
            "n_ticks": m["n_ticks"],
            "sim_data_sha256": m["sim_data_sha256"],
            "cache_dir": m["cache_dir"],
            "git_commit": m.get("git_commit"),
            "created": m.get("created"),
            "closure_verified": m["closure"]["verified"],
            "n_checkpoints": len(m["closure"]["checkpoints"]),
            "ledger_version": self.version,
            "has_order": self.has_order,
            "has_unique": self.has_unique,
            # what the recording turned on besides the model's own output, and the medium it grew in
            "record_options": m.get("record_options") or [],
            "emit_paths": m.get("emit_paths") or [],
            "media": m.get("media"),
        }

    def species(self, species_id: str, n_bins: int = 60, top: int = 4) -> dict | None:
        i = self.species_index.get(species_id)
        if i is None:
            return None
        lo, hi = int(self.offsets[i]), int(self.offsets[i + 1])
        n_ticks = len(self.times)
        keep = self.tick[lo:hi] < n_ticks          # drop unverified trailing ticks
        tick, writer, delta = self.tick[lo:hi][keep], self.writer[lo:hi][keep], self.delta[lo:hi][keep]
        return self._summarize(species_id, self.count(self.initial[i]), tick, writer, delta, n_bins, top)

    def unique(self, utype: str, n_bins: int = 60, top: int = 4) -> dict | None:
        """Active entries of one unique-molecule type, and which processes
        created (made) and removed (used) them -- the same shape as species()."""
        if not self.has_unique or utype not in self.unique_types:
            return None
        t_i = self.unique_types.index(utype)
        n_ticks = self.n_unique_ticks
        m = (self.uniq_type == t_i) & (self.uniq_tick < n_ticks)
        tk, wr = self.uniq_tick[m], self.uniq_writer[m]
        tick = np.concatenate([tk, tk])
        writer = np.concatenate([wr, wr])
        delta = np.concatenate([self.uniq_added[m], -self.uniq_removed[m]])
        keep = delta != 0
        out = self._summarize(f"unique:{utype}", int(self.uniq_initial[t_i]),
                              tick[keep], writer[keep], delta[keep], n_bins, top, n_ticks=n_ticks)
        out["unique"] = True
        return out

    def bulk_counts(self, species_id: str) -> np.ndarray | None:
        """Count of one bulk species after each verified tick."""
        i = self.species_index.get(species_id)
        if i is None:
            return None
        lo, hi = int(self.offsets[i]), int(self.offsets[i + 1])
        n = len(self.times)
        keep = self.tick[lo:hi] < n
        per = np.bincount(self.tick[lo:hi][keep], weights=self.delta[lo:hi][keep], minlength=n)
        return self.count(self.initial[i]) + np.cumsum(per)

    def writer_delta(self, species_id: str, writer_name: str) -> np.ndarray | None:
        """One writer's change to one species in each verified tick."""
        i = self.species_index.get(species_id)
        w = next((k for k, x in enumerate(self.writers)
                  if x["path"].rsplit("/", 1)[-1] == writer_name), None)
        if i is None or w is None:
            return None
        lo, hi = int(self.offsets[i]), int(self.offsets[i + 1])
        n = len(self.times)
        m = (self.writer[lo:hi] == w) & (self.tick[lo:hi] < n)
        return np.bincount(self.tick[lo:hi][m], weights=self.delta[lo:hi][m], minlength=n)

    def unique_counts(self, utype: str) -> np.ndarray | None:
        """Active entries of one unique-molecule type after each verified tick."""
        if not self.has_unique or utype not in self.unique_types:
            return None
        return self._unique_series(utype, self.n_unique_ticks)

    def _unique_series(self, utype: str, n: int) -> np.ndarray:
        """One type's active entries after each of the first ``n`` ticks: the initial count plus every recorded change."""
        t_i = self.unique_types.index(utype)
        m = (self.uniq_type == t_i) & (self.uniq_tick < n)
        per = np.bincount(self.uniq_tick[m], weights=self.uniq_added[m] - self.uniq_removed[m],
                          minlength=n)
        return int(self.uniq_initial[t_i]) + np.cumsum(per)

    def writer_unique(self) -> dict[int, dict[str, list[int]]]:
        """Per writer, unique records created / removed over the verified run."""
        if not self.has_unique:
            return {}
        if getattr(self, "_wu", None) is None:
            m = self.uniq_tick < self.n_unique_ticks
            out: dict[int, dict[str, list[int]]] = {}
            for w, t, a, r in zip(self.uniq_writer[m].tolist(), self.uniq_type[m].tolist(),
                                  self.uniq_added[m].tolist(), self.uniq_removed[m].tolist()):
                x = out.setdefault(w, {}).setdefault(self.unique_types[t], [0, 0])
                x[0] += a
                x[1] += r
            self._wu = out
        return self._wu

    def _summarize(self, species_id, initial, tick, writer, delta, n_bins, top, n_ticks=None) -> dict:
        n_ticks = len(self.times) if n_ticks is None else n_ticks

        # count after each tick = initial + cumulative recorded change
        per_tick = np.bincount(tick, weights=delta, minlength=n_ticks)
        if not getattr(self, "continuous", False):
            per_tick = per_tick.astype(np.int64)
        counts = initial + np.cumsum(per_tick)
        t = np.concatenate([[0.0], self.times[:n_ticks]])
        c = np.concatenate([[initial], counts])

        # per-writer gross made / used and net
        rows = []
        for w in np.unique(writer):
            d = delta[writer == w]
            made, used = self.count(d[d > 0].sum()), self.count(-d[d < 0].sum())
            rows.append({"writer": int(w), "label": self.writers[w]["label"],
                         "path": self.writers[w]["path"],
                         "made": made, "used": used, "net": made - used,
                         "active_ticks": int(np.unique(tick[writer == w]).size)})
        rows.sort(key=lambda r: -(r["made"] + r["used"]))

        # net change per time bin, for the top writers + "other"
        # equal-width windows of whole ticks (only the last may be shorter)
        width = max(1, -(-n_ticks // max(1, n_bins)))
        edges = np.arange(0, n_ticks + width, width)
        edges[-1] = n_ticks
        edges = np.unique(edges)
        n_bins = len(edges) - 1
        bin_of_tick = np.searchsorted(edges, np.arange(n_ticks), side="right") - 1
        bins_t0 = [float(t[e]) for e in edges[:-1]]
        bins_t1 = [float(self.times[min(e, n_ticks) - 1]) for e in edges[1:]]
        top_w = [r["writer"] for r in rows[:top]]
        series = []
        for w in top_w:
            m = writer == w
            v = np.bincount(bin_of_tick[tick[m]], weights=delta[m], minlength=n_bins)
            series.append({"label": self.writers[w]["label"], "values": self._as_counts(v)})
        other = ~np.isin(writer, top_w)
        if other.any():
            v = np.bincount(bin_of_tick[tick[other]], weights=delta[other], minlength=n_bins)
            series.append({"label": "other processes", "values": self._as_counts(v), "other": True})

        final = self.count(c[-1])
        # per-tick view: how many ticks each writer was called in (v2 runs)
        if self.has_order:
            m_inv = self.invoke_tick < n_ticks
            calls = np.bincount(self.invoke_writer[m_inv], minlength=len(self.writers))
            for r in rows:
                r["called_in_ticks"] = int(calls[r["writer"]])
        return {
            "species": species_id,
            "initial": initial,
            "final": final,
            "net": final - initial,
            "time": t.tolist(),
            "count": c.tolist(),
            "writers": rows,
            "bins": {"t0": bins_t0, "t1": bins_t1, "series": series},
        }


def _read_meta(path) -> dict:
    """A run's meta.json. A viva-mgen recording made before 2026-12-10 wrote what it covers as "recorded",
    which in a run's metadata means a run opened from a lineage's own output (a dict): read as "covers"."""
    meta = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(meta.get("recorded"), str):
        meta["covers"] = meta.pop("recorded")
    return meta


def discover_runs(root) -> list[RunLedger]:
    root = Path(root)
    if not root.exists():
        return []
    runs = []
    for meta in sorted(root.glob("*/meta.json")):
        if (meta.parent / "ledger.npz").exists():
            runs.append(RunLedger(meta.parent))
    return runs


# --------------------------------------------------------------------------- #
# metabolism, split into its reactions
# --------------------------------------------------------------------------- #


#: run -> the model-facts view of its model (its cache, with the settings it ran with), built by its
#: own code. The server sets it; alone, the model checkout builds it from the run's cache.
MODEL_FACTS = None


def model_facts(run) -> dict:
    if MODEL_FACTS is not None:
        return MODEL_FACTS(run)
    from viva_wholecell_explorer import builders
    return builders.build_now("model_facts", run.meta["cache_dir"], settings=run.meta.get("settings"))

def sent(v) -> float:
    """A recorded number as the server sends it: twelve significant digits, so a very small one keeps its value (a fixed
    number of decimals would cut it, or make it 0) and every whole count stays whole."""
    return float(f"{float(v):.12g}")


class ReactionFluxes:
    """A run's reaction fluxes as its recorder kept them, in a file of its own any model's recorder can write:
    ``reaction_fluxes.npz`` with ``rxn_ids`` (the model's reaction ids, as its name index names them),
    ``flux_t`` (reactions x recorded ticks, float32; a tick with no flux recorded: NaN), ``row_time`` (each
    tick's time, s) and ``unit`` (the fluxes' unit, as the model states it)."""

    FILE = "reaction_fluxes.npz"

    def __init__(self, run: "RunLedger"):
        with np.load(run.dir / self.FILE) as z:
            self.rxn_ids = [str(x) for x in z["rxn_ids"]]
            self.flux_t = z["flux_t"]
            self.row_time = z["row_time"]
            self.unit = str(z["unit"]) if "unit" in z.files else ""

    @staticmethod
    def available(run: "RunLedger") -> bool:
        return (run.dir / ReactionFluxes.FILE).exists()


class RecordedRates:
    """Each reaction's net flux as the run's recorder kept it (``ReactionFluxes``), in the run's own unit and never
    converted: its mean over the steps it was recorded, and its value at each. Signed: negative runs the equation backwards."""

    def __init__(self, run: "RunLedger"):
        f = ReactionFluxes(run)
        self.unit, self._f, self._idx = f.unit, f, {r: k for k, r in enumerate(f.rxn_ids)}
        ok = np.isfinite(f.flux_t)
        n, total = ok.sum(axis=1), np.where(ok, f.flux_t, 0.0).sum(axis=1, dtype=np.float64)
        self.of_steps = int(f.flux_t.shape[1])
        self.steps = {r: int(k) for r, k in zip(f.rxn_ids, n)}
        self.mean = {r: float(t / k) if k else None for r, t, k in zip(f.rxn_ids, total, n)}
        self.ran = {r: bool(x) for r, x in zip(f.rxn_ids, (np.where(ok, f.flux_t, 0.0) != 0).any(axis=1))}

    def series(self, rid: str) -> "dict | None":
        j = self._idx.get(rid)
        if j is None:
            return None
        return {"time": self._f.row_time.tolist(), "rate": self._f.flux_t[j].astype(np.float64).tolist(), "unit": self.unit}

    def stats(self, rid: str) -> dict:
        """As ``rate_stats``, without the sums over the steps: in this unit they are no number of reactions."""
        v = self._f.flux_t[self._idx[rid]].astype(np.float64)
        of, v = len(v), v[np.isfinite(v)]
        lost = of - len(v)
        return {"mean": float(v.mean()) if len(v) else None, "peak": float(v[np.argmax(np.abs(v))]) if len(v) else None,
                "turnovers": None, "net": float(v.mean()) if len(v) and not lost else None,
                "active_frac": float((v != 0).mean()) if len(v) else None,
                "n_ticks": int(len(v)), **({"missing": lost, "of_ticks": of} if lost else {})}

    def turnover(self, stoich: dict) -> dict:
        """species id -> (made, used) by the reactions ``stoich`` ({reaction: {species: coefficient}}), from their mean
        fluxes; (None, None) for one with a reaction that was not recorded at every step."""
        out: dict = {}
        for rid, parts in stoich.items():
            if rid not in self.mean:
                continue
            whole = self.steps[rid] == self.of_steps
            for sp, c in parts.items():
                a = out.get(sp, (0.0, 0.0))
                x = c * self.mean[rid] if whole else None
                out[sp] = (None, None) if x is None or a[0] is None else (a[0] + max(x, 0.0), a[1] + max(-x, 0.0))
        return out


class MetabolismFluxes:
    """Per-tick FBA reaction fluxes for a run, from its parquet output.

    Metabolism's bulk change for metabolite i in a tick is
    ``round( sum_j S[i, j] * v_j * dt / counts_to_molar )`` where v is the
    ``fba_results.reaction_fluxes`` listener (mmol/L/s, in SORTED reaction-id
    order). Reactions in ``reaction_stoich`` are not the whole FBA: the
    maintenance-ATP reaction, translational GTP and the homeostatic pool
    targets are extra terms, and exchange species also trade with the
    environment. Exchange with the medium is read from its own listener
    (``fba_results.external_exchange_fluxes``, mmol/gDCW/h, indexed by the
    SORTED exchange ids) and shown as its own row. Whatever the listed reactions
    and the exchange do not account for is returned as a remainder, never
    apportioned.

    Built once per run into ``metabolism_fluxes.npz`` (reaction-major, so one
    reaction's time series is contiguous), in the precision the run recorded: a
    reaction and its reverse can nearly cancel, and rounding each first would
    leave their difference wrong.

    A step whose fluxes were not recorded has none here (NaN), never zeros. The one
    exception is the run's first step where the model wrote an empty list: metabolism
    had not run yet (``idle``), so its flows at that step are none, and it is not part
    of any mean rate.
    """

    COLUMN = "listeners__fba_results__reaction_fluxes"
    FILE = "metabolism_fluxes.npz"
    VERSION = 3                       # 2: full precision (single before); 3: a step without fluxes is NaN (zeros before)
    idle: "np.ndarray | None" = None  # per row: metabolism had not run yet

    def __init__(self, run: RunLedger):
        self.run = run
        path = run.dir / self.FILE
        if not path.exists():
            self._build(path)
        z = np.load(path)
        # built before exchange was kept, or in single precision: built again, where the run's output is still there
        old = "ex_ids" not in z.files or "version" not in z.files or int(z["version"]) != self.VERSION
        if old and ("ex_ids" not in z.files or self._can_build(run)):
            z.close()
            self._build(path)
            z = np.load(path)
        self.ex_ids = {str(x): k for k, x in enumerate(z["ex_ids"])}
        self.ex_t = z["ex_t"]                      # (n_ex, n_rows) molecules into the cell per tick
        self.targets = {str(x) for x in z["targets"]}
        self.rxn_ids = [str(x) for x in z["rxn_ids"]]
        self.flux_t = z["flux_t"]                  # (n_rxn, n_rows)
        self.row_time = z["row_time"]
        self.c2m = z["c2m"]
        if "given" in z.files:
            given = z["given"]
        else:                                      # an older file, its output gone: a step without fluxes was kept as zeros
            given = np.where((self.flux_t != 0).any(axis=0), 1, 0)
        self.idle = np.zeros(len(given), dtype=bool)
        self.idle[:1] = given[:1] == 0
        lost = (given != 1) & ~self.idle
        if lost.any() and "given" not in z.files:
            self.flux_t, self.ex_t = self.flux_t.copy(), self.ex_t.copy()
            self.flux_t[:, lost] = self.ex_t[:, lost] = np.nan
        self.s_species, self.s_rxn, self.s_coeff = z["s_species"], z["s_rxn"], z["s_coeff"]
        self._row_of_time = {float(t): k for k, t in enumerate(self.row_time)}

    @staticmethod
    def available(run: RunLedger) -> bool:
        return (run.dir / MetabolismFluxes.FILE).exists() or MetabolismFluxes._can_build(run)

    @staticmethod
    def _can_build(run: RunLedger) -> bool:
        """Whether the run's output is there and has the reaction fluxes: output alone does not say so."""
        if not (run.meta.get("parquet_dir") and Path(run.meta["parquet_dir"]).exists()):
            return False
        has = getattr(run, "_has_fluxes", None)
        if has is None:
            try:
                has = MetabolismFluxes.COLUMN in history_schema(run).names
            except Exception:                  # noqa: BLE001 -- unreadable output: reading it says what is wrong
                return True
            try:
                run._has_fluxes = has
            except AttributeError:
                pass
        return has

    def _build(self, path: Path):
        import tempfile
        import os

        to_molar, ex_col, coef_col, media_col = (
            "listeners__enzyme_kinetics__counts_to_molar", "listeners__fba_results__external_exchange_fluxes",
            "listeners__fba_results__coefficient", "listeners__fba_results__media_id")
        t = history_table(self.run, ["global_time", self.COLUMN, to_molar, ex_col, coef_col, media_col])
        if self.COLUMN not in t.column_names:
            raise NotRecorded("reaction fluxes not recorded in this run")
        # the others are of use beside the fluxes: one the run left out is a gap there, and does not hide the fluxes
        no_value = lambda c: np.full(t.num_rows, np.nan) if c not in t.column_names else t[c].to_numpy().astype(np.float64)      # noqa: E731
        raw = t[self.COLUMN].to_numpy(zero_copy_only=False)
        n = max((len(x) for x in raw if x is not None), default=0)
        # each step: 1 its fluxes, 0 an empty list, -1 nothing or a list cut short
        given = np.array([-1 if x is None else 1 if len(x) == n else 0 if len(x) == 0 else -1 for x in raw], dtype=np.int8)
        idle = np.zeros(len(raw), dtype=bool)
        idle[:1] = given[:1] == 0                  # the run's first step, before metabolism ran: no flow, not a gap
        none = lambda k, size: np.zeros(size) if idle[k] else np.full(size, np.nan)      # noqa: E731
        flux = np.stack([np.asarray(x, np.float64) if given[k] == 1 else none(k, n) for k, x in enumerate(raw)])
        met = model_facts(self.run).get("metabolism")
        if not met:
            raise ValueError("metabolic network data unavailable for this model build")
        rs = met["reaction_stoich"]
        rxn_ids = sorted(rs)            # the listener's order (verified against the ledger)
        if len(rxn_ids) != n:
            raise ValueError(f"flux vector length ({n}) differs from the number of reactions in the model build ({len(rxn_ids)})")
        c2m = no_value(to_molar)
        # exchange: mmol/gDCW/h x coefficient (g*s/L) / 3600 = mmol/L per tick;
        # / counts_to_molar = molecules. FBA's sign is negative for uptake, so
        # flip it: positive = into the cell. Ids are SORTED (see _shims.py).
        ex_ids = list(met["exchange_molecules"])
        raw_ex = t[ex_col].to_numpy(zero_copy_only=False) if ex_col in t.column_names else [None] * t.num_rows
        ex = np.stack([np.asarray(x, np.float64) if x is not None and len(x) == len(ex_ids)
                       else none(k, len(ex_ids)) for k, x in enumerate(raw_ex)])
        coef = no_value(coef_col)
        ex_counts = -ex * (coef / 3600.0 / c2m)[:, None]
        ex_counts[idle] = 0.0
        media = [m for m in t[media_col].to_pylist() if m] if media_col in t.column_names else []
        targets = (met.get("homeostatic_targets") or {}).get(media[0] if media else "minimal") or []
        sp_index = self.run.species_index
        rows = [(sp_index[sp], j, float(c)) for j, rid in enumerate(rxn_ids)
                for sp, c in rs[rid].items() if sp in sp_index]
        s_sp, s_rx, s_co = (np.asarray(x) for x in zip(*rows))
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp.npz")
        os.close(fd)
        np.savez(tmp, version=np.array(self.VERSION), rxn_ids=np.asarray(rxn_ids), flux_t=np.ascontiguousarray(flux.T),
                 row_time=t["global_time"].to_numpy().astype(np.float64),
                 c2m=c2m, ex_ids=np.asarray(ex_ids), given=given,
                 ex_t=np.ascontiguousarray(ex_counts.T),
                 targets=np.asarray(targets, dtype=str),
                 s_species=s_sp.astype(np.int32), s_rxn=s_rx.astype(np.int32),
                 s_coeff=s_co.astype(np.float64))
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)

    def per_tick(self, species_id: str) -> dict | None:
        """One species' change by each reaction at each of the run's ticks (a reaction and its reverse as one),
        by exchange with the medium, and as metabolism recorded it (None without a ledger). A change whose flux
        was not recorded at a tick is NaN there."""
        run = self.run
        i = run.species_index.get(species_id)
        if i is None:
            return None
        n_ticks = len(run.times)
        rows = np.array([self._row_of_time.get(float(t), -1) for t in run.times])
        have = rows >= 0
        sel = self.s_species == i
        rx, co = self.s_rxn[sel], self.s_coeff[sel]
        # metabolism's recorded change per tick (the ground truth) -- only a
        # replay's ledger has it; a generation opened from its lineage does not
        recorded = mw = None
        if hasattr(run, "offsets"):
            mw = self._writer()
            lo, hi = int(run.offsets[i]), int(run.offsets[i + 1])
            tk, w, d = run.tick[lo:hi], run.writer[lo:hi], run.delta[lo:hi]
            m = (w == mw) & (tk < n_ticks)
            recorded = np.zeros(n_ticks)
            np.add.at(recorded, tk[m], d[m])
        exchange = np.zeros(n_ticks)
        k = self.ex_ids.get(species_id)
        if k is not None:
            exchange[:] = np.nan
            exchange[have] = self.ex_t[k, rows[have]].astype(np.float64)
        if not rx.size and (recorded is None or not recorded.any()) and not exchange.any():
            return None
        inv_c2m = np.full(n_ticks, np.nan)
        inv_c2m[have] = 1.0 / self.c2m[rows[have]]
        per = {}                         # merged reaction id -> per-tick count contribution
        magnitude = np.abs(exchange)     # per tick: the size of every term, before any cancels
        for j, c in zip(rx.tolist(), co.tolist()):
            series = np.full(n_ticks, np.nan)
            series[have] = self.flux_t[j, rows[have]].astype(np.float64) * c
            magnitude = magnitude + np.abs(series * inv_c2m)
            rid = self.rxn_ids[j]
            key = rid[: -len(" (reverse)")] if rid.endswith(" (reverse)") else rid
            per[key] = per.get(key, 0) + series
        # converted after a reaction and its reverse are added, as in ReactionRates._net (dt = 1 s per tick)
        per = {key: series * inv_c2m for key, series in per.items()}
        return {"reactions": per, "exchange": exchange, "recorded": recorded, "magnitude": magnitude, "have": have,
                "exchanged": k is not None, "writer": mw}

    def _writer(self) -> "int | None":
        """Metabolism's place among the run's processes."""
        return next((k for k, w in enumerate(getattr(self.run, "writers", None) or [])
                     if w["path"].rsplit("/", 1)[-1] == "ecoli-metabolism"), None)

    def moved(self) -> list:
        """The species metabolism changes by more than rounding at some tick, by the fluxes (a reaction and its
        reverse as one, exchange with the medium left out) or by the recorded change: those a wrong order, sign or
        unit shows on. Most of a network is made as fast as it is used, so its fluxes add up to nothing whatever
        their sign."""
        from scipy.sparse import csr_matrix
        run = self.run
        n_sp = len(run.bulk_ids)
        rows = np.array([self._row_of_time.get(float(t), -1) for t in run.times], dtype=int)
        rows = rows[rows >= 0]
        rows = rows[np.isfinite(self.c2m[rows]) & np.isfinite(self.flux_t[:, rows]).all(axis=0)]     # the steps with their fluxes
        if not rows.size:
            return []
        net = csr_matrix((self.s_coeff, (self.s_species, self.s_rxn)), shape=(n_sp, len(self.rxn_ids)))
        size = abs(net)
        most, terms = np.zeros(n_sp), np.zeros(n_sp)
        for k in range(0, len(rows), 256):                       # a few ticks at a time: every species at every tick is large
            at = rows[k:k + 256]
            flux = self.flux_t[:, at].astype(np.float64) / self.c2m[at]
            most = np.maximum(most, np.abs(net @ flux).max(axis=1))
            terms = np.maximum(terms, (size @ np.abs(flux)).max(axis=1))
        found = most > 1.0 + 1e-6 * terms                        # split()'s rounding_tol
        mw = self._writer()
        if mw is not None and hasattr(run, "offsets"):
            of = np.repeat(np.arange(len(run.offsets) - 1), np.diff(run.offsets))
            m = (run.writer == mw) & (run.tick < len(run.times)) & (np.abs(run.delta) > 1)
            in_network = np.zeros(n_sp, dtype=bool)
            in_network[self.s_species] = True
            found[np.unique(of[m])] = True
            found &= in_network
        return [int(i) for i in np.flatnonzero(found)]

    def split(self, species_id: str, top: int = 15) -> dict | None:
        got = self.per_tick(species_id)
        if got is None:
            return None
        per, exchange, recorded, magnitude, have = (got[x] for x in ("reactions", "exchange", "recorded", "magnitude", "have"))
        n_ticks = len(self.run.times)
        listed = sum(per.values()) if per else np.zeros(n_ticks)
        known = have & np.isfinite(listed) & np.isfinite(exchange)      # the ticks with every one of its changes
        gaps = int(n_ticks - known.sum())
        # a total over the run only where no tick is missing: less than all of it would pass for all
        whole = lambda v, missing: None if missing else v               # noqa: E731
        remainder = recorded - listed - exchange if recorded is not None else None
        rows_out = []
        for rid, s in per.items():
            made, used = float(s[s > 0].sum()) + 0.0, float(-s[s < 0].sum()) + 0.0
            lost = int((~np.isfinite(s)).sum())
            if made or used or lost == n_ticks > 0:
                row = {"reaction": rid, "made": whole(made, lost), "used": whole(used, lost), "net": whole(made - used, lost)}
                rows_out.append((-(made + used), dict(row, missing=lost) if lost else row))
        rows_out = [r for _, r in sorted(rows_out, key=lambda x: x[0])]  # a reaction with a gap: where its recorded part puts it
        rest = rows_out[top:]
        rest_lost = max((r.get("missing", 0) for r in rest), default=0)
        total = lambda k: None if rest_lost else sum(r[k] for r in rest)  # noqa: E731
        ex_lost = int((~np.isfinite(exchange)).sum())
        if remainder is None:
            rem = None
        else:
            abs_rem = np.abs(remainder[known])           # compared at the ticks that have them all
            rem = {
                "made": whole(float(remainder[remainder > 0].sum()), gaps),
                "used": whole(float(-remainder[remainder < 0].sum()), gaps),
                "net": whole(float(remainder.sum()), gaps),
                "max_abs_per_tick": float(abs_rem.max()) if abs_rem.size else 0.0,
                "mean_abs_per_tick": float(abs_rem.mean()) if abs_rem.size else 0.0,
                # a file kept in single precision (~7 digits; see VERSION) gives each term an error
                # of ~1e-7 of ITS OWN size, so the tolerance scales with the sum of the terms'
                # sizes -- not the net, which can be small when large fluxes cancel (protons)
                "rounding_tol": 1.0 + 1e-6 * float(magnitude[known].max() if known.any() else 0.0),
            }
        return {
            "species": species_id,
            "writer": got["writer"],     # metabolism's own step in the run's call order (None: no ledger)
            "recorded_net": float(recorded.sum()) if recorded is not None else None,
            "listed_net": whole(float(listed.sum()), int((~np.isfinite(listed)).sum())),
            "remainder": rem,            # None: no ledger to check the reactions against
            "exchange": ({"taken_up": whole(float(exchange[exchange > 0].sum()) + 0.0, ex_lost),
                          "released": whole(float(-exchange[exchange < 0].sum()) + 0.0, ex_lost),
                          "net": whole(float(exchange.sum()), ex_lost)} if got["exchanged"] else None),
            "has_target": species_id in self.targets,
            "n_targets": len(self.targets),
            "reactions": rows_out[:top],
            "n_reactions": len(rows_out),
            "others": {"n": len(rest), "made": total("made"), "used": total("used"), "net": total("net")},
            **({"missing": gaps, "n_ticks": n_ticks} if gaps else {}),
        }


def rate_stats(series: dict) -> dict:
    """One reaction's rate over the run (``ReactionRates.series``): its mean and peak over the steps it was recorded;
    its totals only where no step is missing (``missing``: how many are)."""
    v = np.asarray(series["rate"], float)[series.get("idle", 0):]
    of = len(v) + series.get("unread", 0)
    v = v[np.isfinite(v)]
    lost = of - len(v)
    return {"mean": float(v.mean()) if len(v) else None, "peak": float(v[np.argmax(np.abs(v))]) if len(v) else None,
            "turnovers": None if lost else float(np.abs(v).sum()), "net": None if lost else float(v.sum()),
            "active_frac": float((np.abs(v) > 0.5).mean()) if len(v) else None,
            "n_ticks": int(len(v)), **({"missing": lost, "of_ticks": of} if lost else {})}


class ReactionRates:
    """Mean rate of every FBA reaction over a run's verified window, in
    reactions per second (flux / counts_to_molar), and for kinetically
    constrained reactions the kinetic target FBA was steered towards.

    A mean is over the steps where the reaction's rate was recorded, in both
    directions where it has two (``steps``, out of ``of_steps``), and None where
    there is no such step: one direction alone is never the net. The step before
    metabolism first ran is not one of them.

    ``enzyme_kinetics.target_fluxes`` / ``actual_fluxes`` are in the order of
    metabolism's ``kinetics_constrained_reactions`` (from the process catalog);
    ``actual_fluxes`` equals the reaction's ``fba_results`` flux, which the
    tests check, so the order is verified rather than assumed.
    """

    FILE = "kinetic_fluxes_v2.npz"     # v2: target bounds, kinetic objective, reduced costs
    idle = unread = 0

    def __init__(self, run: RunLedger, kinetic_order: list[str] | None = None):
        mf = MetabolismFluxes(run)
        rows = np.array([mf._row_of_time.get(float(t), -1) for t in run.times])
        keep = rows >= 0
        rows = rows[keep]
        inv = 1.0 / mf.c2m[rows]
        mf._idx = {r: k for k, r in enumerate(mf.rxn_ids)}
        self._mf, self._rows, self._inv = mf, rows, inv
        self._times = np.asarray(run.times, float)[keep]
        self._ran = ~mf.idle[rows] if mf.idle is not None else np.ones(len(rows), dtype=bool)
        self.idle, self.unread = int((~self._ran).sum()), int((~keep).sum())
        self.of_steps = len(keep) - self.idle
        f = mf.flux_t[:, rows[self._ran]].astype(np.float64) * inv[self._ran]
        ok = np.isfinite(f)
        other = np.array([mf._idx.get(r[: -len(" (reverse)")] if r.endswith(" (reverse)") else r + " (reverse)", k)
                          for k, r in enumerate(mf.rxn_ids)], dtype=int)
        ok &= ok[other]                            # the steps with both directions
        n = ok.sum(axis=1)
        full = n == f.shape[1]
        total = np.where(full, 0.0, np.where(ok, f, 0.0).sum(axis=1)) if not full.all() else np.zeros(len(n))
        mean = f.mean(axis=1) if f.shape[1] else total
        self.steps = {rid: int(k) for rid, k in zip(mf.rxn_ids, n)}
        self.rate = {rid: (float(m) if w else float(s / k)) if k else None
                     for rid, m, s, k, w in zip(mf.rxn_ids, mean, total, n, full)}
        self.kinetic = {}
        self.reduced_cost = {}
        if kinetic_order:
            path = run.dir / self.FILE
            if not path.exists():
                self._build(run, path)
            z = np.load(path)
            row_of = {float(t): k for k, t in enumerate(z["row_time"])}
            kr = np.array([row_of.get(float(t), -1) for t in run.times])
            kr = kr[kr >= 0]
            if len(kr) and z["target"].shape[0] == len(kinetic_order):
                with np.errstate(divide="ignore", invalid="ignore"):
                    c = 1.0 / z["c2m"][kr]
                    tg, ac = z["target"][:, kr] * c, z["actual"][:, kr] * c
                ok = np.isfinite(tg).all(axis=0) & np.isfinite(ac).all(axis=0)   # t=0 has no FBA yet
                if ok.any():
                    tgt, act = tg[:, ok].mean(axis=1), ac[:, ok].mean(axis=1)
                    extra = {}
                    # the target's bounds (enzyme_kinetics, reactions/s like the target) and the
                    # reaction's term in the FBA's kinetic objective (fba_results), in the same order
                    for key in ("lower", "upper", "objective"):
                        if key in z.files and z[key].shape[0] == len(kinetic_order):
                            x = z[key][:, kr][:, ok]
                            if key != "objective":
                                with np.errstate(divide="ignore", invalid="ignore"):
                                    x = x * c[ok]
                            extra[key] = x.mean(axis=1)
                            if key == "objective":
                                extra["objective_ticks"] = (x > 0).sum(axis=1)
                    for j, rid in enumerate(kinetic_order):
                        self.kinetic[rid] = {"target": float(tgt[j]), "actual": float(act[j]),
                                             **{k: (int(v[j]) if k == "objective_ticks" else float(v[j]))
                                                for k, v in extra.items()},
                                             "of_ticks": int(ok.sum())}
            # each reaction's reduced cost, a run mean (fba_results, in reaction_fluxes' order)
            if "reduced_cost" in z.files and len(z["reduced_cost"]) == len(mf.rxn_ids):
                self.reduced_cost = dict(zip(mf.rxn_ids, z["reduced_cost"].tolist()))

    @staticmethod
    def _build(run: RunLedger, path: Path):
        import os
        import tempfile
        cols = ["global_time", "listeners__enzyme_kinetics__target_fluxes",
                "listeners__enzyme_kinetics__actual_fluxes", "listeners__enzyme_kinetics__counts_to_molar"]
        more = {"lower": "listeners__enzyme_kinetics__target_fluxes_lower",
                "upper": "listeners__enzyme_kinetics__target_fluxes_upper",
                "objective": "listeners__fba_results__kinetic_objective_values"}
        rc = "listeners__fba_results__reduced_costs"
        have = set(history_schema(run).names)
        t = history_table(run, cols + [c for c in (*more.values(), rc) if c in have])

        def mat(col):
            raw = t[col].to_numpy(zero_copy_only=False)
            n = max(len(x) for x in raw if x is not None)
            return np.stack([np.asarray(x, np.float64) if x is not None and len(x) == n
                             else np.full(n, np.nan) for x in raw]).T
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp.npz")
        os.close(fd)
        extra = {k: mat(c) for k, c in more.items() if c in t.column_names}
        if rc in t.column_names:                         # 9,460 a tick: keep the run mean only
            keep = {float(x) for x in run.times}
            tot, n = None, 0
            for gt, v in zip(t["global_time"].to_pylist(), t[rc].to_pylist()):
                if float(gt) in keep and v:
                    a = np.asarray(v, np.float64)
                    tot = a if tot is None else tot + a
                    n += 1
            if tot is not None:
                extra["reduced_cost"] = tot / n
        np.savez(tmp, target=mat(cols[1]), actual=mat(cols[2]),
                 c2m=t[cols[3]].to_numpy().astype(np.float64),
                 row_time=t["global_time"].to_numpy().astype(np.float64), **extra)
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)

    def series(self, rid: str) -> dict | None:
        """Per-tick rate (reactions/s) of one reaction, forward minus reverse."""
        mf = self._mf
        j, jr = mf._idx.get(rid), mf._idx.get(rid + " (reverse)")
        if j is None and jr is None:
            return None
        if j is None:
            # reverse-only reaction: the name index shows it in its real
            # direction, so its "(reverse)" flux is this equation's forward rate
            j, jr = jr, None
        return {"time": self._times.tolist(), "rate": self._net(j, jr).tolist(), "reversible": jr is not None and j is not None,
                # the first steps, before metabolism ran; the run's steps its output has no row for
                "idle": self.idle, "unread": self.unread}

    def _net(self, j: int, jr: "int | None") -> np.ndarray:
        """Forward minus reverse at every tick (reactions/s). The recorded fluxes are subtracted before they are
        converted: the two can nearly cancel, and the rounding of each conversion would then be larger than what is left."""
        flux = self._mf.flux_t
        net = flux[j, self._rows].astype(np.float64)
        if jr is not None:
            net = net - flux[jr, self._rows].astype(np.float64)
        return net * self._inv

    def _recorded(self, rid: str) -> "np.ndarray | None":
        """The reaction's net rate at each step it was recorded (both directions, where it has two)."""
        j, jr = self._mf._idx.get(rid), self._mf._idx.get(rid + " (reverse)")
        if j is None and jr is None:
            return None
        v = (self._net(jr, None) if j is None else self._net(j, jr))[self._ran]
        return v[np.isfinite(v)]

    def turnover(self, rows: np.ndarray, coeff: np.ndarray) -> tuple:
        """(made/s, used/s, steps) of a molecule by the reactions ``rows`` with these coefficients, mean over the steps
        every one of them was recorded; (None, None, 0) where there is none."""
        v = self._mf.flux_t[np.ix_(rows, self._rows[self._ran])].astype(np.float64) * self._inv[self._ran]
        v = v[:, np.isfinite(v).all(axis=0)]
        if not v.shape[1]:
            return None, None, 0
        part = coeff * v.mean(axis=1)
        return float(part[part > 0].sum()), float(-part[part < 0].sum()) + 0.0, int(v.shape[1])

    def of(self, rid: str) -> dict | None:
        one = rid if rid in self.rate else rid + " (reverse)"      # reverse-only: shown in its real direction
        if one not in self.rate:
            return None
        two = one == rid and rid + " (reverse)" in self.rate
        fwd, rev, net = self.rate[one], self.rate[rid + " (reverse)"] if two else None, self.rate[one]
        if two:
            v = self._recorded(rid)
            net = float(v.mean()) if len(v) else None
        out = {"forward": fwd, "reverse": rev, "net": net}
        if self.steps[one] < self.of_steps:
            out.update(steps=self.steps[one], of_steps=self.of_steps)
        for key, direction in ((rid, "forward"), (rid + " (reverse)", "reverse")):
            if key in self.kinetic:
                out["kinetic"] = dict(self.kinetic[key], direction=direction)
                break
        rc = {d: self.reduced_cost.get(k) for d, k in (("forward", rid), ("reverse", rid + " (reverse)"))}
        if any(v is not None for v in rc.values()):
            out["reduced_cost"] = rc
        return out


class ExchangeFluxes:
    """Exchange with the environment over a run: the mean of the
    ``fba_results.external_exchange_fluxes`` listener per molecule (mmol per
    gram dry weight per hour; negative = taken up from the medium), indexed by
    the SORTED exchange molecule ids, and the media ids the run saw."""

    FILE = "exchange_fluxes.npz"

    def __init__(self, run: RunLedger, exchange_ids: list[str]):
        path = run.dir / self.FILE
        if not path.exists():
            self._build(run, path)
        z = np.load(path, allow_pickle=False)
        row_of = {float(t): k for k, t in enumerate(z["row_time"])}
        rows = np.array([row_of.get(float(t), -1) for t in run.times])
        rows = rows[rows >= 0]
        X = z["flux"][:, rows]
        ok = np.isfinite(X).all(axis=0)
        X = X[:, ok]
        self.ids = list(exchange_ids)
        if X.shape[0] != len(self.ids):
            raise ValueError(f"exchange flux vector length ({X.shape[0]}) differs from the number of exchange molecules ({len(self.ids)})")
        self.mean = X.mean(axis=1) if X.shape[1] else np.zeros(len(self.ids))
        self.lo = X.min(axis=1) if X.shape[1] else self.mean
        self.hi = X.max(axis=1) if X.shape[1] else self.mean
        self.media_ids = [str(m) for m in z["media_ids"]]

    @staticmethod
    def _build(run: RunLedger, path: Path):
        import os
        import tempfile
        cols = ["global_time", "listeners__fba_results__external_exchange_fluxes",
                "listeners__fba_results__media_id"]
        t = history_table(run, cols)
        raw = t[cols[1]].to_numpy(zero_copy_only=False) if cols[1] in t.column_names else []
        n = max((len(x) for x in raw if x is not None), default=0)
        if not n:
            raise NotRecorded("exchange fluxes not recorded in this run")
        flux = np.stack([np.asarray(x, np.float64) if x is not None and len(x) == n else np.full(n, np.nan)
                         for x in raw]).T
        media = sorted({str(m) for m in t[cols[2]].to_pylist() if m}) if cols[2] in t.column_names else []
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp.npz")
        os.close(fd)
        np.savez(tmp, flux=flux, row_time=t["global_time"].to_numpy().astype(np.float64),
                 media_ids=np.asarray(media, dtype=str))
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)


# --------------------------------------------------------------------------- #
# one process's activity in a run
# --------------------------------------------------------------------------- #

def _process_view(run: RunLedger, path: str, top: int = 14, n_bins: int = 60) -> dict | None:
    """What one process did in the run: molecules it made / used (top by
    volume), unique records it created / removed, its activity over time,
    where it sits in the tick, and -- for partitioned processes -- what it
    asked the allocator for, was granted, and used."""
    w = next((k for k, x in enumerate(run.writers) if x["path"] == path), None)
    if w is None:
        return None
    n_ticks = len(run.times)
    if getattr(run, "_species_of_row", None) is None:
        run._species_of_row = np.repeat(np.arange(len(run.bulk_ids), dtype=np.int32),
                                        np.diff(run.offsets).astype(np.int64))
    m = (run.writer == w) & (run.tick < n_ticks)
    sp, tk, d = run._species_of_row[m], run.tick[m], run.delta[m]
    n_sp = len(run.bulk_ids)
    made = np.bincount(sp, weights=np.where(d > 0, d, 0), minlength=n_sp)
    used = np.bincount(sp, weights=np.where(d < 0, -d, 0), minlength=n_sp)
    order = np.argsort(-(made + used))
    # a molecule whose id the run lists twice is not named: it is among the others, so the totals still add up
    once = [i for i in order if run.bulk_ids[i] in run.species_index]
    order = np.array(once + [i for i in order if run.bulk_ids[i] not in run.species_index], dtype=int)
    touched = int(np.count_nonzero(made + used))
    num = getattr(run, "count", lambda x: int(x))
    as_counts = getattr(run, "_as_counts", lambda v: v.astype(np.int64).tolist())
    molecules = [{"species": run.bulk_ids[i], "made": num(made[i]), "used": num(used[i]),
                  "net": num(made[i] - used[i])} for i in once[:top] if made[i] + used[i] > 0]
    rest = [i for i in order[len(molecules):] if made[i] + used[i] > 0]

    # activity over time: molecules made / used per equal-width window
    width = max(1, -(-n_ticks // max(1, n_bins)))
    edges = np.unique(np.append(np.arange(0, n_ticks, width), n_ticks))
    nb = len(edges) - 1
    b = np.searchsorted(edges, tk, side="right") - 1
    made_b = np.bincount(b, weights=np.where(d > 0, d, 0), minlength=nb)
    used_b = np.bincount(b, weights=np.where(d < 0, d, 0), minlength=nb)
    t = np.concatenate([[0.0], run.times])

    out = {
        "path": path,
        "writer": w,
        "touched_species": touched,
        "made_total": num(made.sum()), "used_total": num(used.sum()),
        "molecules": molecules,
        "others": {"n": int(len(rest)), "made": num(made[rest].sum()), "used": num(used[rest].sum())},
        "unique": run.writer_unique().get(w, {}),
        "bins": {"t0": [float(t[e]) for e in edges[:-1]],
                 "t1": [float(run.times[min(e, n_ticks) - 1]) for e in edges[1:]],
                 "series": [{"label": "made", "values": as_counts(made_b), "color": "--made"},
                            {"label": "used", "values": as_counts(used_b), "color": "--used"}]},
        "n_ticks": n_ticks,
    }
    if run.has_order:
        o = run.order()
        idx = next((i for i, s in enumerate(o["steps"]) if s["writer"] == w), None)
        out["position"] = idx
        out["called_in_ticks"] = int(np.count_nonzero((run.invoke_writer == w) & (run.invoke_tick < n_ticks)))
        out["partition"] = _partition_of(run, path, top) if run.has_order else None
    return out


def _partition_of(run: RunLedger, path: str, top: int) -> dict | None:
    name = path.rsplit("/", 1)[-1]
    base = name.rsplit("_", 1)[0] if name.endswith(("_evolver", "_requester")) else None
    if base is None or base not in run.grant_procs:
        return None
    by_name = {x["path"].rsplit("/", 1)[-1]: k for k, x in enumerate(run.writers)}
    req_w, evo_w = by_name.get(base + "_requester"), by_name.get(base + "_evolver")
    n_ticks, n_sp = len(run.times), len(run.bulk_ids)

    def per_species(offsets, tick, mask_fn, amount):
        sp = np.repeat(np.arange(n_sp, dtype=np.int32), np.diff(offsets).astype(np.int64))
        m = mask_fn() & (tick < n_ticks)
        return np.bincount(sp[m], weights=amount[m], minlength=n_sp)

    req = per_species(run.req_offsets, run.req_tick, lambda: run.req_writer == req_w, run.req_amount)
    grt = per_species(run.grant_offsets, run.grant_tick,
                      lambda: run.grant_proc == run.grant_procs.index(base), run.grant_amount)
    sp = run._species_of_row
    m = (run.writer == evo_w) & (run.tick < n_ticks) & (run.delta < 0)
    used = np.bincount(sp[m], weights=-run.delta[m], minlength=n_sp)
    rows = lambda idx: [{"species": run.bulk_ids[i], "requested": int(req[i]), "granted": int(grt[i]),
                         "used": int(used[i])} for i in idx if run.bulk_ids[i] in run.species_index]
    short = req - grt
    unused = grt - used
    return {
        "process": base,
        "requested": int(req.sum()), "granted": int(grt.sum()), "used": int(used.sum()),
        "n_molecules": int(np.count_nonzero(req)),
        "short": rows([i for i in np.argsort(-short)[:top] if short[i] > 0]),
        "unused": rows([i for i in np.argsort(-unused)[:top] if unused[i] > 0]),
        "top": rows([i for i in np.argsort(-req)[:top] if req[i] > 0]),
    }


RunLedger.process = _process_view


# --------------------------------------------------------------------------- #
# process map: who feeds whom
# --------------------------------------------------------------------------- #

def _flow_matrices(run: RunLedger):
    """made[w, s] and used[w, s] over the verified run (cached)."""
    if getattr(run, "_flows", None) is None:
        n_w, n_s, n_t = len(run.writers), len(run.bulk_ids), len(run.times)
        if getattr(run, "_species_of_row", None) is None:
            run._species_of_row = np.repeat(np.arange(n_s, dtype=np.int32),
                                            np.diff(run.offsets).astype(np.int64))
        m = run.tick < n_t
        key = run.writer[m].astype(np.int64) * n_s + run._species_of_row[m]
        d = run.delta[m]
        made = np.bincount(key, weights=np.where(d > 0, d, 0), minlength=n_w * n_s).reshape(n_w, n_s)
        used = np.bincount(key, weights=np.where(d < 0, -d, 0), minlength=n_w * n_s).reshape(n_w, n_s)
        run._flows = (made, used)
    return run._flows


def _process_map(run: RunLedger, exclude=(), only=None, unique=True, top_species=6) -> dict:
    """Links A -> B where process A makes a molecule that process B uses.

    Pools mix, so individual molecules cannot be traced. Each molecule's
    production is attributed to its users in proportion:

        flow(A -> B, s) = made_A,s * used_B,s / max(total made_s, total used_s)

    (max: a growing pool keeps some of what is made; a shrinking pool supplies
    some use from its starting stock). Self-links are dropped. Unique records
    (e.g. ribosomes created by initiation, removed by elongation) are pooled
    the same way when ``unique`` is set.
    """
    made, used = _flow_matrices(run)
    n_t = max(len(run.times), 1)
    cols = np.array([s in run.species_index for s in run.bulk_ids], bool)
    base = np.array([s.rsplit("[", 1)[0] for s in run.bulk_ids])
    if exclude:
        cols &= ~np.isin(base, list(exclude))
    if only:
        cols &= np.isin(base, list(only))
    M, U = made[:, cols], used[:, cols]
    denom = np.maximum(M.sum(0), U.sum(0))
    denom[denom == 0] = 1
    species = np.array(run.bulk_ids)[cols]
    links = {}
    producers = np.nonzero(M.sum(1))[0]
    consumers = np.nonzero(U.sum(1))[0]
    for a in producers:
        share = M[a] / denom                            # fraction of each pool that A supplies
        for b in consumers:
            if a == b:
                continue
            f = share * U[b]
            tot = float(f.sum())
            if tot <= 0:
                continue
            top = np.argsort(-f)[:top_species]
            links[(int(a), int(b))] = {"amount": tot, "species": [
                {"species": str(species[i]), "amount": float(f[i])} for i in top if f[i] > 0]}
    if unique and run.has_unique and not only:
        wu = run.writer_unique()
        by_type: dict[str, dict] = {}
        for w, types in wu.items():
            for t, (a_, r_) in types.items():
                by_type.setdefault(t, {})[w] = (a_, r_)
        for t, ws in by_type.items():
            tot_a = sum(v[0] for v in ws.values())
            tot_r = sum(v[1] for v in ws.values())
            den = max(tot_a, tot_r) or 1
            for a, (ad, _) in ws.items():
                for b, (_, rm) in ws.items():
                    if a == b or not ad or not rm:
                        continue
                    f = ad * rm / den
                    key = (int(a), int(b))
                    x = links.setdefault(key, {"amount": 0.0, "species": []})
                    x.setdefault("unique", []).append({"type": t, "amount": float(f)})
    involved = {a for a, _ in links} | {b for _, b in links}
    order_pos = {}
    if run.has_order:
        for i, s in enumerate(run.order()["steps"]):
            order_pos.setdefault(s["writer"], i)
    # every process the run called, in the order they run in a tick (what the map is about), not
    # only those with a link: "linked" says which have one, "touches" which changed these molecules
    shown = set(order_pos) | involved
    changers = set(np.nonzero(made.any(1) | used.any(1))[0].tolist())
    if run.has_unique:
        changers |= {int(w) for w, types in run.writer_unique().items() if any(a or r for a, r in types.values())}
    nodes = [{"writer": w, "path": run.writers[w]["path"], "label": run.writers[w]["label"],
              "position": order_pos.get(w), "linked": w in involved,
              "changes": w in changers,      # changed any molecule count or unique record: a biological step
              "touches": bool(made[w, cols].any() or used[w, cols].any()),
              "made": float(made[w, cols].sum()) / n_t, "used": float(used[w, cols].sum()) / n_t}
             for w in sorted(shown, key=lambda w: (order_pos.get(w, 1e9), w))]
    out_links = []
    for (a, b), x in links.items():
        out_links.append({"from": a, "to": b, "per_tick": x["amount"] / n_t,
                          "species": [dict(s, per_tick=s["amount"] / n_t) for s in x["species"]],
                          "unique": [dict(u, per_tick=u["amount"] / n_t) for u in x.get("unique", [])]})
    out_links.sort(key=lambda l: -(l["per_tick"] + sum(u["per_tick"] for u in l["unique"])))
    return {"nodes": nodes, "links": out_links, "n_ticks": n_t}


RunLedger.process_map = _process_map


def not_kept(panels: list, series: dict) -> list[str]:
    """The recorded columns the model declares for these panels that the run has not (its recording left them out),
    for the page to say rather than leave out without a word: the panel's title where it has none of them, else each
    missing one's label with the panel it belongs to. Molecules the ledger counts are not among them: a run opened from
    its own output has those after a replay, which the page says."""
    out = []
    for p in panels:
        cols = [x for x in p["series"] if x.get("column")]
        gone = [x for x in cols if x["key"] not in series]
        if gone and len(gone) == len(cols):
            out.append(p["title"])
        else:
            out += [f"{x['label']} (in {p['title']})" for x in gone]
    return out


def panels_said(panels: list, kept, none) -> list:
    """The whole-cell ``panels`` as the pages title them: ``no_unit`` on a panel when none of the quantities the run kept of
    it (``kept``) has a unit, and in a quantity's own label when only some lack one (``none``: ``CellSeries.no_unit``), so
    that it is not read in the others' unit. A panel drawn in percent is a share, whose unit is on its axis."""
    out = []
    for p in panels:
        have = [x["key"] for x in p["series"] if x["key"] in kept]
        bare = set() if p.get("unit") or (p.get("opts") or {}).get("pct") else {k for k in have if k in none}
        every = bool(bare) and len(bare) == len(have)
        out.append(dict(p, no_unit=every, series=[
            dict(x, label=x["label"] + (" (no unit recorded)" if x["key"] in bare and not every else "")) for x in p["series"]]))
    return out


class CellSeries:
    """The whole cell over a run, as its model records it (not reconstructed from bulk counts): the
    quantities the model's whole-cell spec names, each a recorded column or a unique molecule the ledger
    counts (v2ecoli: masses, volume, ppGpp, tRNA charging, elongation rate, oriC, replisomes, chromosomes,
    active RNAP and ribosomes). Only the verified window (``run.times``) is served."""

    FILE = "cell_series.npz"
    VERSION = 2

    @staticmethod
    def quantities(spec: dict) -> list:
        """Every quantity a model's whole-cell spec names (``viva_wholecell_explorer_builders.whole_cell``):
        its panels' series, then the extra ones read for the page's facts."""
        return [x for p in spec["panels"] for x in p["series"]] + list(spec.get("extra") or [])

    def __init__(self, run: RunLedger, spec: dict):
        qs = self.quantities(spec)
        path = run.dir / self.FILE
        z = None
        if path.exists():
            z = np.load(path, allow_pickle=False)
            # built by another version, or for other columns (the spec changed): built again
            if int(z["version"]) != self.VERSION or str(z["columns"]) != self._key(qs):
                z = None
        if z is None:
            self._build(run, path, qs)
            z = np.load(path, allow_pickle=False)
        row_of = {float(t): k for k, t in enumerate(z["row_time"])}
        keep = [(i, row_of[float(t)]) for i, t in enumerate(run.times) if float(t) in row_of]
        ti = np.array([a for a, _ in keep], dtype=int)
        rows = np.array([b for _, b in keep], dtype=int)
        self.time = np.asarray(run.times, dtype=float)[ti]
        self.series = {}
        for q in qs:
            if q.get("column") and q["key"] in z.files:
                self.series[q["key"]] = z[q["key"]][rows]
            elif q.get("unique"):
                c = run.unique_counts(q["unique"])
                if c is not None:
                    # unique molecules can be checked over fewer ticks than the rest (not the one the cell
                    # divided in): past them the model's own recorded count, where it is the ledger's at every
                    # tick checked; else null on the page. Never extended
                    full = np.full(len(run.times), np.nan)
                    full[: len(c)] = c
                    full = full[ti]
                    rec = z[q["key"] + "@recorded"][rows] if q["key"] + "@recorded" in z.files else None
                    if rec is not None:
                        known = np.isfinite(full)
                        if known.any() and np.array_equal(rec[known], full[known]):
                            full = np.where(known, full, rec)
                    self.series[q["key"]] = full
        self.units = {}
        for p in spec["panels"]:
            for x in p["series"]:
                self.units[x["key"]] = x.get("unit", p.get("unit", ""))
        self.units.update({x["key"]: x.get("unit", "") for x in spec.get("extra") or []})
        # recorded quantities the model gives no unit; a mean over a list has no stored type of its own, so by its values
        decimals = stored_decimals(history_schema(run)) if (hasattr(run, "history_schema") or getattr(run, "meta", {}).get("parquet_dir")) and any(
            q["key"] in self.series and q.get("column") and not self.units[q["key"]] for q in qs) else None
        self.no_unit = [q["key"] for q in qs if q["key"] in self.series and q.get("column") and no_unit(
            q["column"], self.units[q["key"]], self.series[q["key"]], None if q.get("reduce") else decimals)]

    @staticmethod
    def _key(qs) -> str:
        return "|".join(f"{q['key']}={q['column']}:{q.get('reduce') or ''}" for q in CellSeries._columns(qs))

    @staticmethod
    def _columns(qs) -> list:
        """The columns to read: each quantity that is one, and the recorded count of each unique molecule, where declared."""
        return [q for q in qs if q.get("column")] + [{"key": q["key"] + "@recorded", "column": q["recorded"]}
                                                     for q in qs if q.get("unique") and q.get("recorded")]

    @classmethod
    def available(cls, run: RunLedger) -> bool:
        return bool(run.meta.get("parquet_dir")) or (run.dir / cls.FILE).exists() or hasattr(run, "read_history")

    @classmethod
    def _build(cls, run: RunLedger, path: Path, qs: list):
        import os
        import tempfile
        cols = cls._columns(qs)
        t = history_table(run, ["global_time"] + [q["column"] for q in cols])
        out = {"row_time": t["global_time"].to_numpy().astype(np.float64), "version": np.array(cls.VERSION),
               "columns": np.array(cls._key(qs))}
        for q in cols:
            c = q["column"]
            if c not in t.column_names:
                continue
            if q.get("reduce") == "mean":
                vals = t[c].to_pylist()
                out[q["key"]] = np.array([float(np.mean(v)) if v else np.nan for v in vals])
            else:
                out[q["key"]] = np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=np.float64)
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp.npz")
        os.close(fd)
        np.savez(tmp, **out)
        os.replace(tmp, path)

    def events(self) -> list[dict]:
        """Replication initiations (oriC count rises) with the dry mass per
        origin just before it, and terminations (a full chromosome appears)."""
        out = []
        o = self.series.get("n_oric")
        dm = self.series.get("dry_mass")
        cm = self.series.get("cell_mass")
        if o is not None:
            for k in np.flatnonzero(np.diff(o) > 0):
                before = float(o[k])
                ev = {"kind": "initiation", "t": float(self.time[k + 1]), "oric_before": int(before),
                      "oric_after": int(o[k + 1])}
                if dm is not None and before:
                    ev["dry_mass"] = float(dm[k])
                    ev["dry_mass_per_oric"] = float(dm[k]) / before
                if cm is not None and before:
                    ev["cell_mass_per_oric"] = float(cm[k]) / before
                out.append(ev)
        ch = self.series.get("chromosomes")
        if ch is not None:
            for k in np.flatnonzero(np.diff(ch) > 0):
                out.append({"kind": "termination", "t": float(self.time[k + 1]), "chromosomes": int(ch[k + 1])})
        return sorted(out, key=lambda e: e["t"])

    def summary(self) -> dict:
        s = {"duration_min": float(self.time[-1] - self.time[0]) / 60 if len(self.time) > 1 else 0.0}
        dm = self.series.get("dry_mass")
        if dm is not None and len(dm) > 1 and dm[0] > 0 and np.isfinite(dm[-1]):      # a fold needs both ends recorded
            fold = float(dm[-1] / dm[0])
            s.update(dry_mass_start=float(dm[0]), dry_mass_end=float(dm[-1]), dry_mass_fold=fold)
            # exponential growth over the window: doubling time from the mass fold
            if fold > 1:
                s["doubling_min"] = s["duration_min"] * np.log(2) / np.log(fold)
        v = self.series.get("volume")
        if v is not None and len(v) and np.isfinite(v[[0, -1]]).all():
            s.update(volume_start=float(v[0]), volume_end=float(v[-1]))
        for k in ("ppgpp", "elongation_rate", "trna_charged"):
            x = self.series.get(k)
            if x is not None and np.isfinite(x).any():
                s[k + "_mean"] = float(np.nanmean(x))
        pm = self.series.get("protein_mass")
        if pm is not None and dm is not None and len(dm) and np.isfinite([pm[0], pm[-1], dm[0], dm[-1]]).all():
            s["protein_fraction_start"] = float(pm[0] / dm[0])
            s["protein_fraction_end"] = float(pm[-1] / dm[-1])
        return s


# --------------------------------------------------------------------------- #
# every column a run kept, and what in the model it is about
# --------------------------------------------------------------------------- #
#
# Nothing here knows any particular study: a column's group is the listener that
# wrote it, its label its own field name, and it is tied to model entities only
# by (a) the run's own manifest (a distilled table saying which column counts
# which molecule) or (b) its name: a listener or field naming a gene symbol, a
# metabolite or a unique-molecule type ("matched by name").

_SKIP = {"global_time", "generation", "agent_id", "time", "lineage_seed", "variant", "experiment_id"}
OWN_COLUMNS = "the run's own columns"


def column_group(c: str) -> str:
    """The listener that wrote a column (``listeners__<listener>__...``); a
    column a run derived itself (a distilled table's) is in OWN_COLUMNS."""
    if c.startswith("listeners__"):
        return c.split("__")[1].replace("_", " ")
    if c.startswith("bulk__") or c.startswith("unique__"):
        return c.split("__")[0]
    return OWN_COLUMNS


def _column_label(c: str) -> str:
    parts = c.split("__")
    if c.startswith("listeners__") and len(parts) > 2:
        return " ".join(parts[2:]).replace("_", " ")
    return c.replace("__", " ").replace("_", " ")


def _column_unit(c: str, units: "dict | None" = None) -> str:
    """A recorded column's unit, as its model states it (``units``: ``declared(run)["column_units"]``; without it,
    the Explorer's own model's); "" where it states none."""
    if units is None:
        units = declared(None).get("column_units") or {}
    return units.get(c, "")


def stored_decimals(schema) -> "set | None":
    """The columns a run stores as decimals; None when it stores every number so, counts too, and the type says nothing."""
    import pyarrow as pa
    own = [f for f in schema if f.name not in _SKIP]
    if not any(pa.types.is_integer(f.type) for f in own):
        return None
    return {f.name for f in own if pa.types.is_floating(f.type)}


def no_unit(column: str, unit: str, values, decimals: "set | None" = None) -> bool:
    """Whether a page must say that a recorded column has no unit: the model gives none and it is not a whole number,
    by how the run stores it (``stored_decimals``: 975.0 throughout is still a decimal), else by its values. Whole
    numbers are left alone: they are nearly all counts."""
    if unit:
        return False
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    return bool(v.size and column in decimals) if decimals is not None else bool((v != np.floor(v)).any())


def history_schema(run):
    """The pyarrow schema of what the run kept per tick."""
    import pyarrow.parquet as pq
    if hasattr(run, "history_schema"):
        return run.history_schema()
    files = _checked(run, _generation_files(sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq")), run.meta))
    return pq.read_schema(files[0])


def vector_lengths(run, columns, n_files: int = 8, nonzero: "set | None" = None) -> dict:
    """column -> (shortest, longest) length of a list column over the run, from up to ``n_files``
    of its history files spread over the generation (a list can change length: forks go 2, 0, 4).
    Ticks where a list is empty are left out of the range, but a list empty throughout is (0, 0).
    A length nearly every tick shares (90%) is taken as fixed: a listener's first tick can hold a
    placeholder (n_actual_bound writes [0] before it has run once).
    ``nonzero``, if given, collects the numeric list columns with a value other than 0 in the
    sampled files (a list of zeros every tick reads as having nothing in it)."""
    import collections
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    if hasattr(run, "_files"):
        files = run._files() if getattr(run, "kept", None) in ("full history", "history") else []
    elif not run.meta.get("parquet_dir"):
        files = []                                 # its output is not parquet (measurements.npz): no lists
    else:
        files = _checked(run, _generation_files(sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq")), run.meta))
    if not files:
        return {}

    def order(f):                                  # history files are numbered: 0.pq, 1.pq, ..., 10.pq
        stem = Path(f).stem
        return (int(stem) if stem.isdigit() else 0, str(f))
    files = sorted(files, key=order)
    pick = sorted({round(i * (len(files) - 1) / max(1, n_files - 1)) for i in range(min(n_files, len(files)))})
    seen: dict = {}
    for i in pick:
        have = set(pq.read_schema(files[i]).names)
        cols = [c for c in columns if c in have]
        if not cols:
            continue
        t = pq.read_table(files[i], columns=cols)
        for c in cols:
            seen.setdefault(c, collections.Counter()).update(
                x for x in pc.list_value_length(t[c]).to_pylist() if x is not None)
            if nonzero is not None and c not in nonzero:
                try:
                    flat = pc.list_flatten(t[c])
                    if len(flat) and pc.any(pc.not_equal(flat, 0)).as_py():
                        nonzero.add(c)
                except Exception:                  # noqa: BLE001 -- not numbers (names): not zeros
                    nonzero.add(c)
    out: dict = {}
    for c, n in seen.items():
        nz = {k: v for k, v in n.items() if k > 0}
        if not nz:
            out[c] = (0, 0)
            continue
        top, k = max(nz.items(), key=lambda kv: kv[1])
        out[c] = (top, top) if k >= 0.9 * sum(nz.values()) else (min(nz), max(nz))
    return out


def _scalar_columns(schema) -> "tuple[list, list]":
    import pyarrow as pa
    scalars, vectors = [], []
    for f in schema:
        if f.name in _SKIP:
            continue
        if pa.types.is_integer(f.type) or pa.types.is_floating(f.type) or pa.types.is_boolean(f.type):
            scalars.append(f.name)
        elif pa.types.is_list(f.type) or pa.types.is_large_list(f.type):
            vectors.append(f.name)
    return scalars, vectors


def _text_columns(schema) -> list:
    """The columns that hold a text at each time step (the name of the medium)."""
    import pyarrow as pa
    return [f.name for f in schema if f.name not in _SKIP and (pa.types.is_string(f.type) or pa.types.is_large_string(f.type))]


def _texts(run, schema) -> list:
    """Each text column the run kept: its first and last text, and the time steps without one."""
    names = _text_columns(schema)
    t = history_table(run, ["global_time"] + names) if names else None
    out = []
    for c in names:
        v = t[c].to_pylist() if c in t.column_names else []
        have = [x for x in v if x]                        # an empty text is none (often written before the value exists)
        if have:
            out.append({"column": c, "label": _column_label(c), "first": have[0], "last": have[-1],
                        "constant": len(set(have)) == 1, "missing": sum(not x for x in v[1:]), "steps": len(v)})
    return out


def column_species(lineage) -> dict:
    """distilled column -> bulk species id, as the run's own distilled_manifest.json
    records it (``bulk_species_extracted``); {} when the run has no manifest."""
    m = Path(lineage) / "distilled_manifest.json" if lineage else None
    if m is not None and m.exists():
        try:
            got = json.loads(m.read_text(encoding="utf-8")).get("bulk_species_extracted")
            if isinstance(got, dict):
                return {str(k): str(v) for k, v in got.items()}
        except (OSError, ValueError):
            pass
    return {}


# -- columns -> model entities, by name ---------------------------------------

_KEYS_CACHE: dict = {}


def _raw_tokens(name: str) -> list:
    """'listeners__dnaA_binding__free_DnaA_ATP_nM' -> ['listeners', 'dnaA', 'binding', 'free', 'DnaA', 'ATP', 'nM']."""
    return [t for t in re.split(r"[^A-Za-z0-9]+", name) if t]


_GENE = re.compile(r"^[a-z]{3}[A-Z0-9]$")          # E. coli gene symbols: dnaA, relA, spoT, ompF
# a lower-case name counts when it opens a measured quantity: ppgpp_conc, spot_syn, rela_conc
_MEASURES = {"conc", "count", "counts", "nm", "um", "mm", "syn", "deg", "total", "free", "bound", "level"}


def _singular(t: str) -> str:
    """boxes -> box, sites -> site (to match a written name to a type's name)."""
    if len(t) > 4 and t.endswith("xes"):
        return t[:-2]
    if len(t) > 3 and t.endswith("s") and not t.endswith("ss"):
        return t[:-1]
    return t


def _entity_keys(index) -> dict:
    """What a column name can refer to, built once per index:
      ``exact``  -- case-exact tokens: a gene symbol (dnaA) and its protein form
                    (DnaA); a distinctive unique-molecule type (oriC, active_RNAP)
      ``lead``   -- lower-cased names that count only as the first word of a
                    measured quantity (spot_conc -> spoT, ppgpp_count -> ppGpp)."""
    key = id(index)
    if key in _KEYS_CACHE:
        return _KEYS_CACHE[key]
    exact: dict = {}
    lead: dict = {}
    for eid, e in index.entries.items():
        if eid.startswith("unique:"):
            u = eid[7:]
            # plain words (RNA, gene, promoter) are not distinctive enough to match by name
            if any(ch.isupper() for ch in u) and any(ch.islower() for ch in u):
                exact.setdefault(tuple(_raw_tokens(u)), []).append(eid)
            continue
        if not e.get("in_model"):
            continue
        kind = str(e.get("kind") or "")
        if kind == "protein":
            for sym in {(e.get("gene") or {}).get("symbol")} | set(e.get("gene_names") or []):
                if sym and _GENE.match(sym):
                    exact.setdefault((sym,), []).append(eid)
                    exact.setdefault((sym[0].upper() + sym[1:],), []).append(eid)
                    lead.setdefault(sym.lower(), []).append(eid)
        elif "metabolite" in kind:
            short = (e.get("short") or "").strip()
            if short and short.isalnum() and len(short) >= 4:
                lead.setdefault(short.lower(), []).append(eid)
    _KEYS_CACHE[key] = (exact, lead)
    return _KEYS_CACHE[key]


def column_links(columns, index, manifest: "dict | None" = None) -> dict:
    """column -> [{"id", "how"}]: the model entities a column is about.
    ``manifest`` (column -> species, the run's own record) is exact ("count").
    By name ("named"): a gene symbol or its protein form written as such
    (dnaA_binding, free_DnaA_ATP_nM), a distinctive unique-molecule type
    (number_of_oriC), or a lower-case name opening a measured quantity
    (spot_conc, ppgpp_count). Plain words never match (prob, fold, rna)."""
    exact, lead = _entity_keys(index) if index is not None else ({}, {})
    out = {}
    for c in columns:
        links = []
        if manifest and c in manifest:
            links.append({"id": manifest[c].rsplit("[", 1)[0], "how": "count"})
        # unique_molecule_counts' fields are the unique-molecule types themselves, so each links to
        # its type's page exactly, however plain its name (RNA, gene, promoter)
        if c.startswith("listeners__unique_molecule_counts__") and index is not None:
            uid = "unique:" + c.split("__")[-1]
            if uid in index.entries:
                links.append({"id": uid, "how": "type"})
        toks = _raw_tokens(c)
        sing = [_singular(t.lower()) for t in toks]
        # every place a known name is written: (start, end, ids). A longer name wins over one
        # inside it: total_DnaA_boxes counts DnaA boxes (the DnaA_box type), not the DnaA protein
        spans = []
        for k, ids in exact.items():
            n = len(k)
            kl = tuple(_singular(x.lower()) for x in k)
            for i in range(len(toks) - n + 1):
                case_exact = tuple(toks[i:i + n]) == k
                # a unique-molecule type may be written in lower case or plural (number_of_oric, DnaA_boxes)
                loose = ids[0].startswith("unique:") and tuple(sing[i:i + n]) == kl
                if case_exact or loose:
                    spans.append((i, i + n, ids))
        found = []
        for a, b, ids in spans:
            if not any(a2 <= a and b <= b2 and (b2 - a2) > (b - a) for a2, b2, _ in spans):
                found += ids
        field = _raw_tokens(c.split("__")[-1] if c.startswith("listeners__") else c)
        if len(field) >= 2 and field[1].lower() in _MEASURES:
            found += lead.get(field[0].lower(), [])
        for eid in dict.fromkeys(found):
            if all(x["id"] != eid for x in links):
                links.append({"id": eid, "how": "named"})
        if links:
            out[c] = links
    return out


def recorded_columns(run, max_points: "int | None" = None, index=None) -> dict:
    """Every scalar numeric column the run kept, grouped by the listener that
    wrote it, downsampled for plotting, with first/last/min/max/mean, and the
    model entities each is about (column_links). Vector columns (per-molecule
    arrays) are listed by name only."""
    import pyarrow as pa
    schema = history_schema(run)
    scalars, vectors = _scalar_columns(schema)
    decimals = stored_decimals(schema)
    t = history_table(run, ["global_time"] + scalars)
    manifest = column_species(getattr(run, "lineage", None)) if hasattr(run, "lineage") else {}
    links = column_links([c for c in scalars if c in t.column_names], index, manifest)
    time = np.asarray(t["global_time"].to_numpy(), dtype=float)
    n = len(time)
    step = 1 if not max_points else max(1, -(-n // max_points))    # one generation: every recorded tick
    idx = np.unique(np.concatenate([np.arange(0, n, step), [n - 1]])) if n else np.array([], int)
    groups: dict = {}
    units = declared(run).get("column_units") or {}
    for c in scalars:
        if c not in t.column_names:
            continue
        v = np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=float)
        ok = v[np.isfinite(v)]
        if not ok.size:
            continue
        lk = links.get(c, [])
        label = _column_label(c)
        if index is not None and any(x["how"] == "count" for x in lk):     # the manifest says what it counts
            e = index.entries.get(next(x["id"] for x in lk if x["how"] == "count"), {})
            label = f"{e.get('short') or e.get('name') or label} (count)"
        groups.setdefault(column_group(c), []).append({
            "column": c, "label": label, "unit": _column_unit(c, units), "no_unit": no_unit(c, _column_unit(c, units), ok, decimals),
            "first": float(ok[0]), "last": float(ok[-1]), "min": float(ok.min()),
            "max": float(ok.max()), "mean": float(ok.mean()), "constant": bool(ok.min() == ok.max()),
            "missing": int((~np.isfinite(v[1:])).sum()), "steps": int(v.size),     # with no value, after the first step (often written before the value exists)
            "links": [dict(x, name=(index.entries.get(x["id"], {}).get("short") or x["id"]) if index is not None
                           else x["id"]) for x in lk],
            "values": [None if not np.isfinite(x) else float(x) for x in v[idx]],
        })
    events = []
    oric = "listeners__replication_data__number_of_oric"
    if oric in t.column_names:
        o = np.asarray(t[oric].to_numpy(zero_copy_only=False), dtype=float)
        events = [{"kind": "initiation", "t": float(time[k + 1])} for k in np.flatnonzero(np.diff(o) > 0)]
    order = sorted(groups, key=lambda g: (g == OWN_COLUMNS, g))
    return {"time": time[idx].tolist(), "n_ticks": n, "n_drawn": int(len(idx)), "events": events,
            "groups": [{"name": g, "columns": sorted(groups[g], key=lambda x: x["label"])} for g in order],
            "vectors": sorted(vectors), "texts": _texts(run, schema),
            # lists of decimals (by their stored type: the lists are not read here) whose unit the model does not give
            "vectors_no_unit": sorted(c for c in vectors if not _column_unit(c, units)
                                      and pa.types.is_floating(schema.field(c).type.value_type)),
            "n_columns": sum(len(v) for v in groups.values())}


def entity_series(run, eid: str, index, reg: "dict | None" = None, max_points: "int | None" = None) -> "dict | None":
    """What a run recorded about one model entity, from the columns tied to it
    (column_links) -- or to a complex it is part of (reg's membership) --
    grouped by the listener that wrote them: one panel per listener and unit."""
    schema = history_schema(run)
    scalars, _ = _scalar_columns(schema)
    decimals = stored_decimals(schema)
    manifest = column_species(getattr(run, "lineage", None)) if hasattr(run, "lineage") else {}
    links = column_links(scalars, index, manifest)
    related = {eid: None}
    for sid, _k in ((reg or {}).get("membership") or {}).get(eid, []):
        b = sid.rsplit("[", 1)[0]
        if b != eid:
            related.setdefault(b, index.entries.get(b, {}).get("short") or b)
    cols = [(c, x) for c, lk in links.items() for x in lk if x["id"] in related]
    if not cols:
        return None
    t = history_table(run, ["global_time"] + sorted({c for c, _ in cols}))
    time = np.asarray(t["global_time"].to_numpy(), dtype=float)
    n = len(time)
    step = 1 if not max_points else max(1, -(-n // max_points))    # one generation: every recorded tick
    idx = np.unique(np.concatenate([np.arange(0, n, step), [n - 1]])) if n else np.array([], int)
    panels: dict = {}
    units = declared(run).get("column_units") or {}
    for c, x in cols:
        if c not in t.column_names:
            continue
        v = np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=float)
        if not np.isfinite(v).any():
            continue
        via = related[x["id"]]
        name = (f"{via}: " if via else "") + ("count" if x["how"] == "count" else _column_label(c))
        key = ("counts" if x["how"] == "count" else column_group(c), _column_unit(c, units))
        p = panels.setdefault(key, {"title": "counts in the run's output" if x["how"] == "count" else key[0],
                                    "unit": key[1] or ("count" if x["how"] == "count" else ""), "how": x["how"],
                                    "series": []})
        if all(s_["source"] != c for s_ in p["series"]):
            # "self": the entity's own count -- the run's own column for it, or its unique type's count --
            # the quantity a molecule page's count chart already draws, so the page need not repeat it
            p["series"].append({"name": name, "source": c, "first": float(v[0]), "last": float(v[-1]),
                                "missing": int((~np.isfinite(v[1:])).sum()), "steps": int(len(v)),
                                "no_unit": x["how"] != "count" and no_unit(c, key[1], v, decimals),
                                "self": x["id"] == eid and x["how"] in ("count", "type"),
                                "values": [None if not np.isfinite(q) else float(q) for q in v[idx]]})
    out = []
    for p in panels.values():
        vals = [q for s_ in p["series"] for q in s_["values"] if q is not None]
        p["constant"] = bool(vals) and min(vals) == max(vals)
        p["no_unit"] = any(s_["no_unit"] for s_ in p["series"])
        out.append(p)
    out.sort(key=lambda p: (p["how"] != "count", p["title"]))
    events = []
    oric = "listeners__replication_data__number_of_oric"
    if oric in set(history_schema(run).names):
        o = np.asarray(history_table(run, ["global_time", oric])[oric].to_numpy(zero_copy_only=False), dtype=float)
        events = [{"kind": "initiation", "t": float(time[k + 1])} for k in np.flatnonzero(np.diff(o) > 0) if k + 1 < n]
    # fewer points drawn than recorded: said on the panel (AGENTS.md), so no one reads them as all
    return {"entity": eid, "time": time[idx].tolist(), "events": events, "panels": out,
            "n_ticks": int(n), "n_drawn": int(len(idx))} if out else None


def recorded_entities(run, index=None) -> dict:
    """entity id -> {"what": [...], "start", "end", "sources": [...]} for what an
    opened (distilled) generation kept, from column_links: a count from the
    manifest gives start/end; a column naming the entity marks it recorded."""
    scalars, _ = _scalar_columns(history_schema(run))
    manifest = column_species(getattr(run, "lineage", None))
    links = column_links(scalars, index, manifest)
    count_cols = sorted(c for c, lk in links.items() if any(x["how"] == "count" for x in lk))
    t = history_table(run, ["global_time"] + count_cols) if count_cols else None
    out: dict = {}
    counts: dict = {}                               # entity id -> {species: (start, end)}
    for c, lk in links.items():
        for x in lk:
            e = out.setdefault(x["id"], {"what": [], "sources": []})
            what = "count" if x["how"] == "count" else f"{column_group(c)}: {_column_label(c)}"
            if what not in e["what"]:
                e["what"].append(what)
            e["sources"].append(c)
            if x["how"] == "count" and t is not None and c in t.column_names:
                v = np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=float)
                ok = v[np.isfinite(v)]
                if ok.size:
                    counts.setdefault(x["id"], {}).setdefault(manifest.get(c, c), (float(ok[0]), float(ok[-1])))
    for eid, by in counts.items():
        # a molecule in several compartments: all of them summed, or no count when the run kept only some
        where = [c["species"] for c in ((index.entries.get(eid) if index is not None else None) or {}).get("compartments") or []]
        got = [by.get(s) for s in where] if len(where) > 1 else list(by.values())[:1]
        if None not in got:
            out[eid]["start"], out[eid]["end"] = (sum(g[k] for g in got) for k in (0, 1))
    # a gene's other entries (its TF row) find the protein by symbol
    if index is not None:
        for eid in list(out):
            sym = ((index.entries.get(eid) or {}).get("gene") or {}).get("symbol")
            if sym:
                out.setdefault(f"gene:{sym.lower()}", out[eid])
    return out

# --------------------------------------------------------------------------- #
# one column across every generation of a lineage
# --------------------------------------------------------------------------- #

def lineage_schema(lineage):
    """The pyarrow schema of what a lineage kept; None when it kept no per-tick output."""
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.lineages import history_files, lineage_meta
    lin = Path(lineage)
    meta = lineage_meta(lin)
    if meta is not None and meta["kept"] == "distilled":
        from viva_wholecell_explorer.integrity import check_parquet
        schema = pq.read_schema(check_parquet(lin, [lin / "distilled.pq"])[0])
    else:
        from viva_wholecell_explorer.integrity import check_parquet
        files = check_parquet(lin, history_files(lin))
        if not files:
            return None
        schema = pq.read_schema(files[0])
    return schema


def _lineage_units(lineage) -> dict:
    """{column: unit} as the model that made a lineage states them (of the checkout its build lies in)."""
    from types import SimpleNamespace
    from viva_wholecell_explorer.lineages import lineage_meta
    cache = (lineage_meta(Path(lineage)) or {}).get("cache_dir")
    return declared(SimpleNamespace(meta={"cache_dir": cache if cache and Path(cache).is_absolute() else None})).get("column_units") or {}


def lineage_columns(lineage) -> list:
    """(column, label, unit) of every scalar numeric column a lineage kept."""
    import pyarrow as pa
    schema = lineage_schema(lineage)
    if schema is None:
        return []
    out = []
    units = _lineage_units(lineage)
    for f in schema:
        if f.name in _SKIP:
            continue
        if pa.types.is_integer(f.type) or pa.types.is_floating(f.type) or pa.types.is_boolean(f.type):
            out.append((f.name, _column_label(f.name), _column_unit(f.name, units)))
    return sorted(out, key=lambda x: (column_group(x[0]) == OWN_COLUMNS, column_group(x[0]), x[1]))


def lineage_series(lineage, column: str, max_points_per_gen: "int | None" = None) -> dict:
    """One column over a whole lineage, generation after generation.

    Each generation's own clock starts at 0 (global_time resets at division),
    so generations are laid end to end on a lineage time axis. Only the followed
    cell (agent "0"*gen, or the summary's agent_id) is used -- not the daughter
    stubs written after a division."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.lineages import history_files, lineage_meta
    lin = Path(lineage)
    meta = lineage_meta(lin) or {"gens": [], "kept": None}
    agent_of = {g.get("gen"): g.get("agent_id") for g in meta["gens"]}
    divided_of = {g.get("gen"): g.get("divided") for g in meta["gens"]}
    from viva_wholecell_explorer.endings import is_cut
    cut = {g.get("gen") for g in meta["gens"] if is_cut(g.get("ends"))}
    distilled = lin / "distilled.pq"
    if meta["kept"] == "distilled":
        from viva_wholecell_explorer.integrity import check_parquet
        distilled = check_parquet(lin, [distilled])[0]
    per_gen, decimals = {}, None
    src = column
    if column.startswith("bulk:") and meta["kept"] == "distilled":
        # a distilled run keeps a few molecules as their own columns (its manifest says which)
        src = {sp: c for c, sp in column_species(lin).items()}.get(column[5:])
        if src is None:
            return {"column": column, "label": column[5:], "unit": "count", "time": [], "values": [],
                    "generations": [], "divisions": [], "not_kept": True}
    if column.startswith("bulk:") and src == column:   # one molecule's count, from every tick's bulk array
        per_gen = _bulk_per_gen(lin, column[5:], agent_of)
    elif meta["kept"] == "distilled" and distilled.exists():
        if src not in pq.read_schema(distilled).names:
            return {"column": column, "label": _column_label(column), "unit": _column_unit(column, _lineage_units(lin)), "time": [],
                    "values": [], "generations": [], "divisions": [], "not_kept": True}
        # a distilled table names its clock global_time (a runner's) or time (a study's own); one cell per
        # generation keeps no agent_id. Read what it has, as the lineage's summary does.
        schema = pq.read_schema(distilled)
        have, decimals = set(schema.names), stored_decimals(schema)
        clock = "global_time" if "global_time" in have else "time"
        t = pq.read_table(distilled, columns=[clock, "generation", src] + (["agent_id"] if "agent_id" in have else []))
        names = {src: column, clock: "global_time"}
        t = t.rename_columns([names.get(c, c) for c in t.column_names])
        for gen in sorted(set(t["generation"].to_pylist())):
            sub = t.filter(pc.equal(t["generation"], gen))
            agent = agent_of.get(gen) or "0" * int(gen)
            mine = sub.filter(pc.equal(sub["agent_id"], agent)) if "agent_id" in t.column_names else sub
            per_gen[int(gen)] = (mine if mine.num_rows else sub).sort_by("global_time")
    else:
        from viva_wholecell_explorer.integrity import check_parquet
        for f in check_parquet(lin, history_files(lin)):
            parts = {p.split("=", 1)[0]: p.split("=", 1)[1] for p in f.parts if "=" in p}
            if "generation" not in parts:
                continue
            gen = int(parts["generation"])
            if agent_of.get(gen) and parts.get("agent_id") != agent_of[gen]:
                continue
            schema = pq.read_schema(f)
            if column not in schema.names:
                continue
            decimals = stored_decimals(schema)
            per_gen.setdefault(gen, []).append(pq.read_table(f, columns=["global_time", column]))
        import pyarrow as pa
        per_gen = {g: pa.concat_tables(ts).sort_by("global_time") for g, ts in per_gen.items()}
    if agent_of:                  # only the generations the run completed -- not the stub after its last division
        per_gen = {g: v for g, v in per_gen.items() if g in agent_of}
    offset, time, values, divisions, out_gens = 0.0, [], [], [], []
    shown = recorded = 0                     # ticks drawn of those recorded: the chart says when fewer
    for gen in sorted(per_gen):
        tb = per_gen[gen]
        tt = np.asarray(tb["global_time"].to_numpy(), dtype=float)
        vv = np.asarray(tb[column].to_numpy(zero_copy_only=False), dtype=float)
        if not len(tt):
            continue
        tt = tt - tt[0]
        step = 1 if not max_points_per_gen else max(1, -(-len(tt) // max_points_per_gen))   # every tick
        idx = np.unique(np.concatenate([np.arange(0, len(tt), step), [len(tt) - 1]]))
        shown, recorded = shown + len(idx), recorded + len(tt)
        ok = vv[np.isfinite(vv)]
        out_gens.append({"gen": gen, "start_t": offset, "end_t": offset + float(tt[-1]), "run_name": meta.get("name"),
                         "lineage": str(lin.resolve()), "divided": divided_of.get(gen), "cut": gen in cut,
                         "first": float(ok[0]) if ok.size else None, "last": float(ok[-1]) if ok.size else None,
                         "mean": float(ok.mean()) if ok.size else None, "n_ticks": int(len(tt))})
        time += (tt[idx] + offset).tolist()
        values += [None if not np.isfinite(x) else float(x) for x in vv[idx]]
        offset += float(tt[-1]) + 1.0
        divisions.append(offset)
    is_bulk = column.startswith("bulk:")
    unit = "count" if is_bulk else _column_unit(column, _lineage_units(lin))
    return {"column": column, "label": column[5:] if is_bulk else _column_label(column),
            "unit": unit,
            "no_unit": not is_bulk and no_unit(column, unit, [np.nan if x is None else x for x in values], decimals),
            "time": time, "values": values, "generations": out_gens, "divisions": divisions[:-1],
            "ticks": {"shown": shown, "recorded": recorded}}


def _bulk_per_gen(lin: Path, species: str, agent_of: dict) -> dict:
    """generation -> table(global_time, bulk:<species>) from a full history's
    bulk__count arrays (the followed cell only). {} if the species is not there."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.lineages import history_files
    from viva_wholecell_explorer.integrity import check_parquet
    idx, out = None, {}
    for f in check_parquet(lin, history_files(lin)):
        parts = {p.split("=", 1)[0]: p.split("=", 1)[1] for p in f.parts if "=" in p}
        if "generation" not in parts:
            continue
        g = int(parts["generation"])
        if agent_of.get(g) and parts.get("agent_id") != agent_of[g]:
            continue
        if "bulk__count" not in pq.read_schema(f).names:
            return {}
        if idx is None:
            from viva_wholecell_explorer.lineages import bulk_ids
            ids = bulk_ids(f) or []
            if species not in molecule_ids.positions(ids):      # not recorded, or listed twice
                return {}
            idx = ids.index(species)
        t = pq.read_table(f, columns=["global_time", "bulk__count"])
        out.setdefault(g, []).append(pa.table({"global_time": t["global_time"],
                                               f"bulk:{species}": pc.list_element(t["bulk__count"], idx)}))
    return {g: pa.concat_tables(ts).sort_by("global_time") for g, ts in out.items()}


def chain_series(dirs, column: str, max_points_per_gen: "int | None" = None) -> dict:
    """lineage_series over several segments of one lineage (a run and the runs
    it resumed from / that resumed it), end to end; generations keep their own
    numbers, and where one segment ends and the next begins is marked."""
    if len(dirs) == 1:
        return dict(lineage_series(dirs[0], column, max_points_per_gen), segments=[])
    is_bulk = column.startswith("bulk:")
    out = {"column": column, "label": column[5:] if is_bulk else _column_label(column),
           "unit": "count" if is_bulk else _column_unit(column, _lineage_units(dirs[0])),
           "time": [], "values": [], "generations": [], "divisions": [], "segments": [],
           "ticks": {"shown": 0, "recorded": 0}}
    offset, seen = 0.0, set()
    for d in dirs:
        try:
            s = lineage_series(d, column, max_points_per_gen)
        except Exception:                       # a segment without this column: skip it, keep the rest
            continue
        # a run resumed from a saved state may record the generation it resumed from again: drop a
        # number already seen when the numbering continues; a run that numbers its own generations
        # from 1 again (one study continuing another) is kept whole
        restarts = bool(seen) and bool(s["generations"]) and min(g["gen"] for g in s["generations"]) == 1
        gens = [g for g in s["generations"] if restarts or g["gen"] not in seen]
        if not gens:
            continue
        keep = {g["gen"] for g in gens}
        out["no_unit"] = out.get("no_unit", False) or s.get("no_unit", False)
        seen |= keep
        t0 = min(g["start_t"] for g in gens)
        for t, v in zip(s["time"], s["values"]):
            if any(g["start_t"] <= t <= g["end_t"] for g in gens):
                out["time"].append(t - t0 + offset)
                out["values"].append(v)
                out["ticks"]["shown"] += 1
        out["ticks"]["recorded"] += sum(g.get("n_ticks", 0) for g in gens)
        for g in gens:
            out["generations"].append(dict(g, start_t=g["start_t"] - t0 + offset, end_t=g["end_t"] - t0 + offset,
                                           segment=str(d)))
        if out["generations"] and offset:
            out["segments"].append(offset)
        out["divisions"] += [x - t0 + offset for x in s["divisions"] if any(g["start_t"] < x <= g["end_t"] + 1 for g in gens)]
        offset = out["generations"][-1]["end_t"] + 1.0
        out["divisions"].append(offset)
    if out["divisions"]:
        out["divisions"] = out["divisions"][:-1]
    return out


# --------------------------------------------------------------------------- #
# what a process reports about itself: its own listener fields, over the run
# --------------------------------------------------------------------------- #

def process_reports(run, listeners: dict) -> list:
    """The scalar listener fields a process declares it writes (``listeners``: {listener: [columns]
    or None for all of that listener's}), summarised over the run's verified ticks: sum, mean, min,
    max and the ticks it was non-zero. What the process says about its own work; the Explorer
    reads nothing into the names (a field called ``..._cumulative`` may hold per-tick counts)."""
    import pyarrow as pa
    try:
        schema = history_schema(run)
    except Exception:                                  # noqa: BLE001 -- no history: nothing reported
        return []
    decimals = stored_decimals(schema)
    numeric = {f.name for f in schema
               if pa.types.is_integer(f.type) or pa.types.is_floating(f.type) or pa.types.is_boolean(f.type)}
    want = []
    for name, cols in listeners.items():
        prefix = f"listeners__{name}__"
        have = [c for c in schema.names if c.startswith(prefix) and c in numeric]
        want += [c for c in have if cols is None or c in cols]
    if not want:
        return []
    t = history_table(run, ["global_time"] + want)
    keep = np.isin(np.asarray(t["global_time"], dtype=float), np.asarray(run.times, dtype=float))
    out = []
    units = declared(run).get("column_units") or {}
    for c in want:
        v = np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=float)[keep]
        v = v[np.isfinite(v)]
        if not v.size:
            continue
        out.append({"column": c, "listener": c.split("__")[1], "label": _column_label(c), "unit": _column_unit(c, units),
                    "no_unit": no_unit(c, _column_unit(c, units), v, decimals), "sum": float(v.sum()), "mean": float(v.mean()), "min": float(v.min()), "max": float(v.max()),
                    "nonzero_ticks": int(np.count_nonzero(v)), "n_ticks": int(v.size)})
    return out
