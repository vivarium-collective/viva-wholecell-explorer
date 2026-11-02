"""Read a recorded ledger run (see :mod:`v2ecoli.browser.ledger`) for the browser.

For one model species this answers: what was its count over time, which
processes made or used it (gross and net), and when -- and, for runs recorded
with ledger version 2, in what order things happen within a tick: the sequence
of process calls, where bulk updates were applied (each batch verified), and
what partitioned processes requested, were granted, and used.
"""
from __future__ import annotations

import collections

import json
from pathlib import Path

import numpy as np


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


class RunLedger:
    def __init__(self, run_dir):
        self.dir = Path(run_dir)
        self.meta = json.loads((self.dir / "meta.json").read_text())
        z = np.load(self.dir / "ledger.npz")
        self.offsets = z["offsets"]
        self.tick = z["tick"]
        self.writer = z["writer"]
        self.delta = z["delta"]
        all_times = z["times"]
        # Serve only what the closure check covered. A checkpoint at time T
        # covers every tick with time <= T; a run that divided mid-chunk has
        # ticks after its last checkpoint that nothing verified.
        cps = self.meta["closure"]["checkpoints"]
        self.verified_until = float(cps[-1]["time"]) if cps else 0.0
        self.last_recorded = float(all_times[-1]) if len(all_times) else 0.0
        self.times = all_times[all_times <= self.verified_until]
        self.initial = z["initial"]
        self.bulk_ids = self.meta["bulk_ids"]
        self.species_index = {s: i for i, s in enumerate(self.bulk_ids)}
        self.writers = self.meta["writers"]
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
        i = self.species_index[species_id]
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
        i = self.species_index[species_id]
        lo, hi = int(self.offsets[i]), int(self.offsets[i + 1])
        t, w, d = self.tick[lo:hi], self.writer[lo:hi], self.delta[lo:hi]
        before = int(self.initial[i] + d[t < tick].sum())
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
            "last_recorded_s": self.last_recorded,
            "divided": m["divided"],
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
        }

    def species(self, species_id: str, n_bins: int = 60, top: int = 4) -> dict | None:
        i = self.species_index.get(species_id)
        if i is None:
            return None
        lo, hi = int(self.offsets[i]), int(self.offsets[i + 1])
        n_ticks = len(self.times)
        keep = self.tick[lo:hi] < n_ticks          # drop unverified trailing ticks
        tick, writer, delta = self.tick[lo:hi][keep], self.writer[lo:hi][keep], self.delta[lo:hi][keep]
        return self._summarize(species_id, int(self.initial[i]), tick, writer, delta, n_bins, top)

    def unique(self, utype: str, n_bins: int = 60, top: int = 4) -> dict | None:
        """Active entries of one unique-molecule type, and which processes
        created (made) and removed (used) them -- the same shape as species()."""
        if not self.has_unique or utype not in self.unique_types:
            return None
        t_i = self.unique_types.index(utype)
        n_ticks = len(self.times)
        m = (self.uniq_type == t_i) & (self.uniq_tick < n_ticks)
        tk, wr = self.uniq_tick[m], self.uniq_writer[m]
        tick = np.concatenate([tk, tk])
        writer = np.concatenate([wr, wr])
        delta = np.concatenate([self.uniq_added[m], -self.uniq_removed[m]])
        keep = delta != 0
        out = self._summarize(f"unique:{utype}", int(self.uniq_initial[t_i]),
                              tick[keep], writer[keep], delta[keep], n_bins, top)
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
        return int(self.initial[i]) + np.cumsum(per)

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
        t_i = self.unique_types.index(utype)
        n = len(self.times)
        m = (self.uniq_type == t_i) & (self.uniq_tick < n)
        per = np.bincount(self.uniq_tick[m], weights=self.uniq_added[m] - self.uniq_removed[m],
                          minlength=n)
        return int(self.uniq_initial[t_i]) + np.cumsum(per)

    def writer_unique(self) -> dict[int, dict[str, list[int]]]:
        """Per writer, unique records created / removed over the verified run."""
        if not self.has_unique:
            return {}
        if getattr(self, "_wu", None) is None:
            m = self.uniq_tick < len(self.times)
            out: dict[int, dict[str, list[int]]] = {}
            for w, t, a, r in zip(self.uniq_writer[m].tolist(), self.uniq_type[m].tolist(),
                                  self.uniq_added[m].tolist(), self.uniq_removed[m].tolist()):
                x = out.setdefault(w, {}).setdefault(self.unique_types[t], [0, 0])
                x[0] += a
                x[1] += r
            self._wu = out
        return self._wu

    def _summarize(self, species_id, initial, tick, writer, delta, n_bins, top) -> dict:
        n_ticks = len(self.times)

        # count after each tick = initial + cumulative recorded change
        per_tick = np.bincount(tick, weights=delta, minlength=n_ticks).astype(np.int64)
        counts = initial + np.cumsum(per_tick)
        t = np.concatenate([[0.0], self.times])
        c = np.concatenate([[initial], counts])

        # per-writer gross made / used and net
        rows = []
        for w in np.unique(writer):
            d = delta[writer == w]
            made, used = int(d[d > 0].sum()), int(-d[d < 0].sum())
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
            series.append({"label": self.writers[w]["label"], "values": v.astype(np.int64).tolist()})
        other = ~np.isin(writer, top_w)
        if other.any():
            v = np.bincount(bin_of_tick[tick[other]], weights=delta[other], minlength=n_bins)
            series.append({"label": "other processes", "values": v.astype(np.int64).tolist(),
                           "other": True})

        final = int(c[-1])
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

class MetabolismFluxes:
    """Per-tick FBA reaction fluxes for a run, from its parquet output.

    Metabolism's bulk change for metabolite i in a tick is
    ``round( sum_j S[i, j] * v_j * dt / counts_to_molar )`` where v is the
    ``fba_results.reaction_fluxes`` listener (mmol/L/s, in SORTED reaction-id
    order). Reactions in ``reaction_stoich`` are not the whole FBA: the
    maintenance-ATP reaction, translational GTP and the homeostatic pool
    targets are extra terms, and exchange species also trade with the
    environment. Whatever the listed reactions do not account for is returned
    as a remainder, never apportioned.

    Built once per run into ``metabolism_fluxes.npz`` (reaction-major float32,
    so one reaction's time series is contiguous).
    """

    FILE = "metabolism_fluxes.npz"

    def __init__(self, run: RunLedger):
        self.run = run
        path = run.dir / self.FILE
        if not path.exists():
            self._build(path)
        z = np.load(path)
        self.rxn_ids = [str(x) for x in z["rxn_ids"]]
        self.flux_t = z["flux_t"]                  # (n_rxn, n_rows) float32
        self.row_time = z["row_time"]
        self.c2m = z["c2m"]
        self.s_species, self.s_rxn, self.s_coeff = z["s_species"], z["s_rxn"], z["s_coeff"]
        self._row_of_time = {float(t): k for k, t in enumerate(self.row_time)}

    @staticmethod
    def available(run: RunLedger) -> bool:
        return (run.dir / MetabolismFluxes.FILE).exists() or bool(
            run.meta.get("parquet_dir") and Path(run.meta["parquet_dir"]).exists())

    def _build(self, path: Path):
        import tempfile
        import os
        import pyarrow as pa
        import pyarrow.parquet as pq

        pdir = Path(self.run.meta["parquet_dir"])
        files = sorted(pdir.glob("**/history/**/*.pq"))
        # the recorded cell only (the first generation's agent), not daughters
        files = _generation_files(files, self.run.meta)
        cols = ["global_time", "listeners__fba_results__reaction_fluxes",
                "listeners__enzyme_kinetics__counts_to_molar"]
        t = pa.concat_tables([pq.read_table(f, columns=cols) for f in files]).sort_by("global_time")
        raw = t["listeners__fba_results__reaction_fluxes"].to_numpy(zero_copy_only=False)
        n = max(len(x) for x in raw)
        flux = np.stack([np.asarray(x, np.float32) if len(x) == n else np.zeros(n, np.float32)
                         for x in raw])
        from v2ecoli.browser.name_index import load_sim_data
        sd = load_sim_data(Path(self.run.meta["cache_dir"]) / "simData.cPickle")
        rs = sd.process.metabolism.reaction_stoich
        rxn_ids = sorted(rs)            # the listener's order (verified against the ledger)
        if len(rxn_ids) != n:
            raise ValueError(f"{n} fluxes per row but {len(rxn_ids)} reactions in reaction_stoich")
        sp_index = self.run.species_index
        rows = [(sp_index[sp], j, float(c)) for j, rid in enumerate(rxn_ids)
                for sp, c in rs[rid].items() if sp in sp_index]
        s_sp, s_rx, s_co = (np.asarray(x) for x in zip(*rows))
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp.npz")
        os.close(fd)
        np.savez(tmp, rxn_ids=np.asarray(rxn_ids), flux_t=np.ascontiguousarray(flux.T),
                 row_time=t["global_time"].to_numpy().astype(np.float64),
                 c2m=t["listeners__enzyme_kinetics__counts_to_molar"].to_numpy().astype(np.float64),
                 s_species=s_sp.astype(np.int32), s_rxn=s_rx.astype(np.int32),
                 s_coeff=s_co.astype(np.float64))
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)

    def split(self, species_id: str, top: int = 15) -> dict | None:
        run = self.run
        i = run.species_index.get(species_id)
        if i is None:
            return None
        n_ticks = len(run.times)
        rows = np.array([self._row_of_time.get(float(t), -1) for t in run.times])
        have = rows >= 0
        sel = self.s_species == i
        rx, co = self.s_rxn[sel], self.s_coeff[sel]
        # metabolism's recorded change per tick (the ground truth)
        mw = next((k for k, w in enumerate(run.writers)
                   if w["path"].rsplit("/", 1)[-1] == "ecoli-metabolism"), None)
        lo, hi = int(run.offsets[i]), int(run.offsets[i + 1])
        tk, w, d = run.tick[lo:hi], run.writer[lo:hi], run.delta[lo:hi]
        m = (w == mw) & (tk < n_ticks)
        recorded = np.zeros(n_ticks)
        np.add.at(recorded, tk[m], d[m])
        if not rx.size and not recorded.any():
            return None
        inv_c2m = np.zeros(n_ticks)
        inv_c2m[have] = 1.0 / self.c2m[rows[have]]
        per = {}                         # merged reaction id -> per-tick count contribution
        for j, c in zip(rx.tolist(), co.tolist()):
            series = np.zeros(n_ticks)
            series[have] = self.flux_t[j, rows[have]].astype(np.float64) * c
            series *= inv_c2m             # dt = 1 s per tick
            rid = self.rxn_ids[j]
            key = rid[: -len(" (reverse)")] if rid.endswith(" (reverse)") else rid
            per[key] = per.get(key, 0) + series
        listed = sum(per.values()) if per else np.zeros(n_ticks)
        remainder = recorded - listed
        rows_out = []
        for rid, s in per.items():
            made, used = float(s[s > 0].sum()) + 0.0, float(-s[s < 0].sum()) + 0.0
            if made or used:
                rows_out.append({"reaction": rid, "made": made, "used": used, "net": made - used})
        rows_out.sort(key=lambda r: -(r["made"] + r["used"]))
        rest = rows_out[top:]
        abs_rem = np.abs(remainder[have])
        return {
            "species": species_id,
            "recorded_net": float(recorded.sum()),
            "listed_net": float(listed.sum()),
            "remainder": {
                "made": float(remainder[remainder > 0].sum()),
                "used": float(-remainder[remainder < 0].sum()),
                "net": float(remainder.sum()),
                "max_abs_per_tick": float(abs_rem.max()) if abs_rem.size else 0.0,
                "mean_abs_per_tick": float(abs_rem.mean()) if abs_rem.size else 0.0,
            },
            "reactions": rows_out[:top],
            "n_reactions": len(rows_out),
            "others": {"n": len(rest), "made": sum(r["made"] for r in rest),
                       "used": sum(r["used"] for r in rest),
                       "net": sum(r["net"] for r in rest)},
        }


class ReactionRates:
    """Mean rate of every FBA reaction over a run's verified window, in
    reactions per second (flux / counts_to_molar), and for kinetically
    constrained reactions the kinetic target FBA was steered towards.

    ``enzyme_kinetics.target_fluxes`` / ``actual_fluxes`` are in the order of
    metabolism's ``kinetics_constrained_reactions`` (from the process catalog);
    ``actual_fluxes`` equals the reaction's ``fba_results`` flux, which the
    tests check, so the order is verified rather than assumed.
    """

    FILE = "kinetic_fluxes.npz"

    def __init__(self, run: RunLedger, kinetic_order: list[str] | None = None):
        mf = MetabolismFluxes(run)
        rows = np.array([mf._row_of_time.get(float(t), -1) for t in run.times])
        keep = rows >= 0
        rows = rows[keep]
        inv = 1.0 / mf.c2m[rows]
        mf._idx = {r: k for k, r in enumerate(mf.rxn_ids)}
        self._mf, self._rows, self._inv = mf, rows, inv
        self._times = np.asarray(run.times, float)[keep]
        rate = (mf.flux_t[:, rows].astype(np.float64) * inv).mean(axis=1) if len(rows) else \
            np.zeros(len(mf.rxn_ids))
        self.rate = {rid: float(r) for rid, r in zip(mf.rxn_ids, rate)}
        self.kinetic = {}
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
                    for j, rid in enumerate(kinetic_order):
                        self.kinetic[rid] = {"target": float(tgt[j]), "actual": float(act[j])}

    @staticmethod
    def _build(run: RunLedger, path: Path):
        import os
        import tempfile
        import pyarrow as pa
        import pyarrow.parquet as pq
        files = sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq"))
        files = _generation_files(files, run.meta)
        cols = ["global_time", "listeners__enzyme_kinetics__target_fluxes",
                "listeners__enzyme_kinetics__actual_fluxes", "listeners__enzyme_kinetics__counts_to_molar"]
        t = pa.concat_tables([pq.read_table(f, columns=cols) for f in files]).sort_by("global_time")

        def mat(col):
            raw = t[col].to_numpy(zero_copy_only=False)
            n = max(len(x) for x in raw if x is not None)
            return np.stack([np.asarray(x, np.float64) if x is not None and len(x) == n
                             else np.full(n, np.nan) for x in raw]).T
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp.npz")
        os.close(fd)
        np.savez(tmp, target=mat(cols[1]), actual=mat(cols[2]),
                 c2m=t[cols[3]].to_numpy().astype(np.float64),
                 row_time=t["global_time"].to_numpy().astype(np.float64))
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
        rows = self._rows
        net = np.zeros(len(rows))
        if j is not None:
            net += mf.flux_t[j, rows].astype(np.float64) * self._inv
        if jr is not None:
            net -= mf.flux_t[jr, rows].astype(np.float64) * self._inv
        return {"time": self._times.tolist(), "rate": net.tolist(), "reversible": jr is not None and j is not None}

    def of(self, rid: str) -> dict | None:
        fwd, rev = self.rate.get(rid), self.rate.get(rid + " (reverse)")
        if fwd is None and rev is None:
            return None
        if fwd is None:                 # reverse-only: shown in its real direction
            fwd, rev = rev, None
        out = {"forward": fwd, "reverse": rev, "net": (fwd or 0.0) - (rev or 0.0)}
        for key, direction in ((rid, "forward"), (rid + " (reverse)", "reverse")):
            if key in self.kinetic:
                out["kinetic"] = dict(self.kinetic[key], direction=direction)
                break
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
            raise ValueError(f"{X.shape[0]} exchange fluxes per row but {len(self.ids)} exchange molecules")
        self.mean = X.mean(axis=1) if X.shape[1] else np.zeros(len(self.ids))
        self.lo = X.min(axis=1) if X.shape[1] else self.mean
        self.hi = X.max(axis=1) if X.shape[1] else self.mean
        self.media_ids = [str(m) for m in z["media_ids"]]

    @staticmethod
    def _build(run: RunLedger, path: Path):
        import os
        import tempfile
        import pyarrow as pa
        import pyarrow.parquet as pq
        files = sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq"))
        files = _generation_files(files, run.meta)
        cols = ["global_time", "listeners__fba_results__external_exchange_fluxes",
                "listeners__fba_results__media_id"]
        t = pa.concat_tables([pq.read_table(f, columns=cols) for f in files]).sort_by("global_time")
        raw = t[cols[1]].to_numpy(zero_copy_only=False)
        n = max(len(x) for x in raw if x is not None)
        flux = np.stack([np.asarray(x, np.float64) if x is not None and len(x) == n else np.full(n, np.nan)
                         for x in raw]).T
        media = sorted({str(m) for m in t[cols[2]].to_pylist() if m})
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
    touched = int(np.count_nonzero(made + used))
    molecules = [{"species": run.bulk_ids[i], "made": int(made[i]), "used": int(used[i]),
                  "net": int(made[i] - used[i])} for i in order[:top] if made[i] + used[i] > 0]
    rest = order[top:touched]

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
        "made_total": int(made.sum()), "used_total": int(used.sum()),
        "molecules": molecules,
        "others": {"n": int(len(rest)), "made": int(made[rest].sum()), "used": int(used[rest].sum())},
        "unique": run.writer_unique().get(w, {}),
        "bins": {"t0": [float(t[e]) for e in edges[:-1]],
                 "t1": [float(run.times[min(e, n_ticks) - 1]) for e in edges[1:]],
                 "series": [{"label": "made", "values": made_b.astype(np.int64).tolist(), "color": "--made"},
                            {"label": "used", "values": used_b.astype(np.int64).tolist(), "color": "--used"}]},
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
                         "used": int(used[i])} for i in idx]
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
    cols = np.ones(len(run.bulk_ids), bool)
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
    involved = sorted({a for a, _ in links} | {b for _, b in links})
    order_pos = {}
    if run.has_order:
        for i, s in enumerate(run.order()["steps"]):
            order_pos.setdefault(s["writer"], i)
    nodes = [{"writer": w, "path": run.writers[w]["path"], "label": run.writers[w]["label"],
              "position": order_pos.get(w),
              "made": float(made[w, cols].sum()) / n_t, "used": float(used[w, cols].sum()) / n_t}
             for w in sorted(involved, key=lambda w: (order_pos.get(w, 1e9), w))]
    out_links = []
    for (a, b), x in links.items():
        out_links.append({"from": a, "to": b, "per_tick": x["amount"] / n_t,
                          "species": [dict(s, per_tick=s["amount"] / n_t) for s in x["species"]],
                          "unique": [dict(u, per_tick=u["amount"] / n_t) for u in x.get("unique", [])]})
    out_links.sort(key=lambda l: -(l["per_tick"] + sum(u["per_tick"] for u in l["unique"])))
    return {"nodes": nodes, "links": out_links, "n_ticks": n_t}


RunLedger.process_map = _process_map


class CellSeries:
    """The whole cell over a run, from the listeners (not reconstructed from
    bulk counts): masses, volume, growth, ppGpp, tRNA charging and ribosome
    elongation rate, plus unique-molecule counts from the ledger (oriC,
    replisomes, chromosomes, active RNAP and ribosomes). Only the verified
    window (``run.times``) is served."""

    FILE = "cell_series.npz"
    VERSION = 1
    # name -> (listener column, units, reduce a vector by)
    COLUMNS = {
        "dry_mass": ("listeners__mass__dry_mass", "fg", None),
        "cell_mass": ("listeners__mass__cell_mass", "fg", None),
        "protein_mass": ("listeners__mass__protein_mass", "fg", None),
        "rna_mass": ("listeners__mass__rna_mass", "fg", None),
        "dna_mass": ("listeners__mass__dna_mass", "fg", None),
        "small_molecule_mass": ("listeners__mass__smallMolecule_mass", "fg", None),
        "volume": ("listeners__mass__volume", "fL", None),
        "n_oric": ("listeners__replication_data__number_of_oric", "", None),
        "ppgpp": ("listeners__growth_limits__ppgpp_conc", "µM", None),
        "trna_charged": ("listeners__growth_limits__fraction_trna_charged", "", "mean"),
        "elongation_rate": ("listeners__ribosome_data__effective_elongation_rate", "aa/s", None),
    }
    UNIQUE = {"replisomes": "active_replisome", "chromosomes": "full_chromosome",
              "active_rnap": "active_RNAP", "active_ribosomes": "active_ribosome"}

    def __init__(self, run: RunLedger):
        path = run.dir / self.FILE
        z = None
        if path.exists():
            z = np.load(path, allow_pickle=False)
            if int(z["version"]) != self.VERSION:
                z = None
        if z is None:
            self._build(run, path)
            z = np.load(path, allow_pickle=False)
        row_of = {float(t): k for k, t in enumerate(z["row_time"])}
        keep = [(i, row_of[float(t)]) for i, t in enumerate(run.times) if float(t) in row_of]
        ti = np.array([a for a, _ in keep], dtype=int)
        rows = np.array([b for _, b in keep], dtype=int)
        self.time = np.asarray(run.times, dtype=float)[ti]
        self.series = {}
        for name in self.COLUMNS:
            if name in z.files:
                self.series[name] = z[name][rows]
        for name, utype in self.UNIQUE.items():
            c = run.unique_counts(utype)
            if c is not None:
                self.series[name] = np.asarray(c, dtype=float)[ti]
        self.units = {k: u for k, (_, u, _) in self.COLUMNS.items()}

    @classmethod
    def available(cls, run: RunLedger) -> bool:
        return bool(run.meta.get("parquet_dir")) or (run.dir / cls.FILE).exists()

    @classmethod
    def _build(cls, run: RunLedger, path: Path):
        import os
        import tempfile
        import pyarrow as pa
        import pyarrow.parquet as pq
        files = _generation_files(sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq")), run.meta)
        have = set(pq.read_schema(files[0]).names)
        cols = ["global_time"] + [c for c, _, _ in cls.COLUMNS.values() if c in have]
        t = pa.concat_tables([pq.read_table(f, columns=[c for c in cols if c in set(pq.read_schema(f).names)])
                              for f in files], promote_options="permissive").sort_by("global_time")
        out = {"row_time": t["global_time"].to_numpy().astype(np.float64), "version": np.array(cls.VERSION)}
        for name, (c, _, reduce) in cls.COLUMNS.items():
            if c not in t.column_names:
                continue
            if reduce == "mean":
                vals = t[c].to_pylist()
                out[name] = np.array([float(np.mean(v)) if v else np.nan for v in vals])
            else:
                out[name] = np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=np.float64)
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
        if dm is not None and len(dm) > 1 and dm[0] > 0:
            fold = float(dm[-1] / dm[0])
            s.update(dry_mass_start=float(dm[0]), dry_mass_end=float(dm[-1]), dry_mass_fold=fold)
            # exponential growth over the window: doubling time from the mass fold
            if fold > 1:
                s["doubling_min"] = s["duration_min"] * np.log(2) / np.log(fold)
        v = self.series.get("volume")
        if v is not None and len(v):
            s.update(volume_start=float(v[0]), volume_end=float(v[-1]))
        for k in ("ppgpp", "elongation_rate", "trna_charged"):
            x = self.series.get(k)
            if x is not None and np.isfinite(x).any():
                s[k + "_mean"] = float(np.nanmean(x))
        pm = self.series.get("protein_mass")
        if pm is not None and dm is not None:
            s["protein_fraction_start"] = float(pm[0] / dm[0])
            s["protein_fraction_end"] = float(pm[-1] / dm[-1])
        return s
