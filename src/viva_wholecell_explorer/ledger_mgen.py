"""Recording a viva-mgen run: the same ledger as v2ecoli's and vEcoli's (``ledger.py``), from viva-mgen's
process-bigraph cell.

viva-mgen keeps its molecules as per-gene amounts, not a bulk array: each gene's RNA
(``transcriptome/rna_counts``), each protein (``proteome/protein_counts``), and pooled metabolites
(``metabolism/atp``, ``gtp`` ...). Its processes return changes, which the cell adds to its stores. The
recorder hooks every process's ``update`` and credits each change to an RNA, a protein, ATP or GTP to the
process that made it, summed over time bins (``--bin``, 60 s by default: the model steps every second,
and protein decay alone touches every protein every step). After each bin it checks that the initial
amounts plus every recorded change equal the cell's own amounts, as the E. coli recorders check every
tick; a bin that fails stops the verified window there.

Amounts are kept as the model keeps them: RNA counts are whole numbers, protein amounts are not, so the
ledger holds real-number changes (meta ``"counts": "continuous"``). Species are named as viva-mgen's name
index names them: a gene's RNA ``<gene>[c]``, its protein ``<gene>_MONOMER[c]``, ATP ``atp[c]``.

viva-mgen's metabolism solves a flux balance over its reaction network every step but passes on only growth,
ATP and GTP. The recorder keeps every reaction's flux as well (``FbaFluxes``): it takes each solution as the
metabolism process makes it and saves each reaction's mean flux over each bin in ``reaction_fluxes.npz``
(``run_view.ReactionFluxes``), in the unit the reaction network's own file states. A bin whose solves all
failed is NaN, never 0.

The cell's scalar observables (mass, growth rate, replication, ATP production ...) are kept every bin in
``measurements.npz``, as ``listeners__<group>__<field>`` columns; the viewer reads them as the run's
per-tick output (``run_view.RunLedger.read_history``). viva-mgen's environment has no pyarrow, so no
parquet is written.

Runs in viva-mgen's own environment, from its checkout:
    python -m viva_wholecell_explorer.ledger_mgen --cache <viva-mgen>/datasets --out <run dir>
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

LEDGER_VERSION = 4
#: stores recorded molecule by molecule: (group, store) in the cell -> what a key in it names
GENE_STORES = {("transcriptome", "rna_counts"): "rna", ("proteome", "protein_counts"): "protein"}
#: pooled metabolites recorded as one species each: (group, store) -> the name index's species
POOL_STORES = {("metabolism", "atp"): "atp[c]", ("metabolism", "gtp"): "gtp[c]"}
#: complexes, by complex id (the knowledge base's, as the name index names them): the store the
#: complexation process writes; a complex appears in it only once formed, so every known one is recorded
COMPLEX_STORE = ("proteome", "complexes")
#: what a recording covers, said to whoever reads it (meta "covers", shown on a page it has nothing for);
#: not "recorded", which in a run's metadata means a run opened from a lineage's own output
COVERS = ("each gene's RNA and protein, the complexes, and the ATP and GTP pools; the model keeps no amount "
            "of the other metabolites, only pooled NTP and amino acids")
#: the unit of the fluxes of viva-mgen's metabolic network, as its SBML file (``ips189.sbml.xml``) states it
#: (unitDefinition ``mmol_per_gDW_per_hr``)
FLUX_UNIT = "mmol/gDW/h"
#: a recorded amount and the cell's own agree to within this (float sums of up to millions of changes)
RTOL, ATOL = 1e-9, 1e-6


def gene_keys(genes) -> "tuple[dict, dict]":
    """How viva-mgen's per-gene keys name genes: a key is a gene's symbol, or its id when it has none
    (``expression_defaults._build_panel``). A key names a gene when it is that gene's id, or the symbol
    of exactly one gene. Returns (key -> gene id, symbol -> the genes a shared symbol stands for)."""
    by_symbol: dict = {}
    for g in genes:
        if g.get("symbol"):
            by_symbol.setdefault(g["symbol"], []).append(g["gene_id"])
    out = {g["gene_id"]: g["gene_id"] for g in genes}
    for sym, ids in by_symbol.items():
        if len(ids) == 1:
            out.setdefault(sym, ids[0])
    return out, {sym: ids for sym, ids in by_symbol.items() if len(ids) > 1}


def _species_of_gene(gene_id: str, kind: str) -> str:
    return f"{gene_id}_MONOMER[c]" if kind == "protein" else f"{gene_id}[c]"


def _git_commit(repo) -> "str | None":
    try:
        return subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip() or None
    except (OSError, subprocess.CalledProcessError):
        return None


def _atomic_write_json(path: Path, obj) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1), encoding="utf-8")
    os.replace(tmp, path)


class MgenRecorder:
    """Hooks a viva-mgen composite's processes and keeps, per time bin, each process's change to each
    recorded species. ``sim`` is a ``process_bigraph.Composite`` built from ``build_mgen``."""

    def __init__(self, sim, gene_ids: dict, complex_ids=()):
        self.sim = sim
        cell = sim.state["cell"]
        self.bulk_ids, self._index = [], {}
        for (group, store), kind in GENE_STORES.items():
            for key in sorted((cell.get(group) or {}).get(store) or {}):
                gid = gene_ids.get(key, key)
                sid = _species_of_gene(gid, kind)
                if sid not in self._index:
                    self._index[(group, store, key)] = len(self.bulk_ids)
                    self.bulk_ids.append(sid)
        for (group, store), sid in POOL_STORES.items():
            if store in (cell.get(group) or {}):
                self._index[(group, store, None)] = len(self.bulk_ids)
                self.bulk_ids.append(sid)
        group, store = COMPLEX_STORE
        if store in (cell.get(group) or {}):
            for cx in sorted(complex_ids):
                self._index[(group, store, cx)] = len(self.bulk_ids)
                self.bulk_ids.append(f"{cx}[c]")
        self.n = len(self.bulk_ids)
        # keys that name no single gene (a symbol two genes share, or a name viva-mgen adds to its panel):
        # recorded under the key itself, so they appear in the ledger but on no gene's page
        self.unmatched = sorted({key for (group, store, key) in self._index
                                 if (group, store) in GENE_STORES and key not in gene_ids})
        self.writers, self._acc = [], []
        self.unparsed = 0
        for name, node in sim.state.items():
            if isinstance(node, dict) and "instance" in node and isinstance(node.get("outputs"), dict):
                self._hook(name, node)
        self.initial = self.amounts()

    def _hook(self, name, node):
        ports = {}
        for port, path in node["outputs"].items():
            if isinstance(path, (list, tuple)) and len(path) >= 3 and path[0] == "cell":
                key = (str(path[1]), str(path[2]))
                if key in GENE_STORES or key in POOL_STORES or key == COMPLEX_STORE:
                    ports[port] = key
        if not ports:
            return
        w = len(self.writers)
        self.writers.append({"path": name, "label": name.replace("_", " ")})
        self._acc.append(np.zeros(self.n))
        inst, acc, index = node["instance"], self._acc[w], self._index
        orig = inst.update

        def update(*args, **kwargs):
            out = orig(*args, **kwargs)
            for port, (group, store) in ports.items():
                val = (out or {}).get(port)
                if val is None:
                    continue
                if isinstance(val, dict):
                    for k, v in val.items():
                        i = index.get((group, store, k))
                        if i is None or not isinstance(v, (int, float)):
                            # the complexes store also holds per-gene keys it never writes: only a change
                            # there is unaccounted for
                            if v:
                                self.unparsed += 1
                            continue
                        acc[i] += v
                elif isinstance(val, (int, float)):
                    acc[index[(group, store, None)]] += val
                else:
                    self.unparsed += 1
            return out

        inst.update = update

    def amounts(self) -> np.ndarray:
        """The cell's own amount of every recorded species, now."""
        cell = self.sim.state["cell"]
        out = np.zeros(self.n)
        for (group, store, key), i in self._index.items():
            v = (cell.get(group) or {}).get(store)
            out[i] = float((v or {}).get(key, 0.0)) if key is not None else float(v or 0.0)
        return out

    def take_bin(self):
        """(writer, species, change) for the changes since the last bin; clears them."""
        rows = []
        for w, acc in enumerate(self._acc):
            nz = np.flatnonzero(acc)
            rows += [(w, int(i), float(acc[i])) for i in nz]
            acc[:] = 0.0
        return rows


class FbaFluxes:
    """Every reaction's flux, from each flux-balance solution a process of the cell makes: a process holding a
    reaction network (``_model``, with ``reactions`` and ``optimize``) has the network's ``optimize`` watched
    while its own ``update`` runs, and nowhere else (the network object may be shared). Fluxes are summed per
    bin and averaged over the bin's successful solves."""

    def __init__(self, sim):
        self.rxn_ids, self._sum, self._n = None, None, 0
        self.failed = 0
        for node in sim.state.values():
            inst = node.get("instance") if isinstance(node, dict) else None
            net = getattr(inst, "_model", None)
            if net is not None and hasattr(net, "optimize") and hasattr(net, "reactions"):
                self._watch(inst, net)
                return

    def _watch(self, inst, net):
        self.rxn_ids = [r.id for r in net.reactions]
        self._sum = np.zeros(len(self.rxn_ids))
        orig_update, orig_opt = inst.update, net.optimize

        def optimize(*args, **kwargs):
            sol = orig_opt(*args, **kwargs)
            if sol.status == "optimal":
                v = sol.fluxes
                if list(v.index) != self.rxn_ids:            # the network's order, always; by id if not
                    v = v.reindex(self.rxn_ids)
                self._sum += v.to_numpy(np.float64)          # a reaction a solution lacks: NaN for the bin
                self._n += 1
            else:
                self.failed += 1
            return sol

        def update(*args, **kwargs):
            net.optimize = optimize
            try:
                return orig_update(*args, **kwargs)
            finally:
                del net.optimize                              # back to the class's own

        inst.update = update

    def take_bin(self) -> "np.ndarray | None":
        """Each reaction's mean flux over the bin's successful solves (NaN where none succeeded); clears them."""
        if self.rxn_ids is None:
            return None
        out = self._sum / self._n if self._n else np.full(len(self.rxn_ids), np.nan)
        self._sum[:] = 0.0
        self._n = 0
        return out


def snapshot_stores(sim) -> set:
    """The cell's stores a process overwrites with a value it computes each step (``overwrite[...]`` outputs:
    volume, the RNA + protein + DNA mass ...), as (group, store). Before the first step no process has
    computed them, so the cell's value there is a placeholder, not a measurement."""
    out = set()
    for node in sim.state.values():
        inst = node.get("instance") if isinstance(node, dict) else None
        wires = node.get("outputs") if isinstance(node, dict) else None
        if inst is None or not isinstance(wires, dict) or not hasattr(inst, "outputs"):
            continue
        try:
            types = inst.outputs() or {}
        except Exception:                                    # a process that cannot list its outputs here
            continue
        for port, path in wires.items():
            if (isinstance(path, (list, tuple)) and len(path) >= 3 and path[0] == "cell"
                    and str(types.get(port, "")).startswith("overwrite")):
                out.add((str(path[1]), str(path[2])))
    return out


def _measured_at_start(cols: dict, snapshots: set) -> dict:
    """The cell's measurements before any step: a snapshot no process has computed yet is left out (blank)."""
    return {c: v for c, v in cols.items() if tuple(c.split("__")[1:3]) not in snapshots}


def _scalars(cell) -> dict:
    """The cell's scalar observables, as the process catalog declares them (one rule for both)."""
    from viva_wholecell_explorer_builders.mgen import measurement_columns
    return measurement_columns(cell)


def record_run(repo, cache_dir, out_dir, duration, seed=0, bin_s=60.0, step_s=1.0) -> dict:
    from process_bigraph import Composite
    from viva_mgen import kb
    from viva_mgen.composites import build_mgen
    from viva_mgen.core import build_core
    from viva_wholecell_explorer_builders.mgen import build_sha256

    repo, cache_dir, out_dir = Path(repo).resolve(), Path(cache_dir).resolve(), Path(out_dir)
    if (out_dir / "meta.json").exists():
        raise SystemExit(f"{out_dir} already holds a recording")
    out_dir.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("VIVA_MGEN_DATASETS", str(cache_dir))

    gene_ids, unmatched = gene_keys(kb.load_genes())
    # what each gene makes, from viva-mgen's expression table: a protein entry of a gene that makes no protein
    # (an rRNA, tRNA or small RNA) is the model's own, kept in the ledger and listed
    import csv
    with open(cache_dir / "karr_gene_expression.csv", newline="", encoding="utf-8") as fh:
        rna_type = {r["gene_id"]: r.get("rna_type") or "mRNA" for r in csv.DictReader(fh)}

    cplx = kb.load_karr_complexes()
    complex_ids = set(cplx.get("monomer_only_complexes") or {}) | set(cplx.get("rna_or_subcomplex_complexes") or {}) \
        | set(cplx.get("ribosome") or {})
    core = build_core()
    doc = build_mgen(core, interval=step_s, seed=seed)
    doc.pop("emitter", None)                     # the recorder reads the cell itself, every bin
    sim = Composite({"state": doc}, core=core)
    rec = MgenRecorder(sim, gene_ids, complex_ids)
    fba = FbaFluxes(sim)
    flux_rows = []

    times, rows, checks, failures, checkpoints, cp_counts = [], [], [], [], [], []
    cum = np.zeros(rec.n)
    # each bin's measurements by column; the columns are every one any bin records (a map a process fills
    # only after the first step, such as the dry mass by component, included): one a bin lacks is NaN
    series = []
    t0 = float(sim.state.get("global_time", 0.0))
    snapshots = snapshot_stores(sim)
    first_all = _scalars(sim.state["cell"])
    first = _measured_at_start(first_all, snapshots)
    series.append((t0, first))
    divided, t = False, t0
    while t - t0 < duration - 1e-9:
        sim.run(min(bin_s, duration - (t - t0)))
        t = float(sim.state.get("global_time", t + bin_s))
        tick = len(times)
        times.append(t)
        got = rec.take_bin()
        fx = fba.take_bin()
        if fx is not None:
            flux_rows.append(fx)
        rows += [(tick, w, i, d) for w, i, d in got]
        for _, i, d in got:
            cum[i] += d
        actual = rec.amounts()
        expected = rec.initial + cum
        ok = np.isclose(actual, expected, rtol=RTOL, atol=ATOL)
        checks.append(bool(ok.all()))
        if not ok.all() and len(failures) < 5:
            bad = np.flatnonzero(~ok)
            failures.append({"time": t, "mismatched_species": int(bad.size),
                             "examples": {rec.bulk_ids[i]: {"expected": float(expected[i]), "actual": float(actual[i])}
                                          for i in bad[:5]}})
        if tick % 10 == 0 or t - t0 >= duration - 1e-9:
            checkpoints.append({"time": t, "rows": len(rows), "mismatched_species": int((~ok).sum()),
                                "examples": {}})
            cp_counts.append(actual)
        cell = sim.state["cell"]
        series.append((t, _scalars(cell)))
        print(f"  t={int(round(t - t0)):6d}s rows={len(rows)} checked={'ok' if ok.all() else 'MISMATCH'}", flush=True)
        if float(((cell.get("division") or {}).get("divided")) or 0.0) >= 1.0:
            divided = True
            break

    # ---- store, grouped by molecule (time order within each), as ledger.py does ----------------
    tick_a = np.asarray([r[0] for r in rows], np.int32)
    writer_a = np.asarray([r[1] for r in rows], np.int16)
    idx_a = np.asarray([r[2] for r in rows], np.int64)
    delta_a = np.asarray([r[3] for r in rows], np.float64)
    order = np.argsort(idx_a, kind="stable")
    offsets = np.concatenate([[0], np.cumsum(np.bincount(idx_a, minlength=rec.n))]).astype(np.int64)
    n_ticks = len(times)
    tmp = out_dir / "ledger.tmp.npz"
    np.savez_compressed(
        tmp, offsets=offsets, tick=tick_a[order], writer=writer_a[order], delta=delta_a[order],
        times=np.asarray(times, np.float64), initial=rec.initial.astype(np.float64),
        checkpoint_times=np.asarray([c["time"] for c in checkpoints], np.float64),
        checkpoint_counts=np.stack(cp_counts) if cp_counts else np.zeros((0, rec.n)),
        tick_check_tick=np.arange(n_ticks, dtype=np.int32),
        tick_check_bulk=np.asarray(checks, np.int8), tick_check_unique=np.ones(n_ticks, np.int8))
    os.replace(tmp, out_dir / "ledger.npz")
    tmp = out_dir / "measurements.tmp.npz"
    names = sorted({c for _, vals in series for c in vals})
    arr = np.asarray([[tt] + [vals.get(c, np.nan) for c in names] for tt, vals in series], np.float64)
    np.savez_compressed(tmp, columns=np.asarray(["global_time"] + names), values=arr)
    os.replace(tmp, out_dir / "measurements.npz")

    if flux_rows:
        tmp = out_dir / "reaction_fluxes.tmp.npz"
        np.savez_compressed(tmp, rxn_ids=np.asarray(fba.rxn_ids), flux_t=np.stack(flux_rows, axis=1).astype(np.float32),
                            row_time=np.asarray(times, np.float64), unit=np.asarray(FLUX_UNIT))
        os.replace(tmp, out_dir / "reaction_fluxes.npz")

    meta = {
        "ledger_version": LEDGER_VERSION,
        "model": "viva-mgen",
        "counts": "continuous",
        "created": _dt.datetime.now().isoformat(timespec="seconds"),
        "git_commit": _git_commit(repo),
        "cache_dir": str(cache_dir),
        "sim_data_sha256": build_sha256(cache_dir),
        "seed": seed,
        "generation": 1,
        "parquet_agent_id": None,
        "parquet_dir": None,
        "measurements": "measurements.npz",
        "covers": COVERS,
        "requested_duration_s": duration,
        "simulated_s": (times[-1] - t0) if times else 0.0,
        "start_time_s": t0,
        "step_s": step_s,
        "bin_s": bin_s,
        "divided": divided,
        "agent_id": "cell",
        "n_ticks": n_ticks,
        "n_rows": len(rows),
        "writers": rec.writers,
        "bulk_ids": rec.bulk_ids,
        "closure": {"verified": bool(all(checks)), "checkpoints": checkpoints},
        "non_integral_deltas": None,
        "unparsed_update_items": rec.unparsed,
        # every reaction's flux, per bin (reaction_fluxes.npz); solves that failed, not counted in the means
        "reaction_fluxes": "reaction_fluxes.npz" if flux_rows else None,
        "failed_flux_solves": fba.failed,
        # measurements left blank at the start: snapshots no process had computed before the first step
        "unmeasured_at_start": sorted(set(first_all) - set(first)),
        # per-gene keys of viva-mgen's that name no single gene: kept under the key's own name
        "unmatched_gene_keys": {k: unmatched.get(k, []) for k in rec.unmatched},
        # protein entries viva-mgen keeps for genes that make no protein (their RNA type is not mRNA)
        "non_coding_protein_entries": sorted(s for s in rec.bulk_ids if s.endswith("_MONOMER[c]")
                                             and rna_type.get(s[:-len("_MONOMER[c]")], "mRNA") != "mRNA"),
        "tick_checks": {"n": n_ticks, "bulk_failed": int(sum(not c for c in checks)), "unique_failed": 0,
                        "last_tick": n_ticks - 1 if n_ticks else None, "failures": failures},
    }
    _atomic_write_json(out_dir / "meta.json", meta)
    return meta


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m viva_wholecell_explorer.ledger_mgen",
                                 description=__doc__.splitlines()[0])
    ap.add_argument("--repo", default=".", help="the viva-mgen checkout (default: the current folder)")
    ap.add_argument("--cache", required=True, help="the model build: viva-mgen's datasets/ folder")
    ap.add_argument("--out", required=True, help="the run folder to write")
    ap.add_argument("--duration", type=float, default=9 * 3600.0, help="seconds of cell time (default: a cell cycle)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--bin", type=float, default=60.0, help="seconds of cell time per ledger bin")
    ap.add_argument("--step", type=float, default=1.0, help="the model's own step, in seconds")
    a = ap.parse_args(argv)
    meta = record_run(a.repo, a.cache, a.out, a.duration, seed=a.seed, bin_s=a.bin, step_s=a.step)
    print(f"recorded {meta['simulated_s']:.0f} s, {meta['n_rows']} rows, "
          f"{'every bin checked' if meta['closure']['verified'] else 'SOME BINS FAILED THE CHECK'}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
