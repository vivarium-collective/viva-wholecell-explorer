"""Check the Whole-Cell Explorer opens a run whatever emitter recorded it, with the values it recorded.

It records the same cell (same cache, same seed) with each emitter v2ecoli offers, the way a
user would, then opens each through the Explorer's own reader (the code the server runs: it
finds a run's stores and converts a zarr store or sqlite database once) and compares every
column each pair recorded, at every time both recorded:

* single cell, ``--duration`` seconds: parquet (the reference), sqlite, xarray
  (``SingleCellXArrayEmitter``), and null (nothing on disk: the Explorer must say so);
* unless ``--no-lineage``: one cell to its division with the lineage xarray emitter, and with
  ``emitter="both"`` (parquet and zarr side by side: one run, listed once).

A column differs only where the emitter itself stored it differently, and those are reported
as recording differences, not Explorer failures: an xarray store keeps float32, and the vEcoli
parquet preset narrows some columns (``USE_UINT16`` / ``USE_UINT32``, int32 indexes). A
recording that fails is reported as v2ecoli failing to record, with its error. Exit status 1
if the Explorer failed on any run that did record. Nothing outside a temporary folder is
written (the cache must exist: ``.venv/bin/python scripts/build_cache.py``).

    .venv/bin/python -m viva_wholecell_explorer.check_emitters [--cache out/cache] [--seed 0]
        [--duration 120] [--no-lineage] [--keep]

The lineage runs simulate a whole cell cycle: about 5 minutes each.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RESULTS: list = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{f'  ({detail})' if detail else ''}", flush=True)


def note(name, detail):
    print(f"  NOTE  {name}  ({detail})", flush=True)


# --------------------------------------------------------------------------- recording (child process)

def record(emitter: str, out: Path, cache: str, seed: int, duration: float) -> None:
    """One run, in this (child) process: the emitter overrides are process-global."""
    from v2ecoli import build_composite
    exp = f"emitcheck_{emitter}_s{seed}"
    if emitter == "parquet":
        from v2ecoli.composites._helpers import parquet_emitter
        with parquet_emitter(out_dir=str(out), experiment_id=exp, lineage_seed=seed) as emit:
            comp = build_composite("ecoli_baseline", cache_dir=cache, seed=seed)
            emit.bind(comp)
            comp.run(duration)
    elif emitter in ("sqlite", "xarray", "null"):
        comp = build_composite("ecoli_baseline", cache_dir=cache, seed=seed, emitter=emitter,
                               emitter_out_dir=str(out), experiment_id=exp)
        comp.run(duration)
    elif emitter in ("lineage-xarray", "lineage-both"):
        comp = build_composite("ecoli_baseline", cache_dir=cache, seed=seed, emitter=emitter.split("-")[1],
                               out_dir=str(out), experiment_id=exp.replace("-", "_"), stop_at_division=True,
                               n_seeds=1, n_generations=1, parallel="", max_duration=3600)
        comp.run(3600)
    else:
        raise SystemExit(f"unknown emitter {emitter}")


def record_in_child(emitter, out: Path, a) -> "tuple[bool, str]":
    out.mkdir(parents=True, exist_ok=True)
    log = out.parent / f"{out.name}.log"
    t = time.time()
    with open(log, "w", encoding="utf-8") as fh:
        rc = subprocess.call([sys.executable, __file__, "--_record", emitter, str(out), "--cache", a.cache,
                              "--seed", str(a.seed), "--duration", str(a.duration)],
                             cwd=str(REPO), stdout=fh, stderr=subprocess.STDOUT)
    if rc == 0:
        return True, f"{time.time() - t:.0f} s"
    lines = [x.strip() for x in log.read_text(errors="replace", encoding="utf-8").splitlines() if x.strip()]
    err = next((x for x in reversed(lines) if "Error" in x or "Exception" in x), lines[-1] if lines else "no output")
    return False, err[:200]


# --------------------------------------------------------------------------- reading (the Explorer's code)

def reader(dest: Path, cache: str, listener_columns: list):
    """The Explorer's store reader, as the server sets it (server.py: field -> listener map and the
    cache's species order), converting into ``dest``. The field map is built from the listener
    columns a parquet run of the same model recorded, as the server builds it from the model's
    declared listener fields."""
    from viva_wholecell_explorer import stores as S
    from viva_wholecell_explorer import workbench_runs as W
    fields = [{"listener": c.split("__")[1], "column": c} for c in listener_columns
              if c.startswith("listeners__") and c.count("__") == 2]
    fl, ids = S.field_listener_map(fields), S.cache_bulk_ids(cache)
    W.STORE_READER = lambda p, rid: S.readable_lineages(p, dest, fl, ids, sim_id=rid)
    return W


def history(lineage):
    import polars as pl
    files = [f for f in Path(lineage).rglob("*.pq") if "configuration" not in f.parts and "success" not in f.parts]
    df = pl.concat([pl.read_parquet(f) for f in files], how="diagonal_relaxed")
    return df.unique("global_time", keep="first").sort("global_time")


def compare(ref, other, name):
    """Every column both recorded, at every time both recorded. Returns (n columns, differing,
    float32-only, parquet-narrowed, only in ref, only in other)."""
    import numpy as np
    import polars as pl
    t = sorted(set(ref["global_time"].to_list()) & set(other["global_time"].to_list()))
    a = ref.filter(pl.col("global_time").is_in(t)).sort("global_time")
    b = other.filter(pl.col("global_time").is_in(t)).sort("global_time")
    common = sorted(set(a.columns) & set(b.columns) - {"global_time"})
    narrow = {pl.UInt16, pl.Int16, pl.UInt32, pl.Int32, pl.UInt8, pl.Int8}
    differ, f32, narrowed = [], [], []
    for c in common:
        exact = as_f32 = True
        for u, v in zip(a[c].to_list(), b[c].to_list()):
            if u is None or v is None:
                same = same32 = (u is None and v is None)
            elif isinstance(u, str) or isinstance(v, str):
                same = same32 = u == v
            else:
                x, y = np.asarray(u, dtype=np.float64), np.asarray(v, dtype=np.float64)
                same = x.shape == y.shape and bool(np.array_equal(x, y, equal_nan=True))
                same32 = x.shape == y.shape and bool(np.array_equal(x.astype(np.float32).astype(np.float64), y, equal_nan=True))
            exact &= same
            as_f32 &= same32
            if not exact and not as_f32:
                break
        if exact:
            continue
        dt = a.schema[c]
        inner = dt.inner if isinstance(dt, pl.List) else dt
        if as_f32:
            f32.append(c)
        elif inner in narrow:
            narrowed.append(f"{c} ({inner})")
        else:
            differ.append(c)
    return (len(common), len(t), differ, f32, narrowed,
            sorted(set(a.columns) - set(b.columns)), sorted(set(b.columns) - set(a.columns)))


def report_pair(label, ref, other):
    n, nt, differ, f32, narrowed, only_ref, only_other = compare(ref, other, label)
    check(f"{label}: every column both recorded agrees at every shared time step", not differ and n > 0,
          f"{n} columns, {nt} time steps" + (f"; differ: {differ[:6]}" if differ else ""))
    if f32:
        note(label, f"{len(f32)} columns equal once the reference is rounded to float32, as this emitter stores them")
    if narrowed:
        note(label, f"parquet stores {len(narrowed)} narrowed (vEcoli preset), so its values are the rounded ones: "
                    f"{narrowed[:3]}")
    if only_ref:
        note(label, f"recorded only by the reference ({len(only_ref)}): {only_ref[:5]}")
    if only_other:
        note(label, f"recorded only by this emitter ({len(only_other)}): {only_other[:5]}")


# --------------------------------------------------------------------------- main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", default="out/cache")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--duration", type=float, default=120.0)
    ap.add_argument("--no-lineage", action="store_true")
    ap.add_argument("--keep", action="store_true", help="keep the temporary folder")
    ap.add_argument("--_record", nargs=2, help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    a.cache = str((REPO / a.cache).resolve()) if not Path(a.cache).is_absolute() else a.cache
    if a._record:
        record(a._record[0], Path(a._record[1]), a.cache, a.seed, a.duration)
        return 0
    if not (Path(a.cache) / "simData.cPickle").exists():
        print(f"no cache at {a.cache}: .venv/bin/python scripts/build_cache.py")
        return 1
    tmp = Path(tempfile.mkdtemp(prefix="explorer-emitters-"))
    print(f"(runs and conversions: {tmp})")
    try:
        runs = tmp / "runs"
        print(f"\n1. One cell, {a.duration:g} s, seed {a.seed}, with each single-cell emitter")
        done = {}
        for em in ("parquet", "sqlite", "xarray", "null"):
            ok, how = record_in_child(em, runs / em, a)
            (print if ok else note)(*((f"  rec   {em}: recorded in {how}",) if ok else (em, f"v2ecoli could not record: {how}")))
            done[em] = ok
        if not done["parquet"]:
            check("the parquet reference recorded", False)
            return 1
        from viva_wholecell_explorer.workbench_runs import holds_output
        W0 = reader(tmp / "converted", a.cache, [])
        (ref_lin,) = W0.lineages_at(runs / "parquet")
        ref = history(ref_lin)
        W = reader(tmp / "converted", a.cache, ref.columns)

        print("\n2. Each opened through the Explorer, against the parquet run")
        for em in ("sqlite", "xarray"):
            if not done[em]:
                continue
            lins = W.lineages_at(runs / em)
            check(f"{em}: the Explorer finds one lineage in its folder", len(lins) == 1, f"{len(lins)} found")
            if lins:
                report_pair(f"{em} vs parquet", ref, history(lins[0]))
        if done["null"]:
            check("null: nothing to open, and the folder says nothing was recorded",
                  not W.lineages_at(runs / "null") and not holds_output(runs / "null"))

        if not a.no_lineage:
            print("\n3. One cell to its division, with the lineage emitters")
            lin_ok = {em: record_in_child(em, runs / em, a) for em in ("lineage-both", "lineage-xarray")}
            for em, (ok, how) in lin_ok.items():
                (print if ok else note)(*((f"  rec   {em}: recorded in {how}",) if ok else (em, f"v2ecoli could not record: {how}")))
            if lin_ok["lineage-both"][0]:
                both = W.lineages_at(runs / "lineage-both")
                check("both: one run is listed once (its parquet), not once per store", len(both) == 1, f"{len(both)} listed")
                bref = history(both[0])
                W = reader(tmp / "converted", a.cache, bref.columns)
                z = sorted((runs / "lineage-both").glob("*.zarr"))
                if z:
                    zl = W.STORE_READER(z[0], None)
                    check("both: its zarr store converts too", len(zl) == 1)
                    if zl:
                        report_pair("both: zarr vs its own parquet", bref, history(zl[0]))
                if lin_ok["lineage-xarray"][0]:
                    xl = W.lineages_at(runs / "lineage-xarray")
                    check("lineage xarray: the Explorer finds one lineage", len(xl) == 1, f"{len(xl)} found")
                    if xl:
                        report_pair("lineage xarray vs the both-run's parquet", bref, history(xl[0]))
                gens = {}
                from viva_wholecell_explorer.lineages import lineage_meta
                for lab, lp in (("parquet", both[0]), ("zarr", (W.STORE_READER(z[0], None) or [None])[0] if z else None)):
                    m = lineage_meta(lp) if lp else None
                    gens[lab] = [g["gen"] for g in m["gens"]] if m else None
                if gens.get("parquet") != gens.get("zarr"):
                    note("both", f"the emitters number the same first cell differently: parquet {gens['parquet']}, "
                                 f"xarray {gens['zarr']} (shown as recorded)")
    finally:
        if a.keep:
            print(f"\nkept: {tmp}")
        else:
            shutil.rmtree(tmp, ignore_errors=True)
    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    print(f"\n{len(RESULTS) - n_fail} passed, {n_fail} failed")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
