"""Run viva-mgen by itself and keep what its own emitter saves: the raw output that a recording by the Explorer is checked against.

    <viva-mgen>/.venv/bin/python run_mgen_alone.py <out.npz> [--duration 32400] [--build-only]

Run from the viva-mgen checkout. Nothing of the Explorer is imported. The cell is the model's own (build_mgen, seed 0, one-second
steps), with the emitter the model comes with. Two settings of that emitter are changed, and nothing else: it also saves the cell's
other amounts (ATP, GTP, complexes ...), and it keeps one row a minute, or 32,400 rows would not fit in memory.
"""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

EVERY = 60


def build(seed: int):
    from process_bigraph import Composite
    from viva_mgen.composites import build_mgen
    from viva_mgen.core import build_core
    core = build_core()
    doc = build_mgen(core, interval=1.0, seed=seed)
    emitter, default = doc["emitter"], sorted(doc["emitter"]["config"]["emit"])
    for group, stores in doc["cell"].items():
        for name, value in stores.items():
            if isinstance(value, dict) or isinstance(value, (int, float)):
                emitter["config"]["emit"].setdefault(name, "map[float]" if isinstance(value, dict) else "float")
                emitter["inputs"].setdefault(name, ["cell", group, name])
    emitter["config"]["emit"]["global_time"], emitter["inputs"]["global_time"] = "float", ["global_time"]
    emitter["config"]["subsample"] = EVERY
    paths = {name: path for name, path in emitter["inputs"].items() if name != "global_time"}
    return Composite({"state": doc}, core=core), paths, default


def flatten(row: dict, paths: dict) -> dict:
    out = {}
    for name, path in paths.items():
        value = row.get(name)
        for key, x in (value.items() if isinstance(value, dict) else [(None, value)]):
            if isinstance(x, (int, float)):
                out["/".join(path[1:] + ([key] if key is not None else []))] = float(x)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--duration", type=float, default=32400.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--build-only", action="store_true", help="build the cell and list what would be saved; no time passes")
    a = ap.parse_args()
    from process_bigraph import gather_emitter_results
    import viva_mgen
    sim, paths, default = build(a.seed)
    if a.build_only:
        rows = gather_emitter_results(sim)[("emitter",)]
        print(len(paths), "stores,", len(default), "of them saved by default;", len(rows), "row(s) before any time passes")
        print({n: len(flatten(r, paths)) for n, r in enumerate(rows)})
        return
    if a.out.exists():
        sys.exit(f"{a.out} exists already")
    t = time.time()
    sim.run(a.duration)
    rows = [r for r in gather_emitter_results(sim)[("emitter",)]]
    times = np.array([r["global_time"] for r in rows], float)
    if not np.array_equal(times, np.arange(0, a.duration + 1, EVERY)):
        sys.exit(f"the emitter's rows are not one a minute from 0 to {a.duration}: {times[:3]} ... {times[-3:]} ({len(times)})")
    flat = [flatten(r, paths) for r in rows]
    columns = sorted(set().union(*flat))
    if any(m.startswith("viva_wholecell_explorer") for m in sys.modules):
        sys.exit("a part of the Explorer was imported: this run is not independent")
    repo = Path(viva_mgen.__file__).resolve().parents[1]
    git = lambda *x: subprocess.run(["git", "-C", str(repo), *x], capture_output=True, text=True, check=True).stdout.strip()
    about = {"model": "viva-mgen", "commit": git("rev-parse", "HEAD"), "changed_files": git("status", "--porcelain", "--", "viva_mgen", "datasets"),
             "seed": a.seed, "step_s": 1.0, "row_every_s": EVERY, "duration_s": a.duration, "saved_by_default": default,
             "wall_seconds": round(time.time() - t, 1)}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    # a value a row lacks is NaN: the store had no such entry then
    np.savez_compressed(a.out, times=times, columns=np.array(columns), about=json.dumps(about),
                        values=np.array([[r.get(c, np.nan) for c in columns] for r in flat]))
    print(json.dumps({k: v for k, v in about.items() if k != "saved_by_default"}), len(columns), "columns")


if __name__ == "__main__":
    main()
