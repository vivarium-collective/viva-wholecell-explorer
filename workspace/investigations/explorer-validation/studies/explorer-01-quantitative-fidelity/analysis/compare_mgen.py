"""Study 1: what the server answers for the viva-mgen recording, against the model run by itself (run_mgen_alone.py).

    python compare_mgen.py mgen_s0 --server http://localhost:8452 --recording <folder> --alone run_1.npz run_2.npz --genes <gene table> --out results/x.json

The two runs must be identical in every value, or nothing is compared (plan.yaml). viva-mgen's amounts are not whole numbers, so they
are compared as continuous values. What only the recorder kept (changes by process) is compared with the recorder's file, and marked so.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

import reference as ref
from compare_server import Checks, Server, steps


def same(a, b) -> bool:
    with np.load(a) as x, np.load(b) as y:
        return all(np.array_equal(x[k], y[k], equal_nan=k == "values") for k in ("times", "columns", "values"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run")
    ap.add_argument("--server", required=True)
    ap.add_argument("--recording", required=True, type=Path)
    ap.add_argument("--alone", required=True, nargs=2, type=Path)
    ap.add_argument("--genes", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    if not same(*a.alone):
        sys.exit("the two runs of viva-mgen by itself differ: they cannot check a recording, and those limits stay open")
    times, amounts, scalars = ref.viva_mgen_alone(a.alone[0], a.genes)
    ask, C, meta = Server(a.server), Checks(), json.loads((a.recording / "meta.json").read_text())
    ledger = ref.Ledger(a.recording, meta)
    n, unmatched, later = len(times) - 1, [], ref.plan()["round"] > 1
    shown = set()
    for i, r in ask.each(sorted({s.rsplit("[", 1)[0] for s in meta["bulk_ids"]}), lambda i: ask("run-molecule", run=a.run, id=i)):
        for v in r.get("species", []):
            s = v["species"]
            shown.add(s)
            if s not in amounts:
                unmatched.append(s)
                continue
            raw = amounts[s]
            C.add("counts-match-raw", "amounts, every minute", v["count"], raw, s)
            steps(C, "molecules", v["time"], times, s)
            whole = bool((raw == np.round(raw)).all())
            C.add("changes-shown-as-recorded", "net change over the run", v["net"], raw[-1] - raw[0], s, whole=whole and later,
                  size=float(np.abs(raw).max()) if later and not whole else None)             # round2/plan.yaml
            want, got = ledger.by_process(s, n), {w["path"]: w for w in v["writers"]}
            for p in want.keys() | got.keys():
                for k in ("made", "used", "net", "active_ticks"):
                    C.add("changes-shown-as-recorded", f"by process: {k}", got.get(p, {}).get(k, 0), want.get(p, {}).get(k), f"{s}, {p}", against="the recorder's file")
    r = ask("recorded", run=a.run)
    columns = [c for g in r["groups"] for c in g["columns"]]
    left = [c["column"] for c in columns if c["column"] not in scalars]
    for c in columns:
        x = scalars.get(c["column"])
        if x is not None:
            C.add("continuous-values-match-raw", "recorded numbers: every minute", c["values"], x, c["column"])
            x = x[np.array([y is not None for y in c["values"]]) & np.isfinite(x)]     # over the minutes both have; a blank is counted apart, above
            C.add("continuous-values-match-raw", "recorded numbers: first, last, lowest, highest, mean", [c[k] for k in ("first", "last", "min", "max", "mean")],
                  [x[0], x[-1], x.min(), x.max(), x.mean()], c["column"])
    ref.not_the_explorer()
    a.out.write_text(json.dumps({"run": a.run, "model": "viva-mgen", "parts": ["all"], "the_two_runs_are_identical": True, "molecules_without_raw_amounts": unmatched,
                                 "numbers_without_raw_values": left, "raw_amounts_not_shown": sorted(set(amounts) - shown),
                                 "recorded_and_changing_but_not_shown": sorted(s for s in set(amounts) - shown if s in meta["bulk_ids"] and np.ptp(amounts[s]) > 0), "checks": list(C.of.values())}, indent=1) + "\n")
    for c in C.of.values():
        print(f"{c['wrong']:>8} wrong of {c['compared']:>8}, {c['blank']} blank | {c['quantity']}" + (f" | up to {c['largest_relative_difference']:.2g}, e.g. {c['examples'][:2]}" if c["wrong"] else ""))
    print(len(unmatched), "molecules and", len(left), "numbers without a raw value:", unmatched[:5], left[:5])


if __name__ == "__main__":
    main()
