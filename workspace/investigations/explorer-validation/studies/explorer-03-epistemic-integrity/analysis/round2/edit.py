"""Round 2's edits and deletions, made after the Explorer has read the runs once.   edit.py old|new
old: round 1's own (../edit.py), in the new folder. new: E11 to E14 and D11 to D14 of places.yaml."""
import sys
from pathlib import Path
HERE, what = Path(__file__).parent, sys.argv[1]
if what == "old":
    src = (HERE.parent / "edit.py").read_text(); a = 'exec(open(Path(__file__).with_name("damage.py")).read()'; assert a in src
    __file__ = str(HERE.parent / "edit.py")
    exec(src.replace(a, a + '.replace(".v2ecoli/study3/copies", ".v2ecoli/study3r2/copies")')); sys.exit()
sys.argv = ["damage.py"]; exec((HERE / "damage.py").read_text().split("for n in names:")[0].replace("Path(__file__).parent", "HERE"))
E, log = W / "edited2", []
def one(fs, c, t0, fn):
    for f in fs:
        tm = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
        if t0 in tm:
            def g(t): v = t.column(c).to_pylist(); i = tm.index(t0); v[i] = fn(v[i]); return setcol(t, c, v)
            rewrite(f, g); return
    raise SystemExit(f"{t0} not found")
def note_(k, c, old, new): log.append([k, c, f"at {NEW[k]['second']} s", old, new]); return new
for k in ("E11", "E12"): one(files(E / f"runs/basal_{k}"), NEW[k]["column"], float(NEW[k]["second"]), lambda v, k=k: note_(k, NEW[k]["column"], v, v * 1.01 if v else 1.0))
def flux(v): v = list(v); i = max(range(len(v)), key=lambda j: abs(v[j] or 0)); v[i] = note_("E13", f"{NEW['E13']['column']}, place {i}, the largest", v[i], v[i] * 1.01); return v
one(files(E / "runs/basal_E13"), NEW["E13"]["column"], float(NEW["E13"]["second"]), flux)
p = E / "runs/basal_E14"; ids_ = json.loads((p / "meta.json").read_text())["bulk_ids"]; ix = next(i for i, x in enumerate(ids_) if x.rsplit("[", 1)[0] == NEW["E14"]["item"])
def plus(v): v = list(v); v[ix] = note_("E14", ids_[ix], v[ix], v[ix] + 1); return v
one(files(p), "bulk__count", float(NEW["E14"]["second"]), plus)
gone = W / "deleted2_gone"; gone.mkdir(); (W / "deleted2/runs/with_aa_s0").rename(gone / "with_aa_s0"); log.append(["D11 to D14", "with_aa_s0 moved out of the copy"])
(E / "edits.json").write_text(json.dumps(log, indent=1, default=str)); print(json.dumps(log, indent=1, default=str))
