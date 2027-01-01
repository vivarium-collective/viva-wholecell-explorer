"""The edits of the 'edited run' defects, made after the Explorer has read the runs; and the deletions, by moving the folders out."""
import json, sys, numpy as np, pyarrow as pa, pyarrow.parquet as pq
from pathlib import Path
sys.argv = ["damage.py"]; exec(open(Path(__file__).with_name("damage.py")).read().split("for n in sys.argv[1:]:")[0])
E, log = W / "edited", []
def one(fs, c, t0, fn):
    for f in fs:
        tm = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
        if t0 in tm:
            def g(t):
                v = t.column(c).to_pylist(); i = tm.index(t0); old = v[i]; v[i] = fn(old); return setcol(t, c, v)
            rewrite(f, g); return
    raise SystemExit(f"{t0} not found")
fs = files(E / "runs/basal_E1"); names = pq.read_schema(fs[0]).names; cnt = next(c for c in names if c in ("bulk__count", "bulk", "bulk_count"))
ix = json.loads((E / "runs/basal_E1/meta.json").read_text())["bulk_ids"].index("EG10823-MONOMER[c]")
def plus(v): v = list(v); log.append(["E1", cnt, "EG10823-MONOMER[c] at 1200 s", v[ix], v[ix] + 1]); v[ix] += 1; return v
one(fs, cnt, 1200.0, plus)
def up(k):
    def f(v): log.append([k, L + "mass__dry_mass", "at 1200 s", v, v * 1.01]); return v * 1.01
    return f
one(files(E / "runs/basal_E2"), L + "mass__dry_mass", 1200.0, up("E2"))
last = None
for f in files(E / "runs/basal_E3"):
    c = L + "growth_limits__ppgpp_conc"; v = pq.read_table(f, columns=[c]).column(0).to_pylist(); hit = any(x is None or x != x for x in v)
    for i, x in enumerate(v):
        if x is None or x != x: v[i] = last
        else: last = x
    if hit: rewrite(f, lambda t: setcol(t, c, v))
log.append(["E3", "gap filled with the value before it"])
for f in files(E / "runs/basal_E4"): rewrite(f, lambda t: t.append_column(L + "mass__added_by_hand_mass", pa.array(np.full(t.num_rows, 100.0))))
log.append(["E4", "column listeners__mass__added_by_hand_mass added, 100 at every step"])
g2 = files(E / "lineages", 2); t2 = pq.read_table(g2[len(g2) // 2], columns=["global_time"]).column(0)[0].as_py(); one(g2, L + "mass__dry_mass", t2, up("E5")); log[-1][2] = f"generation 2 at {t2} s"
def led(z): z["delta"] = z["delta"].copy(); a = int(z["offsets"][ix]); log.append(["E6", "ledger.npz, first change of EG10823-MONOMER[c]", int(z["delta"][a]), int(z["delta"][a]) + 5]); z["delta"][a] += 5
ledger(E / "runs/basal_E6", led)
p = W / "mgen_edited/mgen_runs/mgen_s0/measurements.npz"
with np.load(p) as z: v = {k: z[k].copy() for k in z.files}
c = [str(x) for x in v["columns"]].index(L + "physiology__mass") if L + "physiology__mass" in [str(x) for x in v["columns"]] else 1
log.append(["E7", str(v["columns"][c]), "row 200", float(v["values"][200, c]), float(v["values"][200, c] * 1.1)]); v["values"][200, c] *= 1.1; p.unlink(); np.savez_compressed(p, **v)
gone = W / "deleted_gone"; gone.mkdir(); (W / "deleted/runs/with_aa_s0").rename(gone / "with_aa_s0"); (W / "deleted/lineages" / f"{LN}_parquet").rename(gone / f"{LN}_parquet")
log.append(["D1-D6", "with_aa_s0 and the lineage moved out of the copy"])
(E / "edits.json").write_text(json.dumps(log, indent=1, default=str)); print(json.dumps(log, indent=1, default=str))
