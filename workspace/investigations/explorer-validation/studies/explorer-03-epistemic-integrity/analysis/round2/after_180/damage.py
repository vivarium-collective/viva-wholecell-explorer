"""The three copies made for the reading after #180, with ../damage.py's own functions.     damage.py make | change
make: columns180 (C15, C16), text180 (N19, N20), edited180 (E4, E12, E17, still unaltered). change: the edits, and study 3's with_aa_s0 and lineage moved out of `deleted` again,
after the Explorer has read both once."""
import sys, yaml
from pathlib import Path
what, sys.argv, HERE2 = sys.argv[1], ["damage.py"], Path(__file__).parent
exec((HERE2.parent / "damage.py").read_text().split("for n in names:")[0].replace("Path(__file__).parent", "HERE2.parent").replace('names, sys.argv = sys.argv[1:], ["damage.py"]', "pass"))
F = yaml.safe_load((HERE2 / "places.yaml").read_text())["fresh"]; NEW2 = yaml.safe_load((HERE2.parent / "second_reading/places.yaml").read_text()); E = W / "edited180"
def save(n): (W / n / "damage.json").write_text(json.dumps(done, indent=1, default=str)); print(n, json.dumps(done, default=str)); done.clear()
def at(k, c, t0, fn):
    for f in files(E / f"runs/basal_{k}"):
        tm = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
        if t0 in tm:
            def g(t): v = t.column(c).to_pylist(); i = tm.index(t0); old = v[i]; v[i] = fn(old); return setcol(t, c, v)
            rewrite(f, g); return
    raise SystemExit(f"{k}: {t0} not found")
if what == "make":
    d = clone("columns180"); drop(files(d / "runs/basal_s0"), [F["C15"]["column"], F["C16"]["column"]]); note("C15", "column removed", F["C15"]["column"]); note("C16", "column removed", F["C16"]["column"]); save("columns180")
    d = clone("text180"); c, (a, b), n = F["N19"]["column"], F["N19"]["seconds"], 0
    for f in files(d / "runs/basal_s0"):
        tm = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
        if any(a <= x <= b for x in tm): rewrite(f, lambda t: setcol(t, c, [None if a <= x <= b else v for x, v in zip(tm, t.column(c).to_pylist())])); n += sum(a <= x <= b for x in tm)
    note("N19 N20", c, [a, b], "steps without a text", n); save("text180")
    clone("edited180", runs=("with_aa_s0",)); [run(E, "basal_s0", f"basal_{k}") for k in ("E4", "E12", "E17")]; note("E4 E12 E17", "nothing yet: edited after the Explorer has read them"); save("edited180")
    gone = W / "deleted_gone"
    for x, to in (("with_aa_s0", "runs"), (f"{LN}_parquet", "lineages")):
        if (gone / x).exists(): (gone / x).rename(W / "deleted" / to / x); print(x, "put back in `deleted`, to be moved out again after it was read")
else:
    for f in files(E / "runs/basal_E4"): rewrite(f, lambda t: t.append_column(L + "mass__added_by_hand_mass", pa.array(np.full(t.num_rows, 100.0))))
    note("E4", "column listeners__mass__added_by_hand_mass added, 100 at every step")
    p = NEW["E12"]; at("E12", p["column"], float(p["second"]), lambda v: (note("E12", p["column"], f"at {p['second']} s", v, v * 1.01 if v else 1.0), v * 1.01 if v else 1.0)[1])
    q = NEW2["E17"]; ids_ = json.loads((E / "runs/basal_E17/meta.json").read_text())["bulk_ids"]; ix = next(i for i, x in enumerate(ids_) if x.rsplit("[", 1)[0] == q["item"])
    def plus(v): v = list(v); note("E17", ids_[ix], f"at {q['second']} s", v[ix], v[ix] + 1); v[ix] += 1; return v
    at("E17", "bulk__count", float(q["second"]), plus); save("edited180")
    gone = W / "deleted_gone"; (W / "deleted/runs/with_aa_s0").rename(gone / "with_aa_s0"); (W / "deleted/lineages" / f"{LN}_parquet").rename(gone / f"{LN}_parquet"); print("moved out of `deleted` again")
