"""The four copies made for the reading after #181, with ../damage.py's own functions.     damage.py make | change
make: ids181 (I19, I20), edited181 (E17, still unaltered), mgen_rates (N21, N22), mgen_nofile (C17). change: E17's edit, after the Explorer has read the run once."""
import sys, yaml
from pathlib import Path
what, sys.argv, HERE2 = sys.argv[1], ["damage.py"], Path(__file__).parent
exec((HERE2.parent / "damage.py").read_text().split("for n in names:")[0].replace("Path(__file__).parent", "HERE2.parent").replace('names, sys.argv = sys.argv[1:], ["damage.py"]', "pass"))
F = yaml.safe_load((HERE2 / "places.yaml").read_text())["fresh"]; q = yaml.safe_load((HERE2.parent / "second_reading/places.yaml").read_text())["E17"]; E = W / "edited181"
def save(n): (W / n / "damage.json").write_text(json.dumps(done, indent=1, default=str)); print(n, json.dumps(done, default=str)); done.clear()
if what == "make":
    d = clone("ids181"); p = d / "runs/basal_s0"; a = {F[k]["item"] for k in ("I19", "I20")}
    new = {i: i.replace(b, b + "-RENAMED", 1) for i in json.loads((p / "meta.json").read_text())["bulk_ids"] for b in [i.rsplit("[", 1)[0]] if b in a}; assert {i.rsplit("[", 1)[0] for i in new} == a
    for f in files(p): rewrite(f, lambda t: setcol(t, "bulk__id", [None if r is None else [new.get(x, x) for x in r] for r in t.column("bulk__id").to_pylist()]))
    meta(p, lambda x: x.update(bulk_ids=[new.get(i, i) for i in x["bulk_ids"]])); note("I19 I20", new); save("ids181")
    clone("edited181", runs=("with_aa_s0",)); run(E, "basal_s0", "basal_E17"); note("E17", "nothing yet: edited after the Explorer has read it"); save("edited181")
    d = clone("mgen_rates", runs=(), mgen=True, index=("mgen",)); p = d / "mgen_runs/mgen_s0/reaction_fluxes.npz"
    with np.load(p) as z: v = {k: z[k].copy() for k in z.files}
    i, (s, e) = [str(x) for x in v["rxn_ids"]].index(F["N21"]["item"]), F["N21"]["steps"]; v["flux_t"][i, s:e + 1] = np.nan; p.unlink(); np.savez_compressed(p, **v)
    note("N21 N22", F["N21"]["item"], "no flux at places", [s, e], int(np.isnan(v["flux_t"]).sum())); save("mgen_rates")
    d = clone("mgen_nofile", runs=(), mgen=True, index=("mgen",)); (d / "mgen_runs/mgen_s0" / F["C17"]["column"]).unlink(); note("C17", "file removed", F["C17"]["column"]); save("mgen_nofile")
else:
    for f in files(E / "runs/basal_E17"):
        tm = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
        if float(q["second"]) in tm:
            r = tm.index(float(q["second"])); ids_ = json.loads((E / "runs/basal_E17/meta.json").read_text())["bulk_ids"]; ix = next(i for i, x in enumerate(ids_) if x.rsplit("[", 1)[0] == q["item"])
            def plus(t): v = t.column("bulk__count").to_pylist(); v[r] = list(v[r]); note("E17", ids_[ix], f"at {q['second']} s", v[r][ix], v[r][ix] + 1); v[r][ix] += 1; return setcol(t, "bulk__count", v)
            rewrite(f, plus); break
    save("edited181")
