"""The copies for the second reading's fresh places.     damage.py <copy> ...  (novalue3 ids3 units3 edited3)     damage.py edit
Made by ../damage.py's own functions, from the same unaltered copy. `edit` is run after the Explorer has read edited3 once."""
import sys
from pathlib import Path
names, sys.argv = sys.argv[1:], ["damage.py"]; HERE2 = Path(__file__).parent
src = (HERE2.parent / "damage.py").read_text().split("for n in names:")[0].replace("Path(__file__).parent", "HERE2.parent").replace("names, sys.argv = sys.argv[1:], [\"damage.py\"]", "pass")
exec(src); import re; F = yaml.safe_load((HERE2 / "places.yaml").read_text())
def novalue3():
    fs = files(clone("novalue3") / "runs/basal_s0")
    for k in ("N15", "N16", "N17", "N18"): note(k, F[k]["column"], F[k]["seconds"], "steps without a value", blank(fs, F[k]["column"], *F[k]["seconds"]))
def ids3():
    d = clone("ids3", runs=("basal_s0", "with_aa_s0")); p = d / "runs/basal_s0"; a = {F[k]["item"] for k in ("I15", "I16", "I17", "I18")}
    new = {i: i.replace(b, b + "-RENAMED", 1) for i in json.loads((p / "meta.json").read_text())["bulk_ids"] for b in [i.rsplit("[", 1)[0]] if b in a}
    assert {i.rsplit("[", 1)[0] for i in new} == a
    for f in files(p): rewrite(f, lambda t: setcol(t, "bulk__id", [None if r is None else [new.get(x, x) for x in r] for r in t.column("bulk__id").to_pylist()]))
    meta(p, lambda x: x.update(bulk_ids=[new.get(i, i) for i in x["bulk_ids"]])); note("I15 to I18", new)
def units3():
    d = clone("units3", index=()); m = W.parent / "model_units3"
    if m.exists(): sys.exit("model_units3 is there already")
    m.mkdir(); subprocess.run(["cp", "-Rcp", MODEL / "v2ecoli", m / "v2ecoli"], check=True)
    for k in ("U15", "U16", "U17", "U18"):
        c = F[k]["column"]; field, n = c.split("__")[-1], 0
        for f in (m / "v2ecoli/v2ecoli").rglob("*.py"):
            t = f.read_text(); u = re.sub(rf"(['\"]{re.escape(field)}['\"]\s*:\s*\{{\s*['\"]_type['\"]\s*:\s*['\"])([^'\"]+)", lambda z: z[1] + re.sub(r"quantity\[float,[^\]]*\]", "float", re.sub(r"float\[[^\]]*\]", "float", z[2])), t)
            if u != t: n += 1; f.write_text(u)
        note(k, "unit removed from the model's code", c, "files", n); assert n, c
    for p in (d / "runs").iterdir(): meta(p, lambda x: x.update(cache_dir=x["cache_dir"].replace("/study3r2/model/", "/study3r2/model_units3/")))
def edited3():
    d = clone("edited3", runs=("with_aa_s0",))
    for k in ("E15", "E16", "E17", "E18"): run(d, "basal_s0", f"basal_{k}")
    c = yaml.safe_load((CLEAN / "ws/.explorer/comparisons/amino-acids-one-replicate.yaml").read_text()); c["name"] = "edited-run"; c["groups"][0]["samples"] = [{"run": "basal_E15", "label": "basal_E15"}]
    (d / "ws/.explorer/comparisons/edited-run.yaml").write_text(yaml.safe_dump(c, sort_keys=False)); note("E15 to E18", "nothing yet: edited after the Explorer has read them")
def edit():
    log = []
    def one(k, c, fn):
        for f in files(W / f"edited3/runs/basal_{k}"):
            tm = pq.read_table(f, columns=["global_time"]).column(0).to_pylist(); t0 = float(F[k]["second"])
            if t0 in tm:
                def g(t): v = t.column(c).to_pylist(); i = tm.index(t0); v[i] = fn(list(v[i])); return setcol(t, c, v)
                rewrite(f, g); return
        raise SystemExit(f"{k}: {t0} not found")
    for k in ("E15", "E16", "E17"):
        ids_ = json.loads((W / f"edited3/runs/basal_{k}/meta.json").read_text())["bulk_ids"]; ix = next(i for i, x in enumerate(ids_) if x.rsplit("[", 1)[0] == F[k]["item"])
        def plus(v): log.append([k, ids_[ix], f"at {F[k]['second']} s", v[ix], v[ix] + 1]); v[ix] += 1; return v
        one(k, "bulk__count", plus)
    def flux(v): i = max(range(len(v)), key=lambda j: abs(v[j] or 0)); log.append(["E18", f"{F['E18']['column']}, place {i}, the largest", f"at {F['E18']['second']} s", v[i], v[i] * 1.01]); v[i] *= 1.01; return v
    one("E18", F["E18"]["column"], flux); (W / "edited3/edits.json").write_text(json.dumps(log, indent=1, default=str)); print(json.dumps(log, indent=1, default=str))
if names == ["edit"]: edit(); sys.exit()
for n in names:
    done.clear(); globals()[n](); (W / n / "damage.json").write_text(json.dumps(done, indent=1, default=str)); print(n, "made", json.dumps(done, default=str)[:900], flush=True)
