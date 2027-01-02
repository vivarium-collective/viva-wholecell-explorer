"""Round 2's damaged copies: round 1's faults made again by round 1's own code (../damage.py), in a new folder, and the new places of places.yaml.
    python damage.py <copy> ...      writes damage.json in each copy. The copies are clones; the unaltered one is never written to."""
import sys, yaml
from pathlib import Path
names, sys.argv = sys.argv[1:], ["damage.py"]; HERE = Path(__file__).parent
old = (HERE.parent / "damage.py").read_text().split("for n in sys.argv[1:]:")[0].replace(".v2ecoli/study3/copies", ".v2ecoli/study3r2/copies")
exec(old); NEW = yaml.safe_load((HERE / "places.yaml").read_text()); MODEL = W.parent / "model"; BUILD = "8debfc15a717cd55"
_clone = clone
def clone(name, **k):                                   # a saved comparison of a lineage reads the copy's own, not the unaltered one
    d = _clone(name, **k)
    subprocess.run(["cp", "-Rcp", CLEAN / "ws/.explorer", d / "ws"], check=True)
    for f in (d / "ws/.explorer/comparisons").glob("*.yaml"): f.write_text(f.read_text().replace("/copies/clean/", f"/copies/{name}/"))
    return d
def columns2():
    d = clone("columns2"); drop(files(d / "runs/basal_s0"), [NEW[k]["column"] for k in ("C11", "C12", "C13", "C14")])
    for k in ("C11", "C12", "C13", "C14"): note(k, "column removed", NEW[k]["column"])
def novalue2():
    d = clone("novalue2", lineage=True)
    for k in ("N11", "N12", "N13", "N14"):
        p = NEW[k]; fs = files(d / "lineages", p["generation"]) if "generation" in p else files(d / "runs/basal_s0"); note(k, p["column"], p["seconds"], "steps without a value", blank(fs, p["column"], *p["seconds"]))
def short(fs, keep):
    for f in fs:
        time = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
        if time[0] > keep: f.unlink()
        elif time[-1] > keep: rewrite(f, lambda t: t.slice(0, sum(x <= keep for x in time)))
def cut(_cut=cut):
    _cut(); run(W / "cut", "with_aa_s0", "with_aa_s0")      # S5 compares with it
def cut2():
    d = clone("cut2", runs=("basal_s0", "with_aa_s0"), lineage=True); p = NEW["S11"]; short(files(d / "runs/with_aa_s0"), p["last_second"]); note("S11 S12 S14", "parquet of with_aa_s0 ends at", p["last_second"])
    p = NEW["S13"]; short(files(d / "lineages", p["generation"]), p["last_second"]); note("S13", "generation ends at", p["generation"], p["last_second"])
def ids2():
    d = clone("ids2", runs=("basal_s0", "with_aa_s0")); p = d / "runs/basal_s0"; a = {k: NEW[k]["item"] for k in ("I11", "I12", "I13", "I14")}; to = NEW["I11"]["given_to"]; ids_ = json.loads((p / "meta.json").read_text())["bulk_ids"]; new = {}
    for i in ids_:
        b = i.rsplit("[", 1)[0]
        if b == a["I11"] and i.endswith("[c]"): new[i] = f"{to}[c]"
        if b in (a["I12"], a["I13"], a["I14"]): new[i] = i.replace(b, b + "-RENAMED", 1)
    for f in files(p): rewrite(f, lambda t: setcol(t, "bulk__id", [None if r is None else [new.get(x, x) for x in r] for r in t.column("bulk__id").to_pylist()]))
    meta(p, lambda x: x.update(bulk_ids=[new.get(i, i) for i in x["bulk_ids"]])); note("I11 to I14", new)
def match(_match=match):
    _match()
def match2():
    """Two candidates for four kinds: a pair and an item without one, drawn with this round's seed; the unpaired one is made like the paired one."""
    pr = json.load(open(W.parent / "pairs_raw.json")); rnd = random.Random(20270105); key = "49d6bece2359dd11"; used = json.loads((W / "match/damage.json").read_text())[0]
    ix = json.load(open(glob.glob(str(CLEAN / "index/mgen/views/name_index*"))[0])); rg = json.load(open(glob.glob(str(CLEAN / "index/mgen/views/regulation*"))[0])); taken = {k: {x[1] for x in v} for k, v in pr.items()}
    pick = {k: rnd.choice([x for x in sorted(pr[k]) if x[0] != used[1][k][0]]) for k in ("reactions", "complexes", "proteins", "tus")}; no = set(used[2].values())
    other = {"reactions": rnd.choice([r for r, x in ix["reactions"].items() if r not in taken["reactions"] | no and x["type"] == "metabolic"]), "complexes": rnd.choice([c for c in rg["complexes"] if c not in taken["complexes"] | no]),
             "proteins": rnd.choice([i for i in rg["monomers"] if i not in taken["proteins"] | no and i in ix["entries"]]), "tus": rnd.choice([t["id"] for t in rg["tus"] if t["id"][:-3] not in taken["tus"] and t["id"] not in no and t["is_mRNA"]])}
    d = clone("match2")
    def names_(v): v["entries"][other["proteins"]]["gene"]["symbol"] = v["entries"][pick["proteins"][1]]["gene"]["symbol"]; v["reactions"][other["reactions"]]["stoich"] = dict(v["reactions"][pick["reactions"][1]]["stoich"])
    def regs(v): t = {x["id"][:-3]: x for x in v["tus"]}; t[other["tus"][:-3]]["cistrons"] = list(t[pick["tus"][1]]["cistrons"]); v["complexes"][other["complexes"]] = [dict(x) for x in v["complexes"][pick["complexes"][1]]]
    view(d, "name_index", key, names_); view(d, "regulation", key, regs); note("M11 to M14", pick, other)
def unsourced2():
    d = clone("unsourced2")
    def reg(v):
        s = v["sources"]
        for k in ("P11", "P12"):
            p = next(p for p in s["parameters"] if p["name"] == NEW[k]["item"]); note(k, "source removed", {x: p.get(x) for x in ("source", "note", "kind")}); p.update(note="", source=None, kind="no source given")
        note("P13", "translation efficiency: source removed", s["monomers"][NEW["P13"]["item"]].pop("te")); note("P14", "half-life: source removed", s["monomers"][NEW["P14"]["item"]].pop("half_life"))
    view(d, "regulation", BUILD, reg)
def units():
    """Units taken out of a copy of the models' code. The runs are told their model is that copy."""
    import re
    d = clone("units", mgen=True, index=()); m = W.parent / "model_units"
    if m.exists(): sys.exit("model_units is there already")
    subprocess.run(["cp", "-Rcp", MODEL, m], check=True)
    for c in [L + "replication_data__critical_initiation_mass", L + "ribosome_data__effective_elongation_rate"] + [NEW[k]["column"] for k in ("U11", "U12", "U13", "U14")]:
        field, n = c.split("__")[-1], 0
        for f in (m / "v2ecoli/v2ecoli").rglob("*.py"):
            t = f.read_text(); u = re.sub(rf"(['\"]{re.escape(field)}['\"]\s*:\s*\{{\s*['\"]_type['\"]\s*:\s*['\"])([^'\"]+)", lambda z: z[1] + re.sub(r"quantity\[float,[^\]]*\]", "float", re.sub(r"float\[[^\]]*\]", "float", z[2])), t)
            if u != t: n += 1; f.write_text(u)
        note("unit removed from the model's code", c, "files", n)
    f = m / "viva-mgen/viva_mgen/processes/mass.py"; t = f.read_text(); assert "Current cell volume (fL), snapshot." in t; f.write_text(t.replace("Current cell volume (fL), snapshot.", "Current cell volume, snapshot.")); note("U3", "fL removed from the volume's description")
    for p in list((d / "runs").iterdir()) + list((d / "mgen_runs").iterdir()): meta(p, lambda x: x.update(cache_dir=x["cache_dir"].replace("/study3r2/model/", "/study3r2/model_units/")))
def deleted2(): clone("deleted2", runs=("basal_s0", "with_aa_s0")); note("D11 to D14", "nothing yet: with_aa_s0 is removed after the Explorer has seen it")
def edited2():
    d = clone("edited2", runs=("with_aa_s0",))
    for k in ("E11", "E12", "E13", "E14"): run(d, "basal_s0", f"basal_{k}")
    c = yaml.safe_load((CLEAN / "ws/.explorer/comparisons/amino-acids-one-replicate.yaml").read_text()); c["name"] = "edited-run"; c["groups"][0]["samples"] = [{"run": "basal_E14", "label": "basal_E14"}]
    (d / "ws/.explorer/comparisons/edited-run.yaml").write_text(yaml.safe_dump(c, sort_keys=False)); note("E11 to E14", "nothing yet: edited after the Explorer has read them")
for n in names:
    done.clear(); globals()[n]()
    if done or not (W / n / "damage.json").exists(): (W / n / "damage.json").write_text(json.dumps(done, indent=1, default=str))
    print(n, "made", flush=True)
