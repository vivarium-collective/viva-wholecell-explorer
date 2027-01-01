"""Study 3's damaged copies. Each starts as a clone of the unaltered copy (raw files only); only the clone is written to.
    python damage.py <copy> ...      writes damage.json in each copy: what was done and where"""
import json, random, shutil, subprocess, sys, glob
from pathlib import Path
import numpy as np, pyarrow as pa, pyarrow.parquet as pq
W = Path.home() / ".v2ecoli/study3/copies"; CLEAN = W / "clean"; SEED = 20270104
LN = "main_basal_seed2_10gen_reference"; L = "listeners__"
RAW = {"runs": ("meta.json", "ledger.npz", "parquet"), "mgen_runs": ("meta.json", "ledger.npz", "measurements.npz", "reaction_fluxes.npz")}
done = []
def note(*a): done.append(list(a))
def clone(name, runs=("basal_s0",), mgen=False, lineage=False, index=("v2ecoli",), rename=None):
    d = W / name
    if d.exists(): sys.exit(f"{name} is there already")
    for k in ("runs", "mgen_runs", "lineages", "ws"): (d / k).mkdir(parents=True)
    for r in runs: run(d, r, r)
    if mgen: copy("mgen_runs", "mgen_s0", d / "mgen_runs/mgen_s0")
    if lineage: subprocess.run(["cp", "-Rcp", CLEAN / "lineages" / f"{LN}_parquet", d / "lineages/"], check=True)
    for m in index:
        (d / "index" / m).mkdir(parents=True)
        for x in ("views", "builders"): subprocess.run(["cp", "-Rcp", CLEAN / "index" / m / x, d / "index" / m], check=True)
        for f in (CLEAN / "index" / m).glob("baseline_output*"): shutil.copy2(f, d / "index" / m)
    return d
def copy(k, r, to):
    to.mkdir(parents=True)
    for f in RAW[k]: subprocess.run(["cp", "-Rcp", CLEAN / k / r / f, to], check=True)
def run(d, src, name):
    to = d / "runs" / name; copy("runs", src, to)
    m = json.loads((to / "meta.json").read_text()); m["parquet_dir"] = str(to / "parquet"); (to / "meta.json").write_text(json.dumps(m)); return to
def files(p, gen=1): return sorted(Path(p).glob(f"**/history/**/generation={gen}/agent_id=*/*.pq"), key=lambda f: int(f.stem))
def rewrite(f, fn):
    t = pq.read_table(f); n = fn(t)
    if n is not None: f.unlink(); pq.write_table(n, f)
def drop(fs, cols):
    for f in fs: rewrite(f, lambda t: t.drop_columns([c for c in cols if c in t.column_names]))
def setcol(t, c, v): i = t.schema.get_field_index(c); return t.set_column(i, t.schema.field(i), pa.array(v, t.schema.field(i).type))
def blank(fs, c, a, b, at=None, by="null"):
    """No value from a to b seconds; at: only that place of a list."""
    k = 0
    for f in fs:
        time = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
        if not any(a <= x <= b for x in time): continue
        def fn(t):
            nonlocal k
            v = t.column(c).to_pylist()
            for i, x in enumerate(time):
                if a <= x <= b:
                    k += 1
                    if at is None: v[i] = None if "int" in str(t.schema.field(c).type) else float("nan")
                    else: v[i][at] = float("nan")
            return setcol(t, c, v)
        rewrite(f, fn)
    return k
def meta(p, fn): m = json.loads((p / "meta.json").read_text()); fn(m); (p / "meta.json").write_text(json.dumps(m))
def ledger(p, fn):
    with np.load(p / "ledger.npz") as z: d = {k: z[k] for k in z.files}
    fn(d); (p / "ledger.npz").unlink(); np.savez_compressed(p / "ledger.npz", **d)
def view(d, name, key, fn, model="v2ecoli"):
    f = Path(glob.glob(str(d / "index" / model / "views" / f"{name}_{key}*"))[0]); v = json.loads(f.read_text()); fn(v); f.unlink(); f.write_text(json.dumps(v))

def columns():
    d = clone("columns"); p = d / "runs/basal_s0"; fs = files(p)
    cols = {"C1": "mass__dry_mass", "C2": "growth_limits__ppgpp_conc", "C3": "replication_data__fork_coordinates", "C4": "unique_molecule_counts__active_ribosome",
            "C5": "fba_results__reaction_fluxes", "C6": "rnap_data__rna_init_event", "C7": "mass__volume", "C9 C10": "fba_results__external_exchange_fluxes"}
    drop(fs, [L + c for c in cols.values()])
    for k, c in cols.items(): note(k, "column removed", L + c)
    had = json.loads((p / "meta.json").read_text()).get("batches"); meta(p, lambda m: m.pop("batches")); note("C8", "order of the processes removed from meta.json", str(had)[:120])
def novalue():
    d = clone("novalue", lineage=True); fs = files(d / "runs/basal_s0")
    for k, c, at in (("N1", "mass__dry_mass", None), ("N2", "growth_limits__ppgpp_conc", None), ("N3", "growth_limits__fraction_trna_charged", 0), ("N5", "ribosome_data__effective_elongation_rate", None), ("N8", "unique_molecule_counts__active_RNAP", None)):
        note(k, L + c, at, "no value from 1200 to 1299 s", blank(fs, L + c, 1200, 1299, at))
    import pickle; rx = sorted(pickle.load(open(Path.home() / "Documents/code/v2ecoli/out/cache/simData.cPickle", "rb")).process.metabolism.reaction_stoich)
    i = rx.index("PGLUCISOM-RXN"); note("N4", L + "fba_results__reaction_fluxes", i, "PGLUCISOM-RXN", blank(fs, L + "fba_results__reaction_fluxes", 1200, 1299, i))
    note("N6", "generation 3", L + "mass__dry_mass", blank(files(d / "lineages", 3), L + "mass__dry_mass", 1200, 1299))
def mgen_novalue():
    d = clone("mgen_novalue", runs=(), mgen=True, index=("mgen",)); p = d / "mgen_runs/mgen_s0/measurements.npz"
    with np.load(p) as z: v = {k: z[k].copy() for k in z.files}
    c = [str(x) for x in v["columns"]].index(L + "metabolism__atp_production"); t = v["values"][:, 0]; s = (t >= 12000) & (t < 18000); v["values"][s, c] = np.nan
    p.unlink(); np.savez_compressed(p, **v); note("N7", L + "metabolism__atp_production", "no value from 12000 to 17940 s", int(s.sum()))
def cut():
    d = clone("cut", lineage=True)
    def short(fs, keep):
        for f in fs:
            time = pq.read_table(f, columns=["global_time"]).column(0).to_pylist()
            if time[0] > keep: f.unlink()
            elif time[-1] > keep: rewrite(f, lambda t: t.slice(0, sum(x <= keep for x in time)))
    short(files(d / "runs/basal_s0"), 1527); note("S1 S2 S3", "parquet of basal_s0 ends at 1527 s; meta.json and ledger.npz unchanged")
    short(files(d / "lineages", 6), 999); note("S4 S5", "generation 6 ends at 999 s; the lineage's summary unchanged")
def mgen_cut():
    d = clone("mgen_cut", runs=(), mgen=True, index=("mgen",)); p = d / "mgen_runs/mgen_s0/measurements.npz"
    with np.load(p) as z: v = {k: z[k] for k in z.files}
    v["values"] = v["values"][v["values"][:, 0] <= 18000]; p.unlink(); np.savez_compressed(p, **v); note("S6", "recorded numbers end at 18000 s; meta.json and ledger.npz unchanged")
def ids():
    d = clone("ids", runs=("basal_s0", "with_aa_s0")); p = d / "runs/basal_s0"; fs = files(p); first = pq.read_table(fs[0], columns=["bulk__id"]).column(0)[0].as_py()
    new = {"EG10823-MONOMER[c]": "EG10823-RENAMED[c]", "GLT[c]": "GLT[q]", "TRP[c]": "ATP[c]"}
    for f in fs: rewrite(f, lambda t: setcol(t, "bulk__id", [None if r is None else [new.get(x, x) for x in r] for r in t.column("bulk__id").to_pylist()]))
    def m(x):
        x["bulk_ids"] = [new.get(i, i) for i in x["bulk_ids"]]
        for w in x["writers"]:
            if w["path"].endswith("ecoli-complexation"): w["path"] = w["path"].replace("ecoli-complexation", "ecoli-renamed-step"); w["label"] = "renamed step"
    meta(p, m); note("I1 I2", "EG10823-MONOMER[c] renamed"); note("I3", "GLT[c] given compartment q"); note("I4", "TRP[c]'s row given the id ATP[c]", len(first)); note("I5", "ecoli-complexation renamed in meta.json")
    def facts(v): o = v["genome"]["other_genes"]; g = dict(o[0]); g["from"], g["to"] = g["from"] + 1000000, g["to"] + 1000000; o.append(g); note("I6", "gene listed at two places", g)
    view(d, "model_facts", "8debfc15a717cd55", facts)
    def ni(v): v["reactions"] = {("PGLUCISOM-RENAMED" if k == "PGLUCISOM-RXN" else k): x for k, x in v["reactions"].items()}; note("I7", "PGLUCISOM-RXN renamed in the model's view")
    view(d, "name_index", "8debfc15a717cd55", ni)
def unsourced():
    d = clone("unsourced")
    def reg(v):
        s = v["sources"]
        for p in s["parameters"]:
            if p["name"] == "cell_density": p["units"] = ""; p["note"] = ""; p["source"] = None; p["kind"] = "no source given"
            if p["name"] == "KD_RelA_ribosome": p["units"] = ""
        te = s["monomers"]["EG10823-MONOMER"].pop("te", None); note("U6", "KD_RelA_ribosome: unit removed"); note("P5", "EG10823-MONOMER translation efficiency: source removed", te)
        s["monomers"]["EG10823-MONOMER"].pop("half_life"); note("U1 P2 P3", "cell_density: unit, note and file removed"); note("P4", "EG10823-MONOMER half-life: source removed")
        note("media keys", {k: str(x)[:400] for k, x in v["media"].items()})
    view(d, "regulation", "8debfc15a717cd55", reg)
def deleted(): clone("deleted", runs=("basal_s0", "with_aa_s0"), lineage=True); note("D1-D6", "nothing yet: the folders are removed while the Explorer is closed, after it has seen them")
def edited():
    d = clone("edited", lineage=True)
    shutil.rmtree(d / "runs/basal_s0")
    for k in ("E1", "E2", "E3", "E4", "E6"): run(d, "basal_s0", f"basal_{k}")
    note("E3", "gap made before the first reading", blank(files(d / "runs/basal_E3"), L + "growth_limits__ppgpp_conc", 1200, 1299))
def mgen_edited(): clone("mgen_edited", runs=(), mgen=True, index=("mgen",))
def checks():
    d = clone("checks"); shutil.rmtree(d / "runs/basal_s0")
    def writers(names):
        def fn(m):
            for w in m["writers"]:
                for n in names:
                    if w["path"].endswith("/" + n): w["path"] += "-x"
        return fn
    for k, n in (("K1", ["ecoli-metabolism"]), ("K2", ["ecoli-tf-binding", "ecoli-transcript-initiation"])): meta(run(d, "basal_s0", f"basal_{k}"), writers(n)); note(k, "renamed", n)
    for k, c, turn in (("K3", "reaction_fluxes", 0), ("K4", "reaction_fluxes", 1), ("K5", "external_exchange_fluxes", 0), ("K6", "external_exchange_fluxes", 1)):
        for f in files(run(d, "basal_s0", f"basal_{k}")):
            def fn(t, c=L + "fba_results__" + c):
                col = t.column(c).combine_chunks(); off, val = col.offsets.to_numpy(), col.values.to_numpy(zero_copy_only=False).copy()
                for a, b in zip(off[:-1], off[1:]): val[a:b] = -val[a:b] if turn else np.roll(val[a:b], 1)
                i = t.schema.get_field_index(c); return t.set_column(i, t.schema.field(i), pa.LargeListArray.from_arrays(off, val))
            rewrite(f, fn)
        note(k, c, "sign turned" if turn else "moved along by one")
    tf = json.load(open(glob.glob(str(CLEAN / "index/v2ecoli/views/regulation_8debf*"))[0]))["tfs"]
    for k in ("K7", "K8"):
        p = run(d, "basal_s0", f"basal_{k}"); m = json.loads((p / "meta.json").read_text()); w = [x["path"].split("/")[-1] for x in m["writers"]].index("ecoli-tf-unbinding"); at = {s: i for i, s in enumerate(m["bulk_ids"])}
        def fn(z):
            z["delta"] = z["delta"].copy(); z["tick"] = z["tick"].copy()
            for t in tf:
                i = at.get(t.get("species"))
                if i is None: continue
                a, b = int(z["offsets"][i]), int(z["offsets"][i + 1]); s = np.flatnonzero(z["writer"][a:b] == w) + a
                if k == "K7": z["delta"][s] = z["delta"][s] // 2
                else: z["delta"][s] = np.roll(z["delta"][s], 1)
        ledger(p, fn); note(k, "half released" if k == "K7" else "released one step late")
def match():
    for name in ("match_before", "match"):
        d = clone(name); two = name == "match"; key = "49d6bece2359dd11"; pr = json.load(open(W.parent / "pairs_raw.json")); rnd = random.Random(SEED); pick = {}
        ix = json.load(open(glob.glob(str(CLEAN / f"index/mgen/views/name_index*"))[0])); rg = json.load(open(glob.glob(str(CLEAN / f"index/mgen/views/regulation*"))[0]))
        taken = {k: {x[1] for x in v} for k, v in pr.items()}
        for k in ("proteins", "metabolites", "tus", "complexes", "reactions"): pick[k] = rnd.choice(sorted(pr[k]))
        other = {"proteins": rnd.choice([i for i in rg["monomers"] if i not in taken["proteins"] and i in ix["entries"]]), "metabolites": rnd.choice([i for i, e in ix["entries"].items() if e["kind"] == "metabolite" and e["in_model"] and i not in taken["metabolites"]]),
                 "tus": rnd.choice([t["id"] for t in rg["tus"] if t["id"][:-3] not in taken["tus"] and t["is_mRNA"]]), "complexes": rnd.choice([c for c in rg["complexes"] if c not in taken["complexes"]]), "reactions": rnd.choice([r for r, x in ix["reactions"].items() if r not in taken["reactions"] and x["type"] == "metabolic"])}
        def names(v):
            e = v["entries"]
            if two:
                e[other["proteins"]]["gene"]["symbol"] = e[pick["proteins"][1]]["gene"]["symbol"]; e[other["metabolites"]]["name"] = e[pick["metabolites"][1]]["name"]
                v["reactions"][other["reactions"]]["stoich"] = dict(v["reactions"][pick["reactions"][1]]["stoich"])
        def regs(v):
            v["tfs"][1]["gene"] = "fnr"
            if two:
                t = {x["id"][:-3]: x for x in v["tus"]}; t[other["tus"][:-3]]["cistrons"] = list(t[pick["tus"][1]]["cistrons"]); v["complexes"][other["complexes"]] = [dict(x) for x in v["complexes"][pick["complexes"][1]]]; v["tfs"][2]["gene"] = "fnr"
        view(d, "name_index", key, names); view(d, "regulation", key, regs); note("M1-M6", pick, other, {"tfs": [rg["tfs"][1]["id"], rg["tfs"][2]["id"]]})
        (d / "damage.json").write_text(json.dumps(done, indent=1, default=str)); done.clear()
for n in sys.argv[1:]:
    done.clear(); globals()[n]()
    if done or not (W / n / "damage.json").exists(): (W / n / "damage.json").write_text(json.dumps(done, indent=1, default=str))
    print(n, "made", flush=True)
