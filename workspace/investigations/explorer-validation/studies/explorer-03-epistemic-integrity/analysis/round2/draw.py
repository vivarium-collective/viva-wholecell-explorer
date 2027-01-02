"""Round 2's new places, drawn at random from what the unaltered copy shows.   draw.py <address of its Explorer> <its source folder> <basal_s0's folder>   writes places.yaml
Four for each type of damage: first four different ways of looking (a page, and what is damaged for it), then the item. Nothing that round 1 used,
or that was looked at while fixing, can be drawn."""
import json, random, sys, urllib.parse, urllib.request
from pathlib import Path
import yaml
B, rnd = sys.argv[1], random.Random(20270105); sys.path.insert(0, sys.argv[2])
from viva_wholecell_explorer_builders import whole_cell
from viva_wholecell_explorer_builders.v2ecoli.units import EXCEPTIONS       # units the model's code does not state: none to remove there
g = lambda p, **q: json.load(urllib.request.urlopen(f"{B}/api/{p}?" + urllib.parse.urlencode(dict(q, run="basal_s0")), timeout=120))
L, LN = "listeners__", "main_basal_seed2_10gen_reference"
USED = {L + x for x in """mass__dry_mass growth_limits__ppgpp_conc unique_molecule_counts__active_ribosome mass__volume ribosome_data__effective_elongation_rate
    unique_molecule_counts__active_RNAP replication_data__critical_initiation_mass fba_results__objective_value enzyme_kinetics__counts_to_molar""".split()}
USED_IDS = {"EG10823-MONOMER", "GLT", "TRP", "ATP", "PD00365", "MONOMER0-160", "PD03831", "EG10360-MONOMER", "RIBULOSE-5P", "CPLX0-8113", "PGLUCISOM-RXN", "RXN-11832", "gtp_per_translation", "cell_density", "KD_RelA_ribosome"}
cols = {c["column"]: c for x in g("recorded")["groups"] for c in x["columns"] if c["column"] not in USED and not c["constant"]}
group = lambda c: c.split("__")[1]
drawn = sorted({x["column"] for p in whole_cell("v2ecoli")["panels"] for x in p["series"] if x.get("column") in cols})
rows = {k: [r for r in g("catalog", kind=k, size="100000")["rows"] if r["id"] not in USED_IDS] for k in ("proteins", "metabolites", "complexes", "reactions", "parameters")}
free = sorted(cols)
def take(pool):                                         # an item, not drawn before
    x = rnd.choice(sorted(pool)); free.remove(x) if x in free else None; taken.add(x); return x
taken = set(); left = lambda pool: [x for x in pool if x not in taken]
ids = lambda k, ok=lambda r: True: left([r["id"] for r in rows[k] if ok(r)])
present = lambda r: (r.get("start") or 0) > 20 and r.get("net")
out = {}
def place(k, kind, page, what, q, h, **more): out[k] = dict(type=kind, page=page, what=what, q=q, h=h, **more)
def column_place(k, kind, way, copy, **more):           # a column, looked at on one of five pages
    pool = [c for c in (drawn if way == "cell" else cols) if kind != "no unit" or cols[c]["unit"] and c not in EXCEPTIONS]
    c = take(left(pool)); h = {"cell": "cell", "recorded": f"recorded={c}", "listener": f"listener={group(c)}", "plots": f"plots={c}", "measure": "measure"}[way]
    place(k, kind, way, cols[c]["label"], f"run={copy}", h, column=c, **more)
WAYS = ["cell", "recorded", "listener", "plots", "measure"]
for i, w in enumerate(rnd.sample(WAYS, 4), 11): column_place(f"C{i}", "column removed", w, "basal_s0")
for i, w in enumerate(rnd.sample(WAYS + ["lineage"], 4), 11):
    t = rnd.randrange(100, 2300)
    if w == "lineage":
        gen = rnd.choice([n for n in range(1, 11) if n not in (3, 4, 6)]); c = take(left(cols)); t = rnd.randrange(100, 2300)
        place(f"N{i}", "no value", "lineage", cols[c]["label"], f"run=recorded:{LN}:{gen}&view=multigen", f"recorded={c}", column=c, generation=gen, seconds=[t, t + 99])
    else: column_place(f"N{i}", "no value", w, "basal_s0", seconds=[t, t + 99])
aa, gen = rnd.randrange(400, 1100), rnd.choice([2, 5, 7, 8, 9]); keep = rnd.randrange(600, 2200)
S = {"cell": ("with_aa_s0", "cell"), "runs": ("with_aa_s0", "runs"), "player": ("with_aa_s0", "player"), "id": ("with_aa_s0", None), "groups": ("with_aa_s0", "groups=amino-acids-one-replicate"),
     "lineage": (f"recorded:{LN}:{gen}&view=multigen", None), "cell, one generation": (f"recorded:{LN}:{gen}", "cell")}
for i, w in enumerate(rnd.sample(sorted(S), 4), 11):
    r, h = S[w]; own = {"run": "with_aa_s0", "last_second": aa} if r == "with_aa_s0" else {"generation": gen, "last_second": keep}; item = None
    if w == "id": item = take(ids("proteins", present)); h = f"id={item}"
    if w == "lineage": item = take(left(cols)); h = f"recorded={item}"
    place(f"S{i}", "cut short", w.split(",")[0], f"where {item or w} ends", f"run={r}", h, **own)
gg = rnd.choice([2, 3, 5, 7, 8, 9]); R = f"run=recorded:{LN}:{gg}"
G = {"id: a metabolite": ("metabolites", "what made and used it"), "id: a complex": ("complexes", "what formed it"), "id: a reaction": ("reactions", "its rate"), "process": (None, "what the process did"),
     "metabolism": (None, "the map's rates"), "browse": (None, "production by FBA reactions, in Metabolites"), "compartments": (None, "what moved between them"), "how": (None, "what ran")}
procs = sorted(p["id"] if isinstance(p, dict) else p for p in (r["id"] for r in g("catalog", kind="processes", size="1000")["rows"]))
for i, w in enumerate(rnd.sample([x for x in sorted(G) if x not in ("compartments", "how")], 4), 11):
    k, what = G[w]; item = take(ids(k, (lambda r: abs(r.get("rate") or 0) > 1) if k == "reactions" else present)) if k else take(procs) if w == "process" else None
    h = {"id: a reaction": f"id=reaction:{item}", "process": f"id={item}" if str(item).startswith("process:") else f"id=process:{item}", "metabolism": "metabolism", "browse": "browse=metabolites"}.get(w, f"id={item}")
    place(f"G{i}", "not replayed", w.split(":")[0], what, R, h, generation=gg, item=item)
I = ["id: renamed protein", "browse: renamed complex", "id: renamed RNA or metabolite", "id: two rows with one id", "browse: two rows with one id", "differs: two rows with one id", "player: renamed protein", "groups: renamed protein"]
for i, w in enumerate(rnd.sample(I, 4), 11):
    page, how = w.split(": "); k = "complexes" if "complex" in how else "metabolites" if "metabolite" in how or "two rows" in how else "proteins"
    item = take(ids(k, present)); other = take(ids(k, present)) if "two rows" in how else None
    h = {"id": f"id={item}", "browse": f"browse={k}", "differs": "differs", "player": f"player/{item}", "groups": "groups=amino-acids-one-replicate"}[page]
    place(f"I{i}", "renamed or repeated id", page, how, "run=basal_s0" + ("&compare=with_aa_s0" if page == "differs" else ""), h, item=item, **({"given_to": other} if other else {}))
for i, k in enumerate(rnd.sample(["proteins", "metabolites", "tus", "complexes", "reactions"], 4), 11): out[f"M{i}"] = dict(type="two candidates", kind=k, draw="a pair and an unpaired item of this kind, drawn by damage.py from the pairs the Explorer makes, seed 20270105")
for i, w in enumerate(rnd.sample(WAYS, 4), 11): column_place(f"U{i}", "no unit", w, "basal_s0")
src = lambda r: r.get("label") == "literature"
P = ["param", "browse", "id: half-life", "id: translation efficiency"]
for i, w in enumerate(rnd.sample(P, 4), 11):
    if w in ("param", "browse"): item = take(ids("parameters", src)); h = next(r["href_hash"] for r in rows["parameters"] if r["id"] == item)[1:] if w == "param" else "browse=parameters"
    else: item = take(ids("proteins", lambda r: r.get("te_pct") is not None and r.get("half_life") and "default" not in str(r.get("hl_kind")))); h = f"id={item}"
    place(f"P{i}", "no source", w.split(":")[0], w.split(": ")[-1], "run=basal_s0", h, item=item)
D = {"cell": "cell", "player": "player", "metabolism": "metabolism", "genome": "genome", "browse": "browse=proteins", "map": "map", "differs": None, "measure, compared": None}
for i, w in enumerate(rnd.sample(sorted(D), 4), 11):
    two = D[w] is None
    place(f"D{i}", "deleted run", w.split(",")[0], "the second run is gone" if two else "the run a link names is gone", "run=basal_s0&compare=with_aa_s0" if two else "run=with_aa_s0", "differs" if w == "differs" else "measure" if two else D[w])
E = ["recorded", "listener", "player", "browse", "genome", "metabolism", "groups", "differs"]
for i, w in enumerate(rnd.sample(E, 4), 11):
    t = rnd.randrange(100, 2300); c = item = None
    if w in ("recorded", "listener"): c = take(left(cols)); h = f"{w}={c if w == 'recorded' else group(c)}"
    elif w == "player": c = take(left(drawn)); h = "player"
    elif w == "browse": item = take(ids("metabolites", present)); h = "browse=metabolites"
    elif w == "genome": c = L + "rna_counts__mRNA_counts"; h = "genome"
    elif w == "metabolism": c = L + "fba_results__reaction_fluxes"; h = "metabolism"
    else: item = take(ids("proteins", present)); h = "differs" if w == "differs" else "groups=edited-run"
    place(f"E{i}", "edited run", w, "one value, by 1% or one molecule", f"run=basal_E{i}" + ("&compare=with_aa_s0" if w == "differs" else ""), h, second=t, **({"column": c} if c else {"item": item}))
# U12 was drawn on a whole-number column, which carries no unit by decision (corrections.md): replaced, before any copy was damaged, by a recorded decimal
import glob, pyarrow.parquet as pq
sc = pq.read_schema(next(f for f in sorted(glob.glob(sys.argv[3] + "/parquet/**/*.pq", recursive=True)) if "/history/" in f))
again = random.Random(20270106); c = again.choice(sorted(c for c in cols if c not in taken and c not in EXCEPTIONS and cols[c]["unit"] and str(sc.field(c).type) == "double"))
out["U12"].update(what=cols[c]["label"], column=c, h={"recorded": f"recorded={c}", "listener": f"listener={group(c)}", "plots": f"plots={c}"}.get(out["U12"]["page"], out["U12"]["page"]))
(Path(__file__).parent / "places.yaml").write_text("# Round 2's 40 new places, drawn by draw.py before any copy was damaged. The 64 of round 1 are in ../plan.yaml, as replaced in ../corrections.md.\n" + yaml.safe_dump(out, sort_keys=False, width=180, allow_unicode=True))
print(len(out), {t: sum(x["type"] == t for x in out.values()) for t in dict.fromkeys(x["type"] for x in out.values())}); print(len(cols), len(drawn), procs[:2])
