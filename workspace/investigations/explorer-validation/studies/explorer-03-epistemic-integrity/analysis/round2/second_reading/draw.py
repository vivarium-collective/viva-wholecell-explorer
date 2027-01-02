"""The second reading's 20 fresh places: ../draw.py's own pools, with another seed and without anything drawn before.
    draw.py <address of the Explorer on the unaltered copy> <its source folder> <basal_s0's folder>     writes places.yaml
One of each four is on the page that #179 changed for that type of damage, so that chance cannot leave the fix untested; the other three are on pages drawn at random."""
import glob, random, sys, yaml
from pathlib import Path
import pyarrow.parquet as pq
HERE = Path(__file__).parent; src = (HERE.parent / "draw.py").read_text().split("out = {}\n")[0].replace("random.Random(20270105)", "random.Random(20270106)")
exec(src)
before = yaml.safe_load((HERE.parent / "places.yaml").read_text())
SEEN = {"PGLUCISOM-RXN", "EG10823-MONOMER", "CA+2", "CHORISMATE"}                         # looked at while fixing
taken |= {p[k] for p in before.values() for k in ("column", "item", "given_to") if p.get(k)} | SEEN
out, sc = {}, pq.read_schema(next(f for f in sorted(glob.glob(sys.argv[3] + "/parquet/**/*.pq", recursive=True)) if "/history/" in f))
def place(k, kind, page, what, q, h, **more): out[k] = dict(type=kind, page=page, what=what, q=q, h=h, **more)
def four(ways, fixed): return [fixed] + rnd.sample([w for w in ways if w != fixed], 3)
def column(k, kind, way, copy, **more):
    pool = [c for c in (drawn if way == "cell" else cols) if kind != "no unit" or cols[c]["unit"] and c not in EXCEPTIONS and str(sc.field(c).type) == "double"]
    c = take(left(pool)); h = {"cell": "cell", "recorded": f"recorded={c}", "listener": f"listener={group(c)}", "plots": f"plots={c}", "measure": "measure"}[way]
    place(k, kind, way, cols[c]["label"], f"run={copy}", h, column=c, **more)
WAYS = ["cell", "recorded", "listener", "plots", "measure"]
for i, w in enumerate(four(WAYS, "measure"), 15):
    t = rnd.randrange(100, 2300); column(f"N{i}", "no value", w, "basal_s0", seconds=[t, t + 99])
gen = rnd.choice([2, 3, 5, 7, 9]); R = f"run=recorded:{LN}:{gen}"                         # not 4 and 8, read before, nor 6, cut short in round 1
G = {"id: a metabolite": ("metabolites", "what made and used it"), "id: a complex": ("complexes", "what formed it"), "id: a reaction": ("reactions", "its rate"), "process": (None, "what the process did"), "browse": (None, "production by FBA reactions, in Metabolites")}
procs = sorted(r["id"] for r in g("catalog", kind="processes", size="1000")["rows"])
for i, w in enumerate(four(sorted(G), "id: a reaction"), 15):
    k, what = G[w]; item = take(ids(k, (lambda r: r.get("type", "").startswith("metabolic") and abs(r.get("rate") or 0) > 1) if k == "reactions" else present)) if k else take(procs) if w == "process" else None
    h = {"id: a reaction": f"id=reaction:{item}", "process": f"id={item}", "browse": "browse=metabolites"}.get(w, f"id={item}")
    place(f"G{i}", "not replayed", w.split(":")[0], what, R, h, generation=gen, item=item)
I = {"browse: renamed protein": ("proteins", "browse=proteins"), "browse: renamed metabolite": ("metabolites", "browse=metabolites"), "browse: renamed complex": ("complexes", "browse=complexes"), "id: renamed protein": ("proteins", None),
     "id: renamed complex": ("complexes", None), "player: renamed complex": ("complexes", "player/"), "groups: renamed protein": ("proteins", "groups=amino-acids-one-replicate")}
for i, w in enumerate(four(sorted(I), rnd.choice(["browse: renamed protein", "browse: renamed metabolite"])), 15):
    k, h = I[w]; page, how = w.split(": "); item = take(ids(k, present))
    place(f"I{i}", "renamed or repeated id", page, how, "run=basal_s0", f"id={item}" if h is None else h + item if h == "player/" else h, item=item)
for i, w in enumerate(four(WAYS, "cell"), 15): column(f"U{i}", "no unit", w, "basal_s0")
for i, w in enumerate(four(["recorded", "listener", "player", "browse", "genome", "metabolism", "groups", "differs"], "groups"), 15):
    t = rnd.randrange(100, 2300); c = item = None
    if w in ("recorded", "listener"): c = take(left(cols)); h = f"{w}={c if w == 'recorded' else group(c)}"
    elif w == "player": c = take(left(drawn)); h = "player"
    elif w == "browse": item = take(ids("metabolites", present)); h = "browse=metabolites"
    elif w == "genome": c = L + "rna_counts__mRNA_counts"; h = "genome"
    elif w == "metabolism": c = L + "fba_results__reaction_fluxes"; h = "metabolism"
    else: item = take(ids("proteins", present)); h = "differs" if w == "differs" else "groups=edited-run"
    place(f"E{i}", "edited run", w, "one value, by 1% or one molecule", f"run=basal_E{i}" + ("&compare=with_aa_s0" if w == "differs" else ""), h, second=t, **({"column": c} if c else {"item": item}))
(HERE / "places.yaml").write_text("# The second reading's 20 fresh places, drawn by draw.py before any copy was damaged for them.\n" + yaml.safe_dump(out, sort_keys=False, width=180, allow_unicode=True))
for k, p in out.items(): print(k, p["page"], "|", p["what"], "|", p.get("column") or p.get("item"), p.get("seconds") or p.get("second") or p.get("generation") or "")
