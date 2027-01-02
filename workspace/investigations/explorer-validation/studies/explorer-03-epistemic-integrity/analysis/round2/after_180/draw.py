"""The 11 fresh places after #180 and the 10 places read again as a spot check.     draw.py <address of the Explorer, a46d323, on the unaltered copy>     writes places.yaml
Seed 20270107. Which pages is fixed by the plan; which generation, protein, process, list and steps is drawn."""
import json, random, sys, urllib.parse, urllib.request, yaml
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
HERE, B, rnd = Path(__file__).parent, sys.argv[1], random.Random(20270107); LN = "main_basal_seed2_10gen_reference"; MEDIUM = "listeners__fba_results__media_id"
g = lambda p, **q: json.load(urllib.request.urlopen(f"{B}/api/{p}?" + urllib.parse.urlencode(q), timeout=300))
def rows(kind, run):
    d = g("catalog", kind=kind, run=run, size=500, page=0); n = -(-d["total"] // 500)
    with ThreadPoolExecutor(4) as ex: return d["rows"] + [r for x in ex.map(lambda p: g("catalog", kind=kind, run=run, size=500, page=p)["rows"], range(1, n)) for r in x]
before = [p for f in (HERE.parent / "places.yaml", HERE.parent / "second_reading/places.yaml") for p in yaml.safe_load(f.read_text()).values()]
SEEN = {"EG10238-MONOMER", "EG10823-MONOMER", "process:agents/0/ecoli-metabolism"} | {p["item"] for p in before if p.get("item")}      # drawn before, or looked at while fixing
out = {}
def place(k, kind, page, what, q, h, **more): out[k] = dict(type=kind, page=page, what=what, q=q, h=h, **more)
gen = lambda: rnd.choice([7, 9, 10])                       # 1, 4, 5 and 8 were looked at before; 2, 3 and 6 are damaged in some copies
for i, (kind, what) in enumerate({"reactions": "the mean flux", "tus": "initiations and synthesis probability", "tfs": "promoter-bound copies", "processes": "what each made and used", "unique": "counts at start and end"}.items(), 19):
    n = gen(); place(f"G{i}", "not replayed", "browse", what, f"run=recorded:{LN}:{n}", f"browse={kind}", generation=n, item=None)
n = gen(); R = f"recorded:{LN}:{n}"; part = sorted(r["id"] for r in rows("proteins", R) if r.get("no_total") and r["id"] not in SEEN)
place("G24", "not replayed", "browse", "total of a protein counted only in part", f"run={R}", "browse=proteins", generation=n, item=rnd.choice(part))
n = gen(); R = f"recorded:{LN}:{n}"; place("G25", "not replayed", "process", "what the process did", f"run={R}", "id=" + (p := rnd.choice(sorted(r["id"] for r in rows("processes", R) if r["id"] not in SEEN))), generation=n, item=p)
k = rnd.choice(["metabolites", "reactions"]); place("C15", "column removed", "browse", "reaction fluxes", "run=basal_s0", f"browse={k}", column="listeners__fba_results__reaction_fluxes")
place("C16", "column removed", "measure", "the medium's name", "run=basal_s0", "measure", column=MEDIUM)
t = rnd.randrange(100, 2300)
place("N19", "no value", "listener", "the medium's name", "run=basal_s0", "listener=fba_results", column=MEDIUM, seconds=[t, t + 99])
place("N20", "no value", "process", "the medium's name", "run=basal_s0", "id=process:agents/0/ecoli-metabolism", column=MEDIUM, seconds=[t, t + 99])
again = [x for v in yaml.safe_load((HERE.parent / "plan.yaml").read_text())["after_180"]["again"].values() if isinstance(v, list) for x in v]
R2 = yaml.safe_load((HERE.parent / "second_reading/readings.yaml").read_text()); pool = sorted(k for k, r in R2.items() if not r.get("not_counted") and k not in again)
assert len(pool) == 99, len(pool); spot = sorted(rnd.sample([k for k in pool if k[0] != "E"], 10))
(HERE / "places.yaml").write_text("# After #180: 11 fresh places and the spot check, drawn by draw.py before any copy was damaged for them.\n" + yaml.safe_dump({"fresh": out, "spot_check": spot}, sort_keys=False, width=180, allow_unicode=True))
for k, p in out.items(): print(k, p["page"], p["h"], "|", p["what"], "|", p.get("item") or p.get("column"), p.get("generation") or p.get("seconds") or "")
print("partly counted", len(part), "spot check", spot)
