"""After #181, on the unaltered runs: is every 'not recorded', 'not worked out', 'no total' and 'no process binds' on the five kinds of page true?
Also: the production and consumption of the renamed metabolites against the unaltered run's.
    false_alarms.py <working folder> <address: clean v2ecoli> <clean viva-mgen> <ids2> <ids3> <ids181> <model folder> <out.json>
The pages are those saved by look.py; the lists are read whole; both are held against the runs' own files and the models' code."""
import glob, json, re, sys, urllib.parse, urllib.request, yaml
from pathlib import Path
import numpy as np, pyarrow.parquet as pq
W = Path(sys.argv[1]); B, BM, B2, B3, B1 = sys.argv[2:7]; MODEL, out = Path(sys.argv[7]), sys.argv[8]; K = W / "copies/clean"; G7 = "recorded:main_basal_seed2_10gen_reference:7"; FLUX = "listeners__fba_results__reaction_fluxes"
g = lambda b, p, **q: json.load(urllib.request.urlopen(f"{b}/api/{p}?" + urllib.parse.urlencode(q), timeout=300))
def lst(b, kind, run):
    d = g(b, "catalog", kind=kind, run=run, size=500, page=0); return d["rows"] + [r for i in range(1, -(-d["total"] // 500)) for r in g(b, "catalog", kind=kind, run=run, size=500, page=i)["rows"]], d["summary"]
P = {r["id"]: r for f in ("alarms", "mgen_alarms") for r in json.loads((W / f"after181/pages/{f}.json").read_text())}
says = lambda t: sorted({l.strip()[:230] for l in t.split("\n") if re.search(r"not recorded|not worked out|no total|not shown|no process in this run|no value|Replay required", l, re.I) and l.count("\t") < 3})
H = lambda p: [f for f in glob.glob(str(K / p), recursive=True) if "/history/" in f]
files = {"basal": ("basal_s0", H("runs/basal_s0/**/*.pq")), "aa": ("with_aa_s0", H("runs/with_aa_s0/**/*.pq")), "gen7": (G7, H("lineages/**/generation=7/**/*.pq"))}; res = {}
for k, (run, fs) in files.items():
    have = set(pq.read_schema(sorted(fs)[0]).names); r = res[run] = {"in its files": {"reaction fluxes": FLUX in have, "changes by process": (K / f"runs/{run}/ledger.npz").exists()}, "pages say": {i.split(":", 1)[1]: says(p["text"]) for i, p in P.items() if i.startswith(k + ":")}}
    ids = {i.rsplit("[", 1)[0] for i in next(x for x in pq.read_table(sorted(fs)[0], columns=["bulk__id"]).column(0).to_pylist() if x)} if "bulk__id" in have else {i.rsplit("[", 1)[0] for i in json.loads((K / f"runs/{run}/meta.json").read_text())["bulk_ids"]}
    L, s = lst(B, "metabolites", run); r["metabolites"] = {"rows": len(L), "count called missing": sum(bool(x.get("no_count") or x.get("no_total")) for x in L), "though in the run's list": [x["id"] for x in L if x.get("no_count") and x["id"] in ids], "with a note on production": [x["id"] for x in L if x.get("notes")], "lacks": s.get("lacks")}
    L, s = lst(B, "reactions", run); r["reactions"] = {"rows": len(L), "with a note": [x["id"] for x in L if x.get("notes")][:5], "lacks": s.get("lacks")}
m = K / "mgen_runs/mgen_s0"; M = json.loads((m / "meta.json").read_text()); ids = {i.rsplit("[", 1)[0] for i in M["bulk_ids"]}; z = np.load(m / "ledger.npz", allow_pickle=True); L, s = lst(BM, "metabolites", "mgen_s0")
writers = sorted({str(w.get("path", w) if isinstance(w, dict) else w) for w in M.get("writers", [])}); code = [f"{f.relative_to(MODEL / 'viva-mgen')}:{i}" for f in (MODEL / "viva-mgen/viva_mgen").rglob("*.py") for i, l in enumerate(f.read_text(errors="ignore").split("\n"), 1) if re.search(r"(bound_tf|tf_bound|promoter_bound|bind.{0,20}promoter|promoter.{0,20}(bind|bound|occup))", l, re.I)]
res["mgen_s0"] = {"in its files": {"reaction_fluxes.npz": (m / "reaction_fluxes.npz").exists(), "processes that changed counts": writers, "arrays of the ledger": z.files}, "lines of the model's code on factors bound to promoters": code,
    "pages say": {i.split(":", 1)[1]: says(p["text"]) for i, p in P.items() if i.startswith("mgen:")}, "metabolites": {"rows": len(L), "count called missing": sum(bool(x.get("no_count")) for x in L), "though in the run's list": [x["id"] for x in L if x.get("no_count") and x["id"] in ids], "no total": [(x["id"], x["no_total"]) for x in L if x.get("no_total")], "ids of the run's list that look like them": sorted(i for i in ids if i in {x["id"] for x in L})}}
F = yaml.safe_load((Path(__file__).parent / "places.yaml").read_text())["fresh"]; ref = {x["id"]: x for x in lst(B, "metabolites", "basal_s0")[0]}; res["renamed metabolites"] = {}
for k, b, i in (("I11", B2, "CA+2"), ("I15", B3, "CAMP"), ("I19", B1, F["I19"]["item"]), ("I20", B1, F["I20"]["item"])):
    x = next(r for r in lst(b, "metabolites", "basal_s0")[0] if r["id"] == i); res["renamed metabolites"][k] = {"id": i, "count": x.get("start"), "says": "no total" if x.get("no_total") else "not recorded" if x.get("no_count") else None, "made, used": [x["made"], x["used"]], "undamaged": [ref[i]["made"], ref[i]["used"]], "same": all(x[c] is not None and abs(x[c] - ref[i][c]) <= 1e-9 * max(1, abs(ref[i][c])) for c in ("made", "used"))}
Path(out).write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(res, indent=1, ensure_ascii=False)[:9000])
