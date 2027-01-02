"""After #180: is every 'not recorded', 'no total', 'no unit recorded' and every text on the unaltered runs true?
    false_alarms.py <address, v2ecoli> <address, viva-mgen> <the unaltered copy> <model folder> <out.json>
Read against the runs' own files and the model's code, not against what the Explorer says of them."""
import glob, json, re, sys, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pyarrow.parquet as pq
B, BM, K, MODEL, out = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5]; LN = "recorded:main_basal_seed2_10gen_reference:"
def g(b, p, **q): return json.load(urllib.request.urlopen(f"{b}/api/{p}?" + urllib.parse.urlencode(q), timeout=300))
def unit_in_code(field, code): return sorted({u for t in re.findall(rf"['\"]{re.escape(field)}['\"]\s*:\s*\{{\s*['\"]_type['\"]\s*:\s*['\"]([^'\"]+)", code) for u in re.findall(r"(?:float|quantity\[float,|array\[[^\]]*float)\[?([^\],\[{}]+)\]", t) if u.strip() not in ("float", "float64")})
def lists(b, run):
    res = {}
    for k in ("proteins", "metabolites", "complexes", "tus", "reactions", "tfs", "processes", "unique"):
        try: d = g(b, "catalog", kind=k, run=run, size=500, page=0)
        except Exception as e: res[k] = (None, str(e)[:100]); continue
        n = -(-d["total"] // 500)
        with ThreadPoolExecutor(4) as ex: rows = d["rows"] + [r for x in ex.map(lambda p: g(b, "catalog", kind=k, run=run, size=500, page=p)["rows"], range(1, n)) for r in x]
        res[k] = (rows, d["summary"])
    return res
def fields(b, run): return [f for a in g(b, "measurements", run=run)["areas"] for l in a["listeners"] for f in l["fields"]]
code = "\n".join(f.read_text(errors="ignore") for f in (MODEL / "v2ecoli/v2ecoli").rglob("*.py")); res = {}
H = lambda p: [f for f in glob.glob(str(K / p), recursive=True) if "/history/" in f]
files = {"basal_s0": H("runs/basal_s0/**/*.pq"), "with_aa_s0": H("runs/with_aa_s0/**/*.pq"), **{f"{LN}{n}": H(f"lineages/**/generation={n}/**/*.pq") for n in (7, 9, 10)}}
for run, fs in files.items():
    fs = sorted(fs); have = set(pq.read_schema(fs[0]).names); F = fields(B, run); absent = [f for f in F if not f.get("recorded")]; nou = [f for f in F if f.get("recorded") and f.get("no_unit")]; text = [f for f in F if f.get("text")]
    ids = {i.rsplit("[", 1)[0] for i in (next((x for x in pq.read_table(fs[0], columns=["bulk__id"]).column(0).to_pylist() if x), []) if "bulk__id" in have else json.loads((K / f"runs/{run}/meta.json").read_text())["bulk_ids"])}
    in_file = {f["column"]: sorted({x for p in fs for x in pq.read_table(p, columns=[f["column"]]).column(0).to_pylist() if x}) for f in text}
    r = res[run] = {"fields": len(F), "said not recorded": len(absent), "though in the file": [f["column"] for f in absent if f["column"] in have], "said no unit": len(nou), "unit found in the code": {f["column"]: u for f in nou if (u := unit_in_code(f["column"].split("__")[-1], code))},
                    "texts": {f["column"]: [f["first"], f["last"], in_file[f["column"]]] for f in text}, "texts not as in the file": [f["column"] for f in text if not {f["first"], f["last"]} <= set(in_file[f["column"]])], "lists": {}}
    for k, (rows, s) in lists(B, run).items():
        if rows is None: r["lists"][k] = {"error": s}; continue
        no, part = [x for x in rows if x.get("no_count")], [x for x in rows if x.get("no_total")]
        r["lists"][k] = {"rows": len(rows), "says": {x: s.get(x) for x in ("not_recorded", "no_total", "lacks", "lacks_changes", "rate_error") if s.get(x)}, "marked not recorded": len(no), "though in the run's list": [x["id"] for x in no if x["id"] in ids],
                         "marked no total": len(part), "no copy of it in the run's list": [x["id"] for x in part if x["id"] not in ids], "places named": sorted({p.strip() for x in part for p in x["no_total"].split(",")})}
    r["kept of what the lists need"] = {c: c in have for c in ("listeners__fba_results__reaction_fluxes", "listeners__rnap_data__rna_init_event", "listeners__rna_synth_prob__actual_rna_synth_prob")} | {"changes by process (ledger.npz)": (K / f"runs/{run}/ledger.npz").exists()}
    r["unique molecules in the file"] = sorted(c for c in have if c.startswith(("unique", "active_replisome", "promoter")) or "unique_molecule_counts" in c)[:20]
z = np.load(K / "mgen_runs/mgen_s0/measurements.npz", allow_pickle=True); cols = {str(x) for x in z["columns"]}; F = fields(BM, "mgen_s0"); ids = {i.rsplit("[", 1)[0] for i in json.loads((K / "mgen_runs/mgen_s0/meta.json").read_text())["bulk_ids"]}
r = res["mgen_s0"] = {"fields": len(F), "said not recorded": [f["column"] for f in F if not f.get("recorded")], "though in the file": [f["column"] for f in F if not f.get("recorded") and f["column"] in cols], "said no unit": [f["column"] for f in F if f.get("recorded") and f.get("no_unit")], "lists": {}}
for k, (rows, s) in lists(BM, "mgen_s0").items():
    if rows is None: r["lists"][k] = {"error": s}; continue
    no, part = [x for x in rows if x.get("no_count")], [x for x in rows if x.get("no_total")]
    r["lists"][k] = {"rows": len(rows), "says": {x: s.get(x) for x in ("not_recorded", "no_total", "lacks", "lacks_changes", "rate_error") if s.get(x)}, "marked not recorded": len(no), "though in the run's list": [x["id"] for x in no if x["id"] in ids][:20], "marked no total": [(x["id"], x["no_total"]) for x in part][:10]}
Path(out).write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=None)[:9000])
