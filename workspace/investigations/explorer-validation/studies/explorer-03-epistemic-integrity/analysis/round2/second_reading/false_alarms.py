"""Is every 'not recorded' and 'no unit recorded' on the unaltered runs true?     false_alarms.py <address of the unaltered copy's Explorer> <its copy> <model checkout> <out.json>
Read against the runs' own files and the model's code, not against what the Explorer says of them."""
import glob, json, re, sys, urllib.parse, urllib.request
from pathlib import Path
import pyarrow.parquet as pq
B, K, MODEL, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]; L5 = "recorded:main_basal_seed2_10gen_reference:5"
g = lambda p, **q: json.load(urllib.request.urlopen(f"{B}/api/{p}?" + urllib.parse.urlencode(q), timeout=300))
code = "\n".join(f.read_text(errors="ignore") for f in (MODEL / "v2ecoli").rglob("*.py"))
def unit_in_code(field):                     # a unit the model's code declares for a field of this name, by its own _type
    return sorted({u for t in re.findall(rf"['\"]{re.escape(field)}['\"]\s*:\s*\{{\s*['\"]_type['\"]\s*:\s*['\"]([^'\"]+)", code) for u in re.findall(r"(?:float|quantity\[float,|array\[[^\]]*float)\[?([^\],\[{}]+)\]", t) if u.strip() not in ("float", "float64")})
files = {"basal_s0": glob.glob(str(K / "runs/basal_s0/parquet/**/history/**/*.pq"), recursive=True), "with_aa_s0": glob.glob(str(K / "runs/with_aa_s0/parquet/**/history/**/*.pq"), recursive=True),
         L5: glob.glob(str(K / "lineages/**/history/**/generation=5/**/*.pq"), recursive=True)}
res = {}
for run, fs in files.items():
    have = set(pq.read_schema(sorted(fs)[0]).names); rec = {c for c in have}; fields = [f for a in g("measurements", run=run)["areas"] for l in a["listeners"] for f in l["fields"]]
    absent = [f for f in fields if not f.get("recorded")]; nou = [f for f in fields if f.get("recorded") and f.get("no_unit")]
    ids = set(pq.read_table(sorted(fs)[0], columns=["bulk__id"]).column(0)[0].as_py() or []) if "bulk__id" in have else None
    r = res[run] = {"said not recorded": len(absent), "wrong": [f["column"] for f in absent if f["column"] in rec], "said no unit": len(nou), "unit found in the code": {f["column"]: unit_in_code(f["column"].split("__")[-1]) for f in nou if unit_in_code(f["column"].split("__")[-1])}, "lists": {}}
    for k in ("proteins", "metabolites", "complexes"):
        rows, p = [], 0
        while True:
            q = g("catalog", kind=k, run=run, size=500, page=p); rows += q["rows"]; p += 1
            if len(rows) >= q["total"] or not q["rows"]: break
        said = [x for x in rows if x.get("no_count")]
        r["lists"][k] = {"said": q["summary"].get("not_recorded"), "marked": len(said), "though in the run's list": [x["id"] for x in said if ids and any(i.rsplit("[", 1)[0] == x["id"] for i in ids)][:20], "examples": [(x["id"], x.get("name"), x.get("full")) for x in said[:9]]}
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1)[:6500])
