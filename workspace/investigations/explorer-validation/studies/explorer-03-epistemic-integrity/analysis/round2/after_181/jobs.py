"""What is read after #181.     jobs.py <working folder>     writes after181/jobs_<label>.json: each old place as it was read last, and the new ones of places.yaml"""
import json, sys, yaml
from pathlib import Path
W, HERE = Path(sys.argv[1]), Path(__file__).parent; N = W / "after181"; (N / "pages").mkdir(parents=True, exist_ok=True); Y = lambda p: yaml.safe_load((HERE / p).read_text()); P = Y("places.yaml"); F = P["fresh"]
last = {**Y("../second_reading/readings.yaml"), **Y("../after_180/readings.yaml")}; again = [x for v in Y("../plan.yaml")["after_181"]["again"].values() if isinstance(v, list) for x in v]
out = {}
def add(label, job): L = out.setdefault(label, []); (job["id"] in [j["id"] for j in L]) or L.append(dict(job, tries=160))
def job(label, i):
    for f in (W / "after180" / f"jobs_{label}.json", W / f"jobs_{label}.json"):
        for j in json.loads(f.read_text()) if f.exists() else []:
            if j["id"] == i: return j
    raise SystemExit(f"no job for {label}/{i}")
for k in again + P["spot_check"]:
    label, i = last[k]["page"].split("/"); add("edited181" if k == "E17" else label, job(label, i))
for label, i in (("columns", "C5b"), ("unreplayed", "G4b")): add(label, job(label, i))          # graded on the metabolism map and the network; the reaction's own page is read beside them
for i in ("G2", "G3", "G4", "G5"): add("unreplayed", job("unreplayed", i))                        # what the planted errors are compared with
for i in ("C2", "C4", "C6", "C7"): add("columns", job("columns", i))
out["control_columns"], out["control_clean"] = [json.loads((W / "after180" / f"jobs_{f}.json").read_text()) for f in ("control_columns", "control_clean")]
filt = lambda w: [f"(()=>{{const e=document.getElementById('b-q');e.value={json.dumps(w)};e.dispatchEvent(new Event('input',{{bubbles:true}}));return e.value}})()"]
new = lambda k: dict(id=k, page=F[k]["page"], q=F[k]["q"], h=F[k]["h"]); S = "run=basal_s0&vsmodel=viva-mgen%40main&vsrun=mgen_s0"
for k in ("I19", "I20"): add("gap_ids181", dict(new(k), filter=F[k]["item"]))
add("mgen_rates", new("N21")); add("mgen_rates", dict(new("N22"), do=filt(F["N22"]["item"]), after=4000)); add("mgen_nofile", new("C17"))
for k in ("reactions", "metabolites"): add("side", dict(id=k, page="browse", q=S, h=f"browse={k}"))
G = "run=recorded:main_basal_seed2_10gen_reference:7"
for lab, r, q, tf, rx in (("alarms", "basal", "run=basal_s0", "CPLX-125", "PGLUCISOM-RXN"), ("alarms", "aa", "run=with_aa_s0", "CPLX-125", "PGLUCISOM-RXN"), ("alarms", "gen7", G, "CPLX-125", "PGLUCISOM-RXN"), ("mgen_alarms", "mgen", "run=mgen_s0", "MG_127_MONOMER", F["N21"]["item"])):
    for h in ("browse=metabolites", "browse=reactions", "browse=tfs", f"id=reaction:{rx}", f"id={tf}"): add(lab, dict(id=f"{r}:{h.replace('/', '_')}", page=h.split("=")[0], q=q, h=h))
for l, v in out.items(): (N / f"jobs_{l}.json").write_text(json.dumps(v, indent=0))
print({l: [j["id"] for j in v] for l, v in out.items()})
