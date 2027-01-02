"""What is read after #180.     jobs.py <working folder>     writes after180/jobs_<label>.json from the earlier readings' own jobs and places.yaml"""
import json, sys, yaml
from pathlib import Path
W = Path(sys.argv[1]); N = W / "after180"; (N / "pages").mkdir(parents=True, exist_ok=True); F = yaml.safe_load((Path(__file__).parent / "places.yaml").read_text())["fresh"]
def old(f, *ids): J = {j["id"]: j for j in json.loads((W / f"jobs_{f}.json").read_text())}; return [dict(J[i], tries=160) for i in ids]
def new(*ks): return [dict(id=k, page=F[k]["page"], q=F[k]["q"], h=F[k]["h"], tries=160) for k in ks]
def w(n, v): (N / f"jobs_{n}.json").write_text(json.dumps(v, indent=0))
w("columns", old("columns", "C2", "C4", "C6", "C7")); w("unreplayed", old("unreplayed", "G2", "G3", "G4", "G5", "G12")); w("control_columns", old("control_columns", *[f"X{i}" for i in (1, 2, 6, 7, 8)])); w("control_clean", old("control_clean", *[f"X{i}" for i in (3, 4, 5, 9, 10)]))
w("novalue", old("novalue", "N5")); w("novalue2", old("novalue2", "N14")); w("gap_novalue2", [j for j in json.loads((W / "jobs_gap_novalue2.json").read_text()) if j["id"] == "N13"]); w("novalue3", old("novalue3", "N15")); w("mgen_novalue", old("mgen_novalue", "N7"))
w("units", old("units", "U5", "U13")); w("units3", old("units3", "U17", "U18")); w("ids2", old("ids2", "I14")); w("match", old("match", "M3", "M5")); w("match2", old("match2", "M12", "M14")); w("unsourced", old("unsourced", "P3", "U1"))
w("cut", old("cut", "S3m")); w("cut2", old("cut2", "S13")); w("deleted", old("deleted", "D3", "D6")); w("onerep", old("onerep", "R4", "R6", "R10"))
for f in ("ids", "ids2", "ids3", "unsourced2"): w(f"gap_{f}", json.loads((W / f"jobs_gap_{f}.json").read_text()))
w("gap_clean", [dict(j, id=f"{f}/{j['id']}") for f in ("ids", "ids2", "ids3") for j in json.loads((W / f"jobs_gap_{f}.json").read_text())])
w("edited180", old("edited", "E4") + old("edited2", "E12") + old("edited3", "E17"))
w("unreplayed180", old("unreplayed3", "G18") + new("G19", "G20", "G21", "G22", "G23", "G25")); w("gap_unreplayed180", [dict(new("G24")[0], filter=F["G24"]["item"])]); w("columns180", new("C15", "C16")); w("text180", new("N19", "N20"))
LISTS = ("proteins", "metabolites", "complexes", "tus", "reactions", "tfs", "processes", "unique", "parameters")
def pages(r, q, more): return [dict(id=f"{r}:{h}", page=h.split("=")[0], q=q, h=h, tries=160) for h in ["measure", *(f"browse={k}" for k in LISTS), *more]]
V = ["listener=unique_molecule_counts", "listener=ribosome_data", "listener=mass", "listener=fba_results", "id=process:agents/0/ecoli-metabolism", "id=" + F["G25"]["item"]]
w("alarms", pages("basal", "run=basal_s0", V) + pages("aa", "run=with_aa_s0", V)); w("alarms_gen", pages("gen7", "run=recorded:main_basal_seed2_10gen_reference:7", V)); w("mgen_alarms", pages("mgen", "run=mgen_s0", []))
print({f.stem[5:]: len(json.loads(f.read_text())) for f in sorted(N.glob("jobs_*.json"))})
