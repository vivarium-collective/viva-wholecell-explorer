"""What is read for the fresh places, and the unaltered pages searched for false alarms.     jobs.py <working folder>     writes jobs_<copy>.json; the other jobs are the first reading's"""
import json, sys, yaml
from pathlib import Path
N, F = Path(sys.argv[1]), yaml.safe_load((Path(__file__).parent / "places.yaml").read_text())
def j(k, **more): p = F[k]; return dict(id=k, page=p["page"], q=p["q"], h=p["h"], tries=160, **more)
def chart(k, title, h=None): p = F[k]; return dict(id=k + "p", page=p["page"], q=p["q"], h=h or p["h"], chart=title, around=6)
def listed(k): p = F[k]; return dict(id=k + "f", page=p["page"], q=p["q"], h=p["h"], filter=p["item"])
w = lambda n, v: (N / f"jobs_{n}.json").write_text(json.dumps(v, indent=0))
g = lambda *ks: [j(k) for k in ks]
w("novalue3", g("N15", "N16", "N17", "N18")); w("gap_novalue3", [chart("N17", F["N17"]["what"]), chart("N18", F["N18"]["what"]), chart("N16", "Replication: oriC")])
w("ids3", g("I15", "I16", "I17", "I18")); w("gap_ids3", [listed("I15")]); w("units3", g("U15", "U16", "U17", "U18")); w("edited3", g("E15", "E16", "E17", "E18")); w("unreplayed3", g("G15", "G16", "G17", "G18"))
fresh = [dict(j(k), id=f"{c}/{k}") for c, ks in {"novalue3": "N15 N16 N17 N18", "ids3": "I15 I16 I17 I18", "units3": "U15 U16 U17 U18"}.items() for k in ks.split()]
w("clean3", fresh)
def page(i, h, q="run=basal_s0"): return dict(id=i, page=h.split("=")[0], q=q, h=h, tries=160)
LN = "run=recorded:main_basal_seed2_10gen_reference:5"; LISTS = ("proteins", "metabolites", "complexes", "tus", "reactions")
w("alarms", [page(f"{r}:{h}", h, q) for r, q in (("basal", "run=basal_s0"), ("aa", "run=with_aa_s0")) for h in ["cell", "measure", "player", "groups", "id=reaction:2.6.1.82-RXN", *(f"browse={k}" for k in LISTS)]]
  + [page(f"gen5:{h}", h, LN) for h in ("cell", "measure", "browse=proteins", "browse=metabolites")] + [page("gens:cell", "cell", LN + "&view=multigen")])
w("mgen_alarms", [page(f"mgen:{h}", h, "run=mgen_s0") for h in ["cell", "measure", "player", *(f"browse={k}" for k in LISTS)]])
