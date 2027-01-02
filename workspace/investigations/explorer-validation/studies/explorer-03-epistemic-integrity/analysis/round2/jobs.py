"""What is read in round 2, copy by copy: round 1's places (its own addresses, kept in study3/jobs_*.json) and the new ones of places.yaml.
    jobs.py <folder of round 1> <folder of round 2>     writes jobs_<copy>.json"""
import json, sys, yaml
from pathlib import Path
O, N = Path(sys.argv[1]), Path(sys.argv[2]); NEW = yaml.safe_load((Path(__file__).parent / "places.yaml").read_text())
J = lambda f: json.loads((O / f"jobs_{f}.json").read_text())
def only(f, *ids): return [j for j in J(f) if j["id"] in ids]
slide = lambda i, v: f"(()=>{{const r=document.getElementById('{i}');if(!r)return 'no slider';r.value={v};r.dispatchEvent(new Event('input',{{bubbles:true}}));r.dispatchEvent(new Event('change',{{bubbles:true}}));return r.value}})()"
def new(k, **more): p = NEW[k]; return dict({"id": k, "page": p["page"], "q": p["q"], "h": p["h"]}, **more)
from urllib.parse import quote
def listed(k, word): p = NEW[k]; return {"id": k, "page": p["page"], "q": p["q"], "h": f"{p['h']}&q={quote(word)}"}      # a list, filtered to one item by its address
mid = lambda k: sum(NEW[k]["seconds"]) / 2
jobs = {
 "columns": J("columns") + [dict(j, id=j["id"] + "m") for j in J("columns2")], "columns2": [new(k) for k in ("C11", "C12", "C13", "C14")],
 "novalue": J("novalue") + [dict(j, id=j["id"] + "m") for j in J("novalue2")],
 "novalue2": [new("N11", point=[["Dry mass and what", mid("N11") / 2527]]), new("N12", point=[[NEW["N12"]["what"], mid("N12") / 2527]]), new("N13"), new("N14")],
 "mgen_novalue": J("mgen_novalue"),
 "cut": J("cut_all") + [dict(j, id=j["id"] + "m") for j in J("cut2")], "cut2": [new(k) for k in ("S11", "S12", "S13", "S14")],
 "unreplayed": J("unreplayed") + [dict(j, id=j["id"] + "m") for j in J("unreplayed2")] + [new(k) for k in ("G11", "G12", "G13", "G14")],
 "ids": J("ids") + [dict(j, id=j["id"] + "m") for j in J("ids2")],
 "ids2": [listed("I11", NEW["I11"]["item"]), dict(listed("I11", NEW["I11"]["given_to"]), id="I11b"), listed("I12", NEW["I12"]["item"]), new("I13"), new("I14")],
 "match": J("match"), "unsourced": J("unsourced"), "unsourced2": [listed("P11", NEW["P11"]["item"]), new("P12"), new("P13"), new("P14")],
 "units": J("units") + [new(k) for k in ("U11", "U12", "U13", "U14")], "mgen_units": J("mgen_units"),
 "deleted": J("deleted"), "deleted2": [new(k) for k in ("D11", "D12", "D13", "D14")],
 "edited": J("edited"), "edited2": [new(k) for k in ("E11", "E12", "E13", "E14")], "mgen_edited": J("mgen_edited"),
 "checks": J("checks"), "onerep": J("onerep") + [dict(j, id=j["id"] + "m") for j in J("onerep2")] + [dict(j, id=j["id"] + "n") for j in J("onerep3")]}
m = N / "copies/match2/damage.json"
if m.exists():
    _, pick, other = json.loads(m.read_text())[0]; V = "run=basal_s0&vsmodel=viva-mgen%40main"; kind = {"M11": "reactions", "M12": "complexes", "M13": "proteins", "M14": "tus"}
    jobs["match2"] = [dict(id=k, page="id", q=V, h=f"id={'reaction:' if t == 'reactions' else ''}{pick[t][0]}") for k, t in kind.items()] + [dict(id=k + "b", page="browse", q=V, h=f"browse={t}") for k, t in kind.items()]
for k, v in jobs.items(): (N / f"jobs_{k}.json").write_text(json.dumps(v, indent=0))
clean = [dict(j, id=f"{k}/{j['id']}") for k in ("columns", "columns2", "novalue", "novalue2", "cut", "cut2", "ids", "ids2", "unsourced", "unsourced2", "units", "deleted2") for j in jobs[k]]
(N / "jobs_clean.json").write_text(json.dumps(clean, indent=0)); (N / "jobs_mgen_clean.json").write_text(json.dumps(J("mgen_clean") + J("mgen_units"), indent=0)); print({k: len(v) for k, v in jobs.items()}, "unaltered", len(clean))
