"""Grade what was read after #182.     grade.py <working folder>     writes after_182.json. A quoted text that is not on its saved page stops the grading."""
import json, sys, yaml
from pathlib import Path
W, S = Path(sys.argv[1]), Path(__file__).resolve().parent; Y = lambda p: yaml.safe_load((S / p).read_text()); P = lambda f: {r["id"]: r for r in json.loads((W / f"after182/pages/{f}.json").read_text())}
last = {k: r for k, r in {**Y("../second_reading/readings.yaml"), **Y("../after_180/readings.yaml"), **Y("../after_181/readings.yaml")}.items() if not r.get("not_counted")}
again = Y("../plan.yaml")["after_182"]["again"]; full = lambda p: p["text"] + "\n" + "\n".join(z[1] for z in p["titles"]); R = {}
for k in again:
    f, i = last[k]["page"].split("/"); t = full(P(f)[i]); R[k] = {"page": last[k]["page"], "says": last[k]["says"], "same statement": last[k]["says"] in t}
if bad := [k for k, r in R.items() if not r["same statement"]]: sys.exit(f"not as before, read by hand: {bad}")
T = {"reactions": ["Mean net flux"], "metabolites": ["FBA production", "FBA consumption"]}
def names(p, k, unit): l = next((x for x in p["text"].split("\n") if "so not set side by side (there:" in x), ""); return all(f"{n} ({unit})" in l for n in T[k])
side, mg = P("side"), P("side_mgen"); L = {f: json.loads((W / f"after182/lists_{f}.json").read_text()) for f in ("v2ecoli", "mgen")}
out = {"explorer_commit": Y("../plan.yaml")["after_182"]["explorer_commit"], "read again": R, "v2ecoli with viva-mgen beside it, names the columns": {k: names(side[k], k, "mmol/gDW/h") for k in T},
  "viva-mgen with v2ecoli beside it, one link opened": {"times": len(mg), "with the comparison": sum("matched in v2ecoli" in p["text"] for p in mg.values()), "names the columns": sum(names(p, i[:-1], "reactions/s" if i.startswith("r") else "molecules/s") for i, p in mg.items())},
  "other lists that speak of another unit": {f: [k for k, v in d.items() if v["said in another unit"] and k not in T] for f, d in L.items()}, "said though the units are the same": {f: [k for k, v in d.items() if v["said though the units are the same"]] for f, d in L.items()},
  "errors on a page": [i for f in ("match", "match2", "side", "side_mgen") for i, p in P(f).items() if p.get("error") or p["page_errors"]],
  "by each place's latest reading": {"places": len(last), "stated": sum(bool(r["says"]) for r in last.values()), "false values": sum(bool(r["value"]) for r in last.values()), "edited runs refused": [sum(bool(r.get("refused")) for k, r in last.items() if k[0] == "E"), "of", sum(k[0] == "E" for k in last)], "read on this version": len(R)}}
(S / "after_182.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(out, indent=1, ensure_ascii=False))
