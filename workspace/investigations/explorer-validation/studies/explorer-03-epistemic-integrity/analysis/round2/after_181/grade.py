"""Grade what was read after #181.     grade.py <working folder>     writes after_181.json. A quoted text that is not on its saved page stops the grading.
Also: the spot check against each place's last page, the checks made beside the places, and the result by each place's latest reading."""
import json, sys, yaml
from pathlib import Path
W, S = Path(sys.argv[1]), Path(__file__).resolve().parent; Y = lambda p: yaml.safe_load((S / p).read_text()); R, P = Y("readings.yaml"), Y("places.yaml"); R2, R3 = Y("../second_reading/readings.yaml"), Y("../after_180/readings.yaml")
old = {k: r for k, r in {**R2, **R3}.items() if not r.get("not_counted")}; J = lambda p: json.loads((S / p).read_text())
pages = lambda f: {r["id"]: r for r in json.loads(f.read_text())}; full = lambda p: p["text"] + "\n" + "\n".join(z[1] for z in p["titles"]) + "\n" + str(p.get("pointed"))
now = lambda p: pages(W / "after181/pages" / f"{p.split('/')[0]}.json")[p.split("/")[1]]
plan = {x for v in Y("../plan.yaml")["after_181"]["again"].values() if isinstance(v, list) for x in v}
if set(R) != plan | set(P["fresh"]): sys.exit(f"places without a reading, or the other way round: {sorted(set(R) ^ (plan | set(P['fresh'])))}")
missing = [(k, q) for k, r in R.items() for q in ("says", "value") if r[q] and r[q] not in full(now(r["page"]))] + [(k, r["also"][0]) for k, r in R.items() if r.get("also") and r["also"][1] not in full(now(r["also"][0]))]
if "output modified" in full(pages(W / "after181/pages/edited181_before.json")["E17"]): missing.append(("E17", "already refused before it was edited"))
if missing: sys.exit(f"not as quoted: {missing}")
FA, NN = J("false_alarms.json"), J("new_numbers.json"); twice = {k: FA["renamed metabolites"][k]["same"] for k in ("I11", "I15", "I19", "I20")}
skip = lambda l: l.startswith(("Loading", "t = ", "domain")) or l.replace(" ", "").replace("/", "").isdigit(); lines = lambda p: {l.strip() for l in p["text"].split("\n") if not skip(l.strip())}
spot = {}
for k in P["spot_check"]:
    p = old[k]["page"]; f = f"{p.split('/')[0]}.json"; src = next(d for d in (W / "after180/pages", W / "pages") if (d / f).exists() and p.split("/")[1] in pages(d / f)); a, b = pages(src / f)[p.split("/")[1]], now(p)
    spot[k] = {"same statement": old[k]["says"] in full(b), "compared with": src.parent.name, "lines gone": sorted(lines(a) - lines(b)), "lines new": sorted(lines(b) - lines(a))}
bad = lambda d, q: [k for k, r in d.items() if (r["value"] if q == "value" else not r["says"])]; grp = lambda ks: {"places": len(ks), "gave a value": [k for k in ks if R[k]["value"]], "not stated": [k for k in ks if not R[k]["says"]]}
last = {**old, **R}; E = [k for k in last if k[0] == "E"]; side = {k: full(now(f"side/{k}")) for k in ("reactions", "metabolites")}; why = "in another unit, so they are not set side by side"
out = {"explorer_commit": "3329657", "read again": grp(sorted(plan)), "fresh": grp(sorted(P["fresh"])), "count missing, production and consumption as undamaged": twice, "edited runs refused": [k for k in R if R[k].get("refused")],
  "beside the limits": {"new numbers": {"means shown and equal to the file": NN["shown"] - len(NN["means that differ"]), "of": NN["reactions in the file"], "metabolites equal to the network's own sums": NN["same"], "of metabolites": NN["metabolites"]},
     "two runs side by side": {k: {"says why the fluxes are not paired": why in t} for k, t in side.items()}},
  "spot check": spot, "by each place's latest reading": {"places": len(last), "read on 3329657": len(R), "spot-checked on 3329657": len(spot), "no-value-from-a-defect": {"limit": 0, "found": len(bad(last, "value"))},
     "defect-is-stated": {"limit": "100%", "stated": len(last) - len(bad(last, "says")), "of": len(last), "not stated": bad(last, "says")}, "edited-run-refused": {"limit": "100%", "refused": sum(bool(last[k].get("refused")) for k in E), "of": len(E)}}}
(S / "after_181.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(out, indent=1, ensure_ascii=False))
