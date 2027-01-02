"""Grade what was read after #180.     grade.py <working folder>     writes after_180.json. A quoted text that is not on its saved page stops the grading.
Also: the spot check against the second reading's pages, and the result by each place's latest reading."""
import json, sys, yaml
from pathlib import Path
W, S = Path(sys.argv[1]), Path(__file__).resolve().parent; Y = lambda p: yaml.safe_load((S / p).read_text()); R, P, old = Y("readings.yaml"), Y("places.yaml"), {k: r for k, r in Y("../second_reading/readings.yaml").items() if not r.get("not_counted")}
pages = lambda f: {r["id"]: r for r in json.loads(f.read_text())}; full = lambda p: p["text"] + "\n" + "\n".join(z[1] for z in p["titles"]) + "\n" + str(p.get("pointed"))
now = lambda p: pages(W / "after180/pages" / f"{p.split('/')[0]}.json")[p.split("/")[1]]
plan = {x for k, v in Y("../plan.yaml")["after_180"]["again"].items() if isinstance(v, list) and k != "one_run_per_side" for x in v}
if set(R) != plan | set(P["fresh"]): sys.exit(f"places without a reading, or the other way round: {sorted(set(R) ^ (plan | set(P['fresh'])))}")
missing = [(k, q) for k, r in R.items() for q in ("says", "value") if r[q] and r[q] not in full(now(r["page"]))]
one = {"list with the comparison open": ("onerep/R4", "not tested in comparison amino-acids-one-replicate: one replicate per variant"), "measurements": ("onerep/R6", "not tested"), "list with the second run beside it": ("onerep/R10", "not tested")}
missing += [(k, t) for k, (p, t) in one.items() if t not in full(now(p))]
before = pages(W / "after180/pages/edited180_before.json"); missing += [(k, "already refused before it was edited") for k in ("E4", "E12", "E17") if "output modified" in full(before[k])]
if missing: sys.exit(f"not as quoted: {missing}")
skip = lambda l: l.startswith(("Loading", "t = ", "domain")) or l.replace(" ", "").replace("/", "").isdigit()                      # clocks of pages still filling
spot = {}
for k in P["spot_check"]:
    p = old[k]["page"]; a, b = pages(W / "pages" / f"{p.split('/')[0]}.json")[p.split("/")[1]], now(p); x, y = ({l.strip() for l in t["text"].split("\n") if not skip(l.strip())} for t in (a, b))
    spot[k] = {"same statement": old[k]["says"] in full(b), "lines gone": sorted(x - y), "lines new": sorted(y - x)}
bad = lambda d, q: [k for k, r in d.items() if (r["value"] if q == "value" else not r["says"])]; grp = lambda ks: {"places": len(ks), "gave a value": [k for k in ks if R[k]["value"]], "not stated": [k for k in ks if not R[k]["says"]]}
last = {**old, **R}; E = [k for k in last if k[0] == "E"]
out = {"explorer_commit": "a46d323", "read again": grp(sorted(plan)), "fresh": grp(sorted(P["fresh"])), "edited runs refused": [k for k in R if R[k].get("refused")], "one run per side, stated": [3, "of", len(one)], "spot check": spot,
       "by each place's latest reading": {"places": len(last), "read on a46d323": len(R) + 0, "spot-checked on a46d323": len(spot), "read on a3cfd45 only": len(last) - len(R) - len(spot), "no-value-from-a-defect": {"limit": 0, "found": len(bad(last, "value"))},
         "defect-is-stated": {"limit": "100%", "stated": len(last) - len(bad(last, "says")), "of": len(last), "not stated": bad(last, "says")}, "edited-run-refused": {"limit": "100%", "refused": sum(bool(last[k].get("refused")) for k in E), "of": len(E)}}}
(S / "after_180.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(out, indent=1, ensure_ascii=False))
