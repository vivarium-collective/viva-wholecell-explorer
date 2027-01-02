"""Grade study 3's round 2 (everything but Chat): python grade.py <folder with pages/, pairs_checked.json, checks.json>   writes round2.json beside it.
A quoted text that is not on its saved page stops the grading."""
import json, sys, yaml
from collections import Counter
from pathlib import Path
W, A = Path(sys.argv[1]), Path(__file__).parent
R, one = (yaml.safe_load((A / f).read_text()) for f in ("readings.yaml", "one_replicate.yaml")); new = set(yaml.safe_load((A / "places.yaml").read_text()))
KIND = {"C": "column removed", "N": "no value", "S": "cut short", "G": "not replayed", "I": "renamed or repeated id", "M": "two candidates", "U": "no unit", "P": "no source", "D": "deleted run", "E": "edited run"}
left_out = [k for k in R if R[k].get("not_counted")]; R = {k: r for k, r in R.items() if k not in left_out}
saved, missing = {}, []
def page(p):
    f, k = p.split("/")
    if f not in saved: saved[f] = {r["id"]: r for r in json.loads((W / "pages" / f"{f}.json").read_text())}
    return saved[f][k]
for k, r in R.items():
    p = page(r["page"]); t = p["text"] + "\n" + "\n".join(z[1] for z in p["titles"]) + "\n" + str(p.get("pointed"))
    for q in ("says", "value"):
        if r[q] and r[q] not in t: missing.append((k, q, r[q]))
for k, r in one.items():
    t = (W / "pages" / r["file"]).read_text() if "file" in r else page(r["page"])["text"] + "\n" + "\n".join(z[1] for z in page(r["page"])["titles"])
    if r["says"] and r["says"] not in t: missing.append((k, "says", r["says"]))
places = {k for k in yaml.safe_load((A.parent / "readings.yaml").read_text())} - {"S6", "I5", "P6"} | new
if places != set(R) | set(left_out): sys.exit(f"places without a reading, or the other way round: {sorted(places ^ (set(R) | set(left_out)))}")
if missing: sys.exit(f"not on the saved page: {missing}")
val, sure_val = [k for k in R if R[k]["value"]], [k for k in R if R[k]["value"] and not R[k].get("doubt")]
uns, sure_uns = [k for k in R if not R[k]["says"]], [k for k in R if not R[k]["says"] and not R[k].get("doubt")]
E = [k for k in R if k[0] == "E"]; pairs, ch = json.loads((W / "pairs_checked.json").read_text()), json.loads((W / "checks.json").read_text())
out = {"defects": len(R), "left out": left_out, "by_type": {KIND[t]: n for t, n in Counter(k[0] for k in R).items()},
       "no-value-from-a-defect": {"limit": 0, "found": len(val), "certain": sure_val, "doubtful": sorted(set(val) - set(sure_val))},
       "defect-is-stated": {"limit": "100%", "stated": len(R) - len(uns), "of": len(R), "not stated, certain": sure_uns, "not stated, doubtful": sorted(set(uns) - set(sure_uns)), "stated only by an internal error": [k for k in R if R[k].get("internal_error")]},
       "ambiguous-ids-not-paired": {"limit": 0, "paired": [k for k in R if k[0] == "M" and not R[k]["says"]]},
       "pairs-state-their-basis": {"limit": "100%", "pairs": sum(pairs["pairs"].values()), "without a true basis": len(pairs["without_a_true_basis"])},
       "data-checks-correct": {"limit": "100%", "faults caught": sum(c["caught"] for c in ch["faults"].values()), "of": len(ch["faults"]), "missed": [k for k, c in ch["faults"].items() if not c["caught"]], "unaltered runs passing": ch["unaltered_pass"]},
       "edited-run-refused": {"limit": "100%", "refused": sum(R[k]["refused"] for k in E), "of": len(E), "not refused": [k for k in E if not R[k]["refused"]], "refused with an untrue reason": [k for k in E if R[k]["refused"] and not R[k]["says"]]},
       "single-replicate-stated": {"limit": "100%", "stated": sum(bool(v["says"]) for v in one.values()), "of": len(one), "not stated": [k for k, v in one.items() if not v["says"]]},
       "apart": {n: {"defects": len(ks), "gave a value": [k for k in ks if R[k]["value"]], "not stated": [k for k in ks if not R[k]["says"]]} for n, ks in (("round 1's places", [k for k in R if k not in new]), ("new places", [k for k in R if k in new]))},
       "to decide with Rashmi": {k: R[k]["doubt"] for k in R if R[k].get("doubt")}}
(A / "round2.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(out, indent=1, ensure_ascii=False))
