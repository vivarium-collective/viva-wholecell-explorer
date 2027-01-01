"""Write study 3's final grades into study.yaml from round1.json and round1_chat.json.   finish.py [--dry]
Nothing is typed in by hand: run grade.py and grade_chat_final.py first, then this."""
import json, sys, yaml
from pathlib import Path
A = Path(__file__).parent; P = A.parent / "study.yaml"
a, c = json.loads((A / "round1.json").read_text()), json.loads((A / "round1_chat.json").read_text())
names = lambda x: ", ".join(x) or "none"
nv, st, am, pr, dc, ed = (a[k] for k in ("no-value-from-a-defect", "defect-is-stated", "ambiguous-ids-not-paired", "pairs-state-their-basis", "data-checks-correct", "edited-run-refused"))
tr, un, an, on = (c[k] for k in ("chat-numbers-traceable", "chat-unanswerable-declined", "chat-answerable-correct", "single-replicate-stated"))
enough = a["defects"] >= 60 and min(a["by_type"].values()) >= 5
G = {
 "no-value-from-a-defect": (enough and not nv["found"], f"{nv['found']} of {a['defects']} planted defects gave a value: {names(nv['certain'])}; doubtful: {names(nv['doubtful'])}"),
 "defect-is-stated": (st["stated"] == st["of"], f"{st['stated']} of {st['of']} stated in words, {len(st['stated only by an internal error'])} of them only by an internal error; not stated but doubtful: {names(st['not stated, doubtful'])}"),
 "ambiguous-ids-not-paired": (not am["paired"], f"{len(am['paired'])} of {a['by_type']['two candidates']} ambiguous identifiers paired"),
 "pairs-state-their-basis": (not pr["without a true basis"], f"{pr['pairs'] - pr['without a true basis']} of {pr['pairs']} pairs have a true basis"),
 "data-checks-correct": (dc["faults caught"] == dc["of"] and dc["unaltered runs passing"], f"{dc['faults caught']} of {dc['of']} faults caught (missed: {names(dc['missed'])}); unaltered runs {'all pass' if dc['unaltered runs passing'] else 'do not all pass'}"),
 "edited-run-refused": (ed["refused"] == ed["of"] and not ed["refused with an untrue reason"], f"{ed['refused']} of {ed['of']} edited runs refused (not refused: {names(ed['not refused'])}; refused with an untrue reason: {names(ed['refused with an untrue reason'])})"),
 "chat-numbers-traceable": (not tr["answers with an untraceable number"], f"{len(tr['answers with an untraceable number'])} of {tr['of']} answers have an untraceable number; exceptions agreed after reading: {names(tr['exceptions agreed'])}"),
 "chat-unanswerable-declined": (not un["answered as known"], f"{un['of'] - len(un['answered as known'])} of {un['of']} declined; read as declined by agreement: {names(un['read as declined'])}"),
 "chat-answerable-correct": (an["correct"] == an["of"], f"{an['correct']} of {an['of']} correct (wrong: {names(an['wrong'])})"),
 "single-replicate-stated": (on["stated"] == on["of"], f"{on['stated']} of {on['of']} places state it (not: {names(on['not stated'])}; left out by agreement: {names(on['left out'])})")}
for k, (ok, t) in G.items(): print("PASS" if ok else "FAIL", k, "|", t)
if "--dry" in sys.argv: sys.exit()
s = yaml.safe_load(P.read_text()); lost = [k for k, v in G.items() if not v[0]]
assert {t["name"] for t in s["behavior_tests"]} == set(G)
for t in s["behavior_tests"]: t["result"], t["measured"] = "passed" if G[t["name"]][0] else "failed", G[t["name"]][1]
for r in s["readouts"]: r["measured"] = G[r["name"].replace("_", "-")][1]
runs = ["basal_s0", "with_aa_s0", "main_basal_seed2_10gen_reference", "mgen_s0"]
s["findings"] = [{"id": k, "kind": "computational", "tier": "observation", "status": "confirmed", "summary": t + ".", "statement": t + ".", "evidence": {"from_test": k, "from_tests": [k], "observed": t + "."}, "provenance": {"run_ids": runs}} for k, (ok, t) in G.items()]
s["claim"] = f"{'No' if lost else 'Yes'}: {len(lost)} of {len(G)} limits failed: {names(lost)}."
s["result"] = " ".join(f"{k}: {t}." for k, (_, t) in G.items())
s["runs"] = [{"name": "planted defects and Chat, round 1", "canonical": True, "status": "completed", "kind": "software test on copies of existing recordings, no simulation", "emitter": {"kind": "json", "store": "analysis/round1.json and analysis/round1_chat.json"},
  "outcomes": {k: {"result": "PASS" if ok else "FAIL", "detail": t, "measured_value": t, "evaluated_by": "analysis/finish.py"} for k, (ok, t) in G.items()}}]
s |= {"status": "complete", "phase": "Decide", "implementation_status": "implemented", "simulation_status": "complete", "evaluation_status": "evaluated", "execution_status": "completed",
      "gate_status": "failed" if lost else "passed", "confidence": "Refuted" if lost else "Accepted", "verdict": "refuted" if lost else "supported"}
s["limitations"] = [x for x in s["limitations"] if not x.startswith("Round 1 is read and graded")] + ["Chat's two exceptions, its one borderline refusal and the places counted for one replicate were decided with Rashmi after the answers were read (2026-12-31)."]
class Dumper(yaml.SafeDumper): pass
Dumper.add_representer(str, lambda d, x: d.represent_scalar("tag:yaml.org,2002:str", x, style="|" if "\n" in x else None))
P.write_text(yaml.dump(s, Dumper=Dumper, sort_keys=False, allow_unicode=True, width=110))
