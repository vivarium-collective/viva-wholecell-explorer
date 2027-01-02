"""Carry study 3's result, both rounds, from study.yaml into investigation.yaml."""
import re, yaml
from pathlib import Path
S = Path(__file__).resolve().parents[2]; P = S.parent.parent / "investigation.yaml"; s, v = yaml.safe_load((S / "study.yaml").read_text()), yaml.safe_load(P.read_text())
assert s["gate_status"] == "passed", "written for a study that has passed"
m = {t["name"]: t["measured"] for t in s["behavior_tests"]}; one = next(r for r in s["runs"] if r["name"].endswith("round 1"))["outcomes"]; bad = [k for k, x in one.items() if x["result"] == "FAIL"]
seen = {r["name"].split(", version")[0]: r["outcomes"]["defect-is-stated"]["detail"].split(",")[0].split(" (")[0] for r in s["runs"] if "reading, version" in r["name"] and not r["canonical"]}; first, second = seen.values()
e, a = v["executive"], v["scientific_argument"]
e["verdict"] = re.sub(r" Study 3, round 1.*", "", e["verdict"]).replace("One of nine studies has passed: study 1. On version", "Two of nine studies have passed: studies 1 and 3. Study 1: on version") + \
  f" Study 3: up to version 8631d3e, {m['no-value-from-a-defect']}, and the pages said what was missing in {m['defect-is-stated'].split(' stated')[0]}; its first round, on 38e0519, failed {len(bad)} of {len(one)} limits."
old = re.search(r" Study 3, on whether.*?It stays on record\.", e["verdict_detail"]); assert old
e["verdict_detail"] = e["verdict_detail"].replace(old[0], f" Study 3, on whether missing, ambiguous or damaged data are said to be so, has been graded in two rounds, with the same limits. Round 1 (38e0519) failed {len(bad)} of {len(one)}: {one['no-value-from-a-defect']['detail'].split(':')[0]}, and {one['defect-is-stated']['detail'].split(',')[0]}. The faults were fixed in pull requests #166 to #178. "
  f"Round 2 read more places. Its first reading found {first} and its second {second}; what was missed was fixed in #179 and #180, and false alarms in #180 and #181. By the latest reading of each place, all ten limits pass: {m['no-value-from-a-defect']}, {m['defect-is-stated'].split(',')[0]}, {m['edited-run-refused']}, and of Chat's answers {m['chat-answerable-correct']} and {m['chat-unanswerable-declined'].split(';')[0]}. "
  "Later versions were read again only on the pages they changed. Every round stays on record.")
a["evidence_against"] = [x for x in a["evidence_against"] if not x.startswith("Study 3")]; a["evidence_for"] = [x for x in a["evidence_for"] if not x.startswith("Study 3")] + [
  f"Study 3, round 2: up to version 8631d3e, {m['no-value-from-a-defect']} and {m['defect-is-stated'].split(',')[0]}, for v2ecoli and viva-mgen. It does not cover other models or whether comparisons are statistically right, and Chat's answers hold for the AI model tested."]
P.write_text(yaml.dump(v, sort_keys=False, allow_unicode=True, width=110)); print(e["verdict"], "\n\n", e["verdict_detail"][-1500:])
