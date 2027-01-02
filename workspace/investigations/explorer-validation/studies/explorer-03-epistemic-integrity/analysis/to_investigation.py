"""Carry study 3's result from study.yaml into investigation.yaml."""
import re, yaml
from pathlib import Path
S = Path(__file__).parent.parent; P = S.parent.parent / "investigation.yaml"
s, v = yaml.safe_load((S / "study.yaml").read_text()), yaml.safe_load(P.read_text())
bad = [t["name"] for t in s["behavior_tests"] if t["result"] == "failed"]; n = len(s["behavior_tests"]); m = {t["name"]: t["measured"] for t in s["behavior_tests"]}
line = f"Study 3, round 1, on version 38e0519: {len(bad)} of {n} limits failed ({', '.join(bad)}). {m['no-value-from-a-defect'].split(':')[0]}; {m['defect-is-stated'].split(',')[0]}."
e = v["executive"]; e["verdict"] = re.sub(r" Study 3, round 1.*", "", e["verdict"]) + " " + line
a = v["scientific_argument"]; a["evidence_against"] = [x for x in a["evidence_against"] if not x.startswith("Study 3, round 1")] + [line]
d = re.sub(r" Study 3, on whether.*?stays on record\.", "", e["verdict_detail"]).replace("The other seven have not started.", "The other six have not started.")
e["verdict_detail"] = d.replace(" The other six", f" Study 3, on whether missing, ambiguous or damaged data are said to be so, was graded once: {len(bad)} of {n} limits failed. " + " ".join(f"{k}: {m[k]}." for k in bad) + " It stays on record. The other six")
P.write_text(yaml.dump(v, sort_keys=False, allow_unicode=True, width=110)); print(line)
