"""Study 4, test 6: grade the pairs and write their run entry in study.yaml.

    python record_pairs.py <folder holding <model>/compare.json>

Writes analysis/pairs.json (the three comparisons as they are) and the run entry, replacing an earlier one. The rule is plan.yaml's:
identical at every step in every pair, and the change planted in each must have been found, or the comparison proves nothing.
"""
import json
import re
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
got = {m: json.loads((Path(sys.argv[1]) / m / "compare.json").read_text()) for m in ("v2ecoli", "viva-mgen", "vEcoli")}
(HERE / "pairs.json").write_text(json.dumps(got, indent=1) + "\n")
same = [m for m, r in got.items() if r["identical"]]
control = [m for m, r in got.items() if r["planted"]["found_at"] == r["planted"]["step"]]
ok = len(same) == len(got) and len(control) == len(got)
said = ("; ".join(f"{m}: {r['steps_that_differ']} of {r['steps_compared'] + 1} states differ ({r['parts_of_the_state']} parts of the state, "
                  f"{r['counts_compared']:,} counts)" for m, r in got.items()) + f". Planted change found in {len(control)} of {len(got)}")
entry = {"name": "recorder on and off", "canonical": False, "status": "completed",
         "kind": f"six simulations: each model with and without the recorder, seed {got['v2ecoli']['seed']}, {got['v2ecoli']['seconds']} simulated seconds",
         "emitter": {"kind": "json", "store": "analysis/pairs.json"},
         "outcomes": {"recorder-does-not-alter-simulation": {
             "result": "PASS" if ok else "FAIL", "detail": said, "measured_value": "identical" if ok else "not identical",
             "evaluated_by": "analysis/record_pairs.py"}}}
p = HERE.parent / "study.yaml"
text = re.sub(r"\n# recorder pairs, written by analysis/record_pairs.py\nruns:\n.*\Z", "\n", p.read_text(), flags=re.S)
assert "\nruns:" not in text, "another run entry was added: merge by hand"
p.write_text(text.rstrip("\n") + "\n# recorder pairs, written by analysis/record_pairs.py\n"
             + yaml.safe_dump({"runs": [entry]}, sort_keys=False, allow_unicode=True, width=115))
print(entry["outcomes"])
