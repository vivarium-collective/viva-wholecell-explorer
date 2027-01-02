"""Grade the second reading: python grade.py <working folder>     writes second_reading.json. ../grade.py's own rules, on this folder's readings and the fresh places."""
import sys, json, yaml
from pathlib import Path
S = Path(__file__).resolve().parent; src = (S.parent / "grade.py").read_text(); fresh = set(yaml.safe_load((S / "places.yaml").read_text()))
def sub(a, b):
    global src; assert src.count(a) == 1, a; src = src.replace(a, b)
sub('W, A = Path(sys.argv[1]), Path(__file__).parent', 'W, A = Path(sys.argv[1]), S.parent')
sub('R, one = (yaml.safe_load((A / f).read_text()) for f in ("readings.yaml", "one_replicate.yaml"))', 'R, one = yaml.safe_load((S / "readings.yaml").read_text()), yaml.safe_load((A / "one_replicate.yaml").read_text())')
sub('- {"S6", "I5", "P6"} | new', '- {"S6", "I5", "P6"} | new | fresh')
sub('("new places", [k for k in R if k in new])', '("the 40 drawn before the first reading", [k for k in R if k in new]), ("the 20 fresh places", [k for k in R if k in fresh])'); sub('[k for k in R if k not in new])', '[k for k in R if k not in new | fresh])')
sub('(A / "round2.json").write_text', '(S / "second_reading.json").write_text')
exec(src)
