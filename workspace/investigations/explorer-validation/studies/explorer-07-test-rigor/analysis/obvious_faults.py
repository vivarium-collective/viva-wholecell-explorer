"""Can the check-programs stage catch a fault at all? Two faults it cannot miss, one in the page and one in the Python code.

    python obvious_faults.py <folder of the Mac run> writes obvious_faults.json

They are not among the 264 faults and are never counted with them. Added on 2026-12-30, after the stage caught none of 43.
"""
import json
import shutil
import sys
from argparse import Namespace
from pathlib import Path

import run_faults as rf

SRC = "src/viva_wholecell_explorer/"
FAULTS = [
    {"id": "page", "program": "check_browser", "file": SRC + "static/index.html",
     "old": "Homeostatic concentration target (FBA)", "new": "Fault put in on purpose"},
    {"id": "python", "program": "check_server", "file": SRC + "server.py",
     "old": 'url.path == "/api/media"', "new": 'url.path == "/api/put-in-on-purpose"'},
]
home = Path(sys.argv[1])
a = Namespace(work=home / "work", explorer=home / "frozen", v2ecoli=home / "v2ecoli", v2ecoli_clean=home / "v2ecoli-clean", mgen=None,
              mgen_clean=None, python=sys.executable, record=False, github=False, all_tests=True)
kept, remove, out = {}, shutil.rmtree, []


def keep_log(box, *args, **kw):                      # the runner deletes its folder at the end: read the log first
    if (Path(box) / "log").is_file():
        kept["log"] = (Path(box) / "log").read_text(errors="replace")
    remove(box, *args, **kw)


rf.shutil.rmtree = keep_log
for f in reversed(FAULTS):
    r = rf.attempt("check-programs", f, f"obvious-{f['id']}", a, [f["program"]])
    r["fault"] = f
    r["not_checked"] = [x.strip() for x in kept["log"].splitlines() if x.strip().startswith(("SKIP", "NOTE"))]
    out.append(r)
    print(f["id"], r["outcome"], r["ran"], r["failed"], *r["not_checked"], sep="\n  ", flush=True)
    (home / f"obvious-{f['id']}.log").write_text(kept["log"])
(rf.HERE / "obvious_faults.json").write_text(json.dumps(out, indent=1, ensure_ascii=False).replace(str(Path.home()), "~") + "\n")
