"""Did the comparison find exactly the altered values? python check_control.py <altered.json> <results...>  -> results/control.json"""
import json
import sys
from pathlib import Path

import reference as ref

altered = json.loads(Path(sys.argv[1]).read_text())
found = {}
for f in sys.argv[2:]:
    for c in json.loads(Path(f).read_text())["checks"]:
        if c["quantity"] in ("molecules, every step", "recorded numbers: every step"):
            if c["wrong"] != len(c["examples"]):
                sys.exit("more were found than are listed")
            for e in c["examples"]:
                where, k = e["where"].rsplit(", value ", 1)
                found[where, int(k)] = e["raw"]
want = {(a["molecule"] or a["column"], int(a["time"])): a["is"] for a in altered}      # steps are one second from 0
out = {"altered": len(altered), "found": sum(found.get(k) == v for k, v in want.items()), "found_but_not_altered": sorted(map(str, found.keys() - want.keys()))}
print(out)
here = Path(__file__).parent if ref.plan()["round"] == 1 else Path(__file__).parent / f"round{ref.plan()['round']}"
(here / "results").mkdir(exist_ok=True)
(here / "results/control.json").write_text(json.dumps(out | {"values": altered}, indent=1) + "\n")
