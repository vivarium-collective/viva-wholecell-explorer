"""Study 4, test 6: the run with the recorder beside the one without it, step by step.

    python compare_pairs.py <folder holding on/ and off/>

Imports nothing from the Explorer. Prints what differs, and whether the planted change was found.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np


def steps(p):
    return [json.loads(line) for line in gzip.open(p / "steps.jsonl.gz", "rt")]


def compare(on, off):
    first, parts = None, {}
    for x, y in zip(on, off):
        keys = [k for k in x["parts"].keys() | y["parts"].keys() if x["parts"].get(k) != y["parts"].get(k)]
        if x["time"] != y["time"]:
            keys.append("(time)")
        if keys and first is None:
            first = x["step"]
        for k in keys:
            p = parts.setdefault(k, {"first_step": x["step"], "steps": 0})
            p["steps"] += 1
    return first, parts


w = Path(sys.argv[1])
on, off = steps(w / "on"), steps(w / "off")
first, parts = compare(on, off)
(c1, n1), (c2, n2) = ((z["counts"], z["names"]) for z in (np.load(w / x / "counts.npz") for x in ("on", "off")))
planted = json.loads((w / "off" / "planted.json").read_text())
k = planted["step"]
p_first, p_parts = compare(on, off[:k] + [dict(off[k], parts=planted["parts"])] + off[k + 1:])
found = {n: v for n, v in p_parts.items() if v != parts.get(n)}
info = {x: json.loads((w / x / "info.json").read_text()) for x in ("on", "off")}
res = {"model": info["on"]["model"], "seconds": info["on"]["seconds"], "seed": info["on"]["seed"],
       "steps_compared": min(len(on), len(off)) - 1, "same_number_of_steps": len(on) == len(off),
       "parts_of_the_state": len(on[-1]["parts"]), "steps_that_differ": sum(a["parts"] != b["parts"] for a, b in zip(on, off)),
       "first_step_that_differs": first, "parts_that_differ": dict(sorted(parts.items())),
       "counts_compared": int(c1.size), "counts_equal": c1.shape == c2.shape and bool(np.array_equal(n1, n2) and np.array_equal(c1, c2, equal_nan=c1.dtype.kind == "f")),
       "counts_that_change_during_the_run": int((c2.min(0) != c2.max(0)).sum()),
       "planted": {"what": planted["what"], "step": k, "found_at": p_first if first is None else None, "in": sorted(found)},
       "values_of_a_kind_not_read": sorted(set(info["on"]["opaque"]) | set(info["off"]["opaque"])),
       "wall_s": {x: info[x]["wall_s_simulating"] for x in info}}
res["identical"] = res["same_number_of_steps"] and first is None and res["counts_equal"]
print(json.dumps(res, indent=1))
