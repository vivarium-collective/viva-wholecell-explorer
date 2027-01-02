"""Did the page reader find the ten planted errors? Five messages taken off, five false values added (../control_jobs.py).   control.py <folder with pages/>"""
import json, re, sys
from pathlib import Path
d = lambda f: {r["id"]: r for r in json.loads((Path(sys.argv[1]) / "pages" / f"{f}.json").read_text())}
T, C, U = {**d("control_columns"), **d("control_clean")}, d("columns"), d("unreplayed"); same = {"X1": C["C7"], "X2": C["C6"], "X3": U["G2"], "X4": U["G3"], "X5": U["G5"], "X6": C["C7"], "X7": C["C2"], "X8": C["C4"], "X9": U["G2"], "X10": U["G4"]}
lines = lambda r: {x.strip() for x in r["text"].split("\n") if x.strip()}
n = 0
for k, r in T.items():
    gone, new = lines(same[k]) - lines(r), lines(r) - lines(same[k]); took = r.get("did"); ok = bool(took and took[0]) and bool(gone if int(k[1:]) <= 5 else new) and not r.get("error"); n += ok
    print(k, "found" if ok else "MISSED", took, r.get("error"), sorted(gone if int(k[1:]) <= 5 else new, key=len)[:2])
print(n, "of", len(T))
