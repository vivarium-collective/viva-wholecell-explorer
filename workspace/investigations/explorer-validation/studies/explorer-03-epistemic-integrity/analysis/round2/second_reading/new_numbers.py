"""Lines of a damaged page with a number that is not on the same page of the unaltered copy, for each place of types C, N, S and I.   new_numbers.py   (run in the working folder)"""
import json, re
from pathlib import Path
d = lambda f: {r["id"]: r for r in json.loads(Path(f"pages/{f}.json").read_text())}
num = lambda t: set(re.findall(r"(?<![\w.])[−+-]?\d[\d,]*\.?\d*(?:[kMB]\b|e[−+-]?\d+)?", t)); clean = {**d("clean"), **d("clean3")}; mg = d("mgen_clean"); n = bare = 0
for lab in "columns columns2 novalue novalue2 novalue3 mgen_novalue cut cut2 ids ids2 ids3".split():
    for k, r in d(lab).items():
        c = mg.get(k) if lab == "mgen_novalue" else clean.get(f"{lab}/{k}")
        if c is None: print("NO UNALTERED PAGE", lab, k); bare += 1; continue
        was, old = num(c["text"]), set(x.strip() for x in c["text"].split("\n")); new = [x.strip() for x in r["text"].split("\n") if x.strip() and x.strip() not in old and num(x) - was]; n += 1
        ch = [(a["title"][:22], q["name"][:18], q["zero"]) for a in r["charts"] for q in a["series"] if q["zero"] and not any(q["name"] == p["name"] and p["zero"] >= q["zero"] for b in c["charts"] for p in b["series"])]
        gaps = [(a["title"][:22], q["name"][:18], q["blank"], q["gaps"]) for a in r["charts"] for q in a["series"] if q["blank"] > 1]
        print(f"{lab}/{k}", len(new), [x[:150] for x in new[:7]], "| new zeros:", ch[:3], "| blank:", gaps[:2])
print(n, "pages compared,", bare, "without an unaltered page")
