"""Every list of two models side by side: which columns it says are in another unit, against the units in the two models' own lists.
    lists.py <address> <this run> <other model> <other run> <out.json>"""
import json, re, sys, urllib.parse, urllib.request
B, run, other, orun, out = sys.argv[1:6]; g = lambda **q: json.load(urllib.request.urlopen(f"{B}/api/catalog?" + urllib.parse.urlencode(dict(q, size=1)), timeout=300)); res = {}
unit = lambda label: (re.search(r"\(([^()]*)\)$", label) or [None, None])[1]
for k in ("metabolites", "proteins", "complexes", "tus", "tfs", "reactions", "processes", "unique", "parameters"):
    d = g(kind=k, run=run, vsmodel=other, vsrun=orun); s = d["summary"]; mine = {c["key"]: c["label"] for c in d["columns"] if c.get("run") and not c.get("vs_of")}; paired = [c["vs_of"] for c in d["columns"] if c.get("vs_of")]
    res[k] = {"run columns": mine, "paired": paired, "said in another unit": s.get("vs_units") or [], "not paired though no unit named": [v for c, v in mine.items() if c not in paired and not any(u.split(" (")[0] == v.split(" (")[0] for u in s.get("vs_units") or [])], "why": s.get("vs_run_wanted"),
              "said though the units are the same": [u for u in s.get("vs_units") or [] for v in mine.values() if v.split(" (")[0] == u.split(" (")[0] and unit(u) == unit(v)]}
open(out, "w").write(json.dumps(res, indent=1)); print(json.dumps({k: {a: b for a, b in v.items() if a != "run columns"} for k, v in res.items()}))
