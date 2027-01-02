"""viva-mgen's fluxes as the Explorer's lists show them, against the run's own file and the model's own network.
    new_numbers.py <address, viva-mgen> <mgen_s0 folder> <the model's ips189.sbml.xml> <out.json>
Means come from reaction_fluxes.npz; production and consumption from those and the SBML's stoichiometry, which the Explorer does not read for its lists."""
import json, sys, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
import numpy as np
B, K, X, out = sys.argv[1:5]; g = lambda **q: json.load(urllib.request.urlopen(f"{B}/api/catalog?" + urllib.parse.urlencode(q), timeout=300))
def rows(kind): d = g(kind=kind, run="mgen_s0", size=500, page=0); return d["rows"] + [r for i in range(1, -(-d["total"] // 500)) for r in g(kind=kind, run="mgen_s0", size=500, page=i)["rows"]], d["columns"]
z = np.load(K + "/reaction_fluxes.npz"); ids = [str(x) for x in z["rxn_ids"]]; mean = dict(zip(ids, z["flux_t"].astype(float).mean(axis=1)))
tag = lambda e: e.tag.rsplit("}", 1)[-1]; root = ET.parse(X).getroot(); st = {}; sp_of = {}
for s in (e for e in root.iter() if tag(e) == "species"): sp_of[s.get("id")] = (s.get("compartment"), s.get("name"))
for r in (e for e in root.iter() if tag(e) == "reaction"):
    d = st.setdefault(r.get("id"), {})
    for l in r:
        for x in l if tag(l) in ("listOfReactants", "listOfProducts") else []: d[x.get("species")] = d.get(x.get("species"), 0) + float(x.get("stoichiometry", 1)) * (-1 if tag(l) == "listOfReactants" else 1)
strip = lambda i, p: i[len(p):] if i.startswith(p) else i
net = {strip(r, "R_"): {strip(s, "M_"): c for s, c in d.items()} for r, d in st.items()}
L, cols = rows("reactions"); shown = {r["id"]: r.get("rate") for r in L if r["id"] in mean}; close = lambda a, b: a is not None and abs(a - b) <= 1e-6 * max(1, abs(b))
res = {"unit in the file": str(z["unit"]), "column": next(c["label"] for c in cols if c["key"] == "rate"), "reactions in the file": len(ids), "shown": sum(v is not None for v in shown.values()), "means that differ": [r for r in ids if not close(shown.get(r), mean[r])]}
have = [r for r in ids if r in net]; made, used = {}, {}
for r in have:
    for s, c in net[r].items(): v = c * mean[r]; base = s.rsplit("_", 1)[0]; made[base] = made.get(base, 0) + max(v, 0); used[base] = used.get(base, 0) + max(-v, 0)
M, _ = rows("metabolites"); cmp = {}
for m in M:
    if m.get("made") is None: cmp.setdefault("without a value", []).append(m["id"]); continue
    k = m["id"] if m["id"] in made else m["id"].replace("-", "_") if m["id"].replace("-", "_") in made else None
    if k is None: cmp.setdefault("no such id in the SBML", []).append([m["id"], m["made"], m["used"]]); continue
    cmp.setdefault("same" if close(m["made"], made[k]) and close(m["used"], used[k]) else "differs", []).append(m["id"] if close(m["made"], made[k]) and close(m["used"], used[k]) else [m["id"], m["made"], made[k], m["used"], used[k]])
res |= {"reactions not in the SBML": [r for r in ids if r not in net], "metabolites": len(M), **{k: (len(v) if k == "same" else v) for k, v in cmp.items()}}
open(out, "w").write(json.dumps(res, indent=1) + "\n"); print(json.dumps(res)[:5000])
