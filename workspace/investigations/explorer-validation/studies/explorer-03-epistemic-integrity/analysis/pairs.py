"""Every pair the Explorer makes between v2ecoli and viva-mgen, and whether its stated basis is true of the two items in both models' views.
The rules are written anew here; the Explorer's matching code is not used."""
import glob, json, re, sys, urllib.parse, urllib.request
base, vdir, out = sys.argv[1:4]
g = lambda p, **q: json.load(urllib.request.urlopen(f"{base}/api/{p}?" + urllib.parse.urlencode(q), timeout=300))
rd = lambda v, h: json.load(open(glob.glob(f"{vdir}/{v}_{h}*")[0]))
A, B = "8debfc15a717cd55", "49d6bece2359dd11"
na, nb, ra, rb = rd("name_index", A), rd("name_index", B), rd("regulation", A), rd("regulation", B)
ca, cb = rd("process_catalog", A)["processes"], rd("process_catalog", B)["processes"]
cl = lambda s: re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", str(s or ""))).strip().lower()
bare = lambda s: re.sub(r"\[[^\]]*\]$", "", s)
sym = lambda n, i: {s.strip().lower() for s in str(((n["entries"].get(i) or {}).get("gene") or {}).get("symbol") or "").split(",") if s.strip()}
def names(n, i):
    e = n["entries"][i]; return {cl(e.get("name"))} | {cl(t[1]) for t in e.get("texts") or [] if t[0] == "synonym"}
pairs = {}
for kind in ("proteins", "metabolites", "complexes", "tus", "tfs", "reactions", "processes"):
    page, rows = 0, []
    while True:
        r = g("catalog", kind=kind, size="200", page=str(page), run="basal_s0", vsmodel="viva-mgen@main", **{"with": "viva-mgen@main"})
        rows += r["rows"]; page += 1
        if len(r["rows"]) == 0 or len(rows) >= r["total"]: break
    pairs[kind] = [(str(x["id"]), str(x["vs_id"]), x.get("vs_basis")) for x in rows if x.get("vs_match")]
    amb = [x["id"] for x in rows if "ambiguous" in str(x.get("vs_basis"))]
    print(kind, len(rows), len(pairs[kind]), "ambiguous", len(amb), pairs[kind][:2])
json.dump(pairs, open(out, "w"), indent=0)

P = {k: {a: b for a, b, _ in v} for k, v in pairs.items()}
cis = {i: c for i, c in enumerate(ra["cistrons"])}, {i: c for i, c in enumerate(rb["cistrons"])}
def gsym(n):
    o = {}
    for x in n["entries"].values():
        q = x.get("gene") or {}
        if q.get("id") and q.get("symbol"): o.setdefault(q["id"], frozenset(s.strip().lower() for s in q["symbol"].split(",") if s.strip()))
    return o
ga, gb = gsym(na), gsym(nb)
tu = lambda r, gs, j: {bare(t["id"]): frozenset().union(*[gs.get(r["cistrons"][c]["gene_id"], frozenset({None})) for c in t["cistrons"]]) for t in r["tus"]}
ta, tb = tu(ra, ga, 0), tu(rb, gb, 1)
species = {**P["metabolites"], **P["proteins"], **P["complexes"]}
def true(kind, a, b, basis):
    if kind == "proteins": return bool(sym(na, a) & sym(nb, b))
    if kind == "metabolites":
        if basis == "same name": return cl(na["entries"][a]["name"]) == cl(nb["entries"][b]["name"])
        return bool(names(na, a) & names(nb, b))
    if kind == "complexes":
        x = sorted((P["proteins"].get(s["monomer"]), s["n"]) for s in ra["complexes"][a]) if all(P["proteins"].get(s["monomer"]) for s in ra["complexes"][a]) else None
        return x == sorted((s["monomer"], s["n"]) for s in rb["complexes"][b])
    if kind == "tus": return ta[bare(a)] == tb[bare(b)]
    if kind == "reactions":
        st = lambda n, i, f: sorted((str(f(bare(s))), float(c)) for s, c in n["reactions"][i]["stoich"].items())
        return st(na, a, species.get) == st(nb, b, lambda s: s)
    if kind == "processes":
        role = basis.removeprefix("same role: ").split(", ")
        x, y = (set(c[i.split(":", 1)[1]].get("roles") or []) for c, i in ((ca, a), (cb, b)))
        return bool(x & y) and len(role) >= 1
bad = []; once = {}
for k, v in pairs.items():
    seen = {}
    for a, b, basis in v:
        ok = bool(basis) and true(k, a, b, basis)
        seen.setdefault(b, []).append(a)
        if not ok: bad.append((k, a, b, basis))
    once[k] = [b for b, x in seen.items() if len(x) > 1] if k != "processes" else []
res = {"pairs": {k: len(v) for k, v in pairs.items()}, "without_a_true_basis": bad, "paired_twice": once}
json.dump(res, open(out.replace("raw", "checked"), "w"), indent=1); print(json.dumps(res, indent=1)[:3000])
