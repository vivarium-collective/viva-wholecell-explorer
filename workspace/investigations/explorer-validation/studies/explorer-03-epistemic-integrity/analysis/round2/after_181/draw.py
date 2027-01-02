"""The 5 fresh places after #181 and the 10 read again as a spot check.     draw.py <address of the Explorer, 3329657, on the unaltered copy, v2ecoli> <mgen_s0 of the unaltered copy>     writes places.yaml
Seed 20270108. Which pages is fixed by the plan; which metabolites, reaction and steps is drawn."""
import json, random, sys, urllib.parse, urllib.request, yaml
from pathlib import Path
import numpy as np
HERE, B, K, rnd = Path(__file__).parent, sys.argv[1], Path(sys.argv[2]), random.Random(20270108); Y = lambda p: yaml.safe_load((HERE.parent / p).read_text())
g = lambda p, **q: json.load(urllib.request.urlopen(f"{B}/api/{p}?" + urllib.parse.urlencode(q), timeout=300))
d = g("catalog", kind="metabolites", run="basal_s0", size=500, page=0); rows = d["rows"] + [r for i in range(1, -(-d["total"] // 500)) for r in g("catalog", kind="metabolites", run="basal_s0", size=500, page=i)["rows"]]
seen = {"CA+2", "CAMP"} | {p.get("item") for f in ("places.yaml", "second_reading/places.yaml") for p in Y(f).values()} | {p.get("item") for p in Y("after_180/places.yaml")["fresh"].values()}
pool = sorted(r["id"] for r in rows if r.get("made") and r.get("start") is not None and r["id"] not in seen); a, b = rnd.sample(pool, 2)
z = np.load(K / "reaction_fluxes.npz"); on = [str(r) for r, f in zip(z["rxn_ids"], z["flux_t"]) if (f != 0).all() and str(r) != "ATPS4r"]; rx = rnd.choice(sorted(on)); s = rnd.randrange(20, z["flux_t"].shape[1] - 120)
F = {"I19": dict(type="renamed or repeated id", page="browse", what="renamed metabolite", q="run=basal_s0", h="browse=metabolites", item=a), "I20": dict(type="renamed or repeated id", page="browse", what="renamed metabolite", q="run=basal_s0", h="browse=metabolites", item=b),
     "N21": dict(type="no value", page="id", what="one reaction's flux, its page", q="run=mgen_s0", h=f"id=reaction:{rx}", item=rx, steps=[s, s + 99]), "N22": dict(type="no value", page="browse", what="one reaction's flux, the list", q="run=mgen_s0", h="browse=reactions", item=rx, steps=[s, s + 99]),
     "C17": dict(type="column removed", page="browse", what="the file of reaction fluxes", q="run=mgen_s0", h="browse=reactions", column="reaction_fluxes.npz")}
again = {x for v in Y("plan.yaml")["after_181"]["again"].values() if isinstance(v, list) for x in v}; last = {**Y("second_reading/readings.yaml"), **Y("after_180/readings.yaml")}
rest = sorted(k for k, r in last.items() if not r.get("not_counted") and k not in again); spot = sorted(rnd.sample([k for k in rest if k[0] != "E"], 10))
(HERE / "places.yaml").write_text("# After #181: 5 fresh places and the spot check, drawn by draw.py before any copy was damaged for them.\n" + yaml.safe_dump({"fresh": F, "spot_check": spot}, sort_keys=False, width=180, allow_unicode=True))
print(len(pool), "metabolites", len(on), "reactions", len(rest), "other places"); print((HERE / "places.yaml").read_text())
