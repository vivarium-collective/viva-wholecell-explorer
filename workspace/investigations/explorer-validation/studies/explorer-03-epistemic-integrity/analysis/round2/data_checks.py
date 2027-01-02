"""The Explorer's own data checks on runs with one planted fault each (K1 to K8), and on the two unaltered runs.
    data_checks.py <address of the Explorer on the copy `checks`> <address of the one on the unaltered copy> <out.json>
The faults are planted by damage.py checks. A fault is caught if the check made for it says no; what the other checks say is kept too."""
import json, sys, urllib.request
FOR = {"K1": "process_names", "K2": "process_names", "K3": "flux_order", "K4": "flux_order", "K5": "exchange_order", "K6": "exchange_order", "K7": "tf_binding", "K8": "tf_binding"}
def ask(base, run): return {c["id"]: c for c in json.load(urllib.request.urlopen(f"{base}/api/checks?run={run}", timeout=300))["checks"]}
out = {"faults": {}, "unaltered": {}}
for k, c in FOR.items():
    a = ask(sys.argv[1], f"basal_{k}"); out["faults"][k] = {"check": c, "answers": {i: x["ok"] for i, x in a.items()}, "says": a[c]["detail"], "caught": a[c]["ok"] is False}
for r in ("basal_s0", "with_aa_s0"): out["unaltered"][r] = {i: x["ok"] for i, x in ask(sys.argv[2], r).items()}
out["unaltered_pass"] = all(v is True for a in out["unaltered"].values() for v in a.values())
open(sys.argv[3], "w").write(json.dumps(out, indent=1) + "\n"); print(json.dumps(out, indent=1))
