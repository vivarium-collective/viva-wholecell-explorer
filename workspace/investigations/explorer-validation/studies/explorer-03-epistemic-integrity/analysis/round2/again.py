"""Pages saved before they were ready: list them, or read them again on their own copy.   again.py [go label ...]"""
import json, os, subprocess, sys, time, urllib.request
W = os.getcwd(); V = os.path.expanduser("~/.v2ecoli/study7/values/.venv/bin/python")
LAB = {k: (k, "v2ecoli", "", []) for k in "columns columns2 novalue novalue2 cut cut2 ids ids2 unsourced unsourced2 edited edited2 deleted deleted2 checks novalue3 ids3 edited3".split()}
M = ["--compare-with", f"{W}/model/viva-mgen", f"{W}/model/viva-mgen/datasets"]
LAB |= {"units": ("units", "v2ecoli", f"{W}/model_units/v2ecoli", []), "mgen_units": ("units", "mgen", f"{W}/model_units/viva-mgen", []), "mgen_novalue": ("mgen_novalue", "mgen", "", []), "mgen_edited": ("mgen_edited", "mgen", "", []),
        "match": ("match", "v2ecoli", "", M), "match2": ("match2", "v2ecoli", "", M), "unreplayed": ("clean", "v2ecoli", "", []), "clean": ("clean", "v2ecoli", "", []), "mgen_clean": ("clean", "mgen", "", []), "onerep": ("clean", "v2ecoli", "", [])}
START = "Molecules, genes, reactions and parameters, with provenance"
def unready(r):
    t = r.get("text") or ""; why = []
    if r.get("error"): why.append("error")
    if "Loading…" in t or "array per time step…" in t: why.append("loading")
    if START in t and not r["url"].endswith("#"): why.append("start page")
    if r.get("unanswered"): why.append("unanswered")
    if any("no filter" in str(x) or "no slider" in str(x) for x in r.get("did") or []): why.append("step not done")
    return why
def reading(l):
    p = f"pages/{l}.json"; return json.load(open(p)) if os.path.exists(p) else []
jobs = lambda l: {j["id"]: j for j in json.load(open(f"jobs_{l}.json"))}
if __name__ == "__main__":
    go = sys.argv[2:] if len(sys.argv) > 1 else []; port = os.environ.get("PORT", "8531")
    for l in go or LAB:
        bad = {r["id"]: unready(r) for r in reading(l) if unready(r)}
        if bad: print(l, bad, flush=True)
        if not go or not bad: continue
        c, fam, model, more = LAB[l]; J = jobs(l); todo = [dict(J[k], tries=160) for k in bad]; json.dump(todo, open(f"jobs_again_{l}.json", "w"))
        s = subprocess.Popen(["./start.sh", c, fam, port, *more], env={**os.environ, "MODEL": model}, stdout=open(f"logs/again_{l}.log", "w"), stderr=subprocess.STDOUT)
        for _ in range(120):
            try: urllib.request.urlopen(f"http://localhost:{port}/api/runs", timeout=60); break
            except Exception: time.sleep(1)
        subprocess.run([V, "look.py", f"again_{l}", port, f"jobs_again_{l}.json", f"pages/again_{l}.json"]); s.terminate(); s.wait()
        new = {r["id"]: r for r in reading(f"again_{l}")}; old = reading(l); json.dump([new.get(r["id"], r) for r in old], open(f"pages/{l}.json", "w"), indent=0)
        print("   still", {k: unready(r) for k, r in new.items() if unready(r)}, flush=True)
