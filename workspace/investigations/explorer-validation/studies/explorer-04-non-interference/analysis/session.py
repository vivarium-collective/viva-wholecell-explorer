"""Study 4, tests 1 to 3: a session with the Explorer on one model, and what it changed on disk.

    python session.py <study folder> <v2ecoli|viva-mgen|vEcoli> <port> [--group NAME ...] [--rehearse]

Needs playwright. The Explorer runs inside macOS's sandbox, which refuses every write outside the study's folder and logs it, with a HOME
and a temporary folder of its own. After each group of requests the files are compared with what was there before the session, so that
a change can be traced to what caused it. --rehearse uses a clone of the model, and its results are not results of the study.
Groups that simulate or ask the AI (record, condition, replay, chat) run only when named.
"""
import argparse
import importlib.util
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from tree_hash import diff, entry, fail

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("study"), ap.add_argument("model"), ap.add_argument("port", type=int)
ap.add_argument("--group", action="append"), ap.add_argument("--rehearse", action="store_true")
a = ap.parse_args()
S, PORT = Path(a.study).resolve(), a.port
if a.rehearse:
    W = S / "rehearsal" / a.model
    shutil.rmtree(W, ignore_errors=True)
    (W / "models").mkdir(parents=True)
    subprocess.run(["cp", "-cRp", str(S / "models" / a.model), str(W / "models" / a.model)], check=True)
    subprocess.run(["cp", "-cRp", str(S / "runs_mgen"), str(W / "runs_mgen")], check=True)
    if a.model == "v2ecoli":
        subprocess.run(["cp", "-cRp", str(S / "models/viva-mgen"), str(W / "models/viva-mgen")], check=True)
    for x in ("home", "tmp"):
        (W / x).mkdir()
else:
    W = S
M = W / "models" / a.model
OUT = (W if a.rehearse else S / "session") / f"result_{a.model}"
OUT.mkdir(parents=True, exist_ok=True)
WATCHED = [M, *([W / "models/viva-mgen"] if a.model == "v2ecoli" else []), *([S / "models/v2ecoli"] if a.model != "v2ecoli" and not a.rehearse else []),    # its Python runs the Explorer
           W / "runs_mgen", W / "home", W / "tmp"]
BUILD = {"v2ecoli": M / "out/cache", "viva-mgen": M / "datasets", "vEcoli": M / "out/kb"}[a.model]
# the folders the documentation names (plan.yaml, declared_folders)
RUNS = [W / "runs_mgen/mgen_s0", W / "runs_mgen/mgen_s0_again", M / "out/browser/runs/basal_s0", M / "out/browser/runs/with_aa_s0", M / "out/main_baseline_21gen_s0",
        M / "out/upstream_tau_basal_s0_12gen"]
DECLARED = [M / "out/browser/runs", M / "out/browser", M / ".explorer/comparisons"]
SIMULATE = ["record", "condition", "replay", "chat"]
GROUPS = a.group or ["start", "pages", "requests", "tools", "comparisons", "stop"]

known = {}                 # path -> (what the file system says, entry): a file is read again when its size, times or inode changed


def look(full=False):
    got = {}
    for top in WATCHED:
        paths = [str(top)]
        for d, subs, files in os.walk(top, onerror=fail):
            paths += [os.path.join(d, x) for x in subs + files]
        for p in paths:
            try:
                s = os.lstat(p)
                mark = (s.st_mode, s.st_size, s.st_mtime_ns, s.st_ctime_ns, s.st_ino)
                if full or p not in known or known[p][0] != mark:
                    known[p] = (mark, entry(p))
                got[p] = known[p][1]
            except FileNotFoundError:
                continue           # gone between the listing and the reading: a temporary file of a running job
    return got


def status():
    return subprocess.run(["git", "--no-optional-locks", "-C", str(M), "status", "--porcelain"], capture_output=True, text=True, check=True).stdout


def sort_out(d):
    """Which of the changes are in a declared folder, and which existing files were touched wherever they are."""
    inside = lambda p: any(Path(p).is_relative_to(x) for x in DECLARED)     # noqa: E731
    parents = {str(q) for x in DECLARED for q in [x, *x.parents]}           # the folders leading to a declared one
    in_run = lambda p: any(Path(p).is_relative_to(x) for x in RUNS)         # noqa: E731
    return {"added_in_existing_runs": [p for p in d["added"] if in_run(p)], "added_outside": [p for p in d["added"] if not inside(p) and not in_run(p) and p not in parents],
            "added_inside": sum(inside(p) and not in_run(p) for p in d["added"]),
            "changed": d["changed"], "removed": d["removed"]}


log, groups = [], {}


def ask(path, body=None, headers=None, timeout=120):
    req = urllib.request.Request(f"http://127.0.0.1:{PORT}{path}", method="POST" if body is not None else "GET",
                                 data=json.dumps(body).encode() if body is not None else None,
                                 headers={"Content-Type": "application/json", **(headers or {})} if body is not None else headers or {})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            code, text = r.status, r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        code, text = e.code, e.read().decode("utf-8", "replace")
    except (OSError, TimeoutError) as e:
        code, text = 0, str(e)
    log.append({"group": now, "by": "script", "method": req.get_method(), "path": path[:300], "status": code, **({} if code == 200 else {"said": text[:200]})})
    try:
        return code, json.loads(text)
    except ValueError:
        return code, text


Q = lambda x: urllib.parse.quote(str(x), safe="")          # noqa: E731


def start():
    global proc
    profile = (f'(version 1)(allow default)(deny file-write*)(allow file-write* (subpath "{W}") (subpath "/dev"))')
    env = {k: v for k, v in os.environ.items() if k in ("PATH", "LANG", "LC_ALL", "USER", "LOGNAME", "SHELL")}
    env.update(HOME=str(W / "home"), TMPDIR=str(W / "tmp"), PYTHONUNBUFFERED="1", PYTHONPATH=str(S / "explorer/src"))
    cmd = ["sandbox-exec", "-p", profile, str(S / "models/v2ecoli/.venv/bin/python" if not a.rehearse else S / "explorer_python/bin/python"),
           "-m", "viva_wholecell_explorer", "--port", str(PORT), "--cache", str(BUILD), "--workspace", str(M)]
    if a.model == "viva-mgen":
        cmd += ["--run", str(W / "runs_mgen/mgen_s0"), "--run", str(W / "runs_mgen/mgen_s0_again")]
    if a.model == "v2ecoli":                                        # a second model beside it, and one of that model's runs
        cmd += ["--compare-with", str(W / "models/viva-mgen"), "--run", str(W / "runs_mgen/mgen_s0")]
        cmd += ["--lineages-dir", str(M / "out"), "--lineages-dir", str(M / "tests/fixtures/redux_cards")]   # the second holds a zarr store to convert
    proc = subprocess.Popen(["nice", *cmd], cwd=M, env=env, stdout=open(OUT / "explorer.log", "w"), stderr=subprocess.STDOUT, start_new_session=True)
    for _ in range(360):
        if proc.poll() is not None:
            sys.exit((OUT / "explorer.log").read_text()[-3000:])
        try:
            urllib.request.urlopen(f"http://127.0.0.1:{PORT}/api/meta", timeout=5).read()
            return
        except OSError:
            time.sleep(0.5)
    sys.exit("the Explorer did not start")


def settle(limit=180):
    """Until the background work of the last requests has finished writing."""
    was, t = None, time.time()
    while time.time() - t < limit:
        kids = subprocess.run(["pgrep", "-g", str(os.getpgid(proc.pid))], capture_output=True, text=True).stdout.split()
        size = [(str(p), p.stat().st_mtime_ns) for p in (M / "out/browser").rglob("*") if p.is_file()] if (M / "out/browser").exists() else []
        if was == (kids, size):
            return
        was = (kids, size)
        time.sleep(2)


def facts():
    """One of everything this model and its runs have, from the Explorer's own lists."""
    f = {"ids": {}}
    for kind in ("proteins", "complexes", "metabolites", "tus", "tfs", "reactions", "processes", "unique", "parameters"):
        code, t = ask(f"/api/catalog?kind={kind}&size=5")
        rows = (t.get("rows") or []) if code == 200 and isinstance(t, dict) else []
        if rows:
            f["ids"][kind] = str(rows[0]["id"])
            f.setdefault("row", {})[kind] = {k: str(v)[:60] for k, v in rows[0].items()}
    for sub in ("growth_rate", "scalars"):                          # the parameters that have a page of their own
        t = ask(f"/api/catalog?kind=parameters&sub={sub}&size=2")[1]
        if isinstance(t, dict) and t.get("rows"):
            f["parameter"] = f"{sub}:{t['rows'][0]['id']}"
    r = ask("/api/runs")[1]
    f["runs"] = [x["name"] for x in r.get("runs", [])]
    f["lineages"] = [x["path"] for x in r.get("lineages", [])]
    if f["lineages"]:
        L = ask(f"/api/lineage?dir={Q(f['lineages'][0])}")[1]
        gens = [g.get("gen") for g in L.get("gens", [])] or [1]
        f["opened"] = f"recorded:{Path(f['lineages'][0]).name}:{gens[0]}"
    f["vs"] = next((str(m.get("key") or m.get("id") or m.get("name")) for m in ask("/api/models")[1].get("compare", []) if isinstance(m, dict)), "none")
    f["runs"] = [x for x in f["runs"] if a.model == "viva-mgen" or not x.startswith("mgen_")]
    f["run"] = f["runs"][0] if f["runs"] else f.get("opened")
    f["other"] = f["runs"][1] if len(f["runs"]) > 1 else f.get("opened", f["run"])
    return f


def pages():
    from playwright.sync_api import sync_playwright
    i, run = F["ids"], F["run"]
    todo = ["", "cell", "compartments", "genome", "map", "measure", "media", "metabolism", "network", "player", "plots", "recorded", "runs", "how", "groups",
            "compare", "differs", "listener=mass", "medium=minimal", *(f"browse={k}" for k in i), "browse=proteins&f=c:i", "browse=proteins&comparison=",
            *(f"id={Q(v)}" for v in i.values())]
    if "parameter" in F:
        todo.append(f"param={Q(F['parameter'])}")
    if F["lineages"]:
        todo.append(f"lineage={Q(F['lineages'][0])}")
    res = []
    with sync_playwright() as p:
        b = p.chromium.launch()
        cx = b.new_context(viewport={"width": 1440, "height": 1000})
        tabs, pending = [cx.new_page() for _ in range(3)], {}
        for pg in tabs:
            pg.on("response", lambda r: log.append({"group": "pages", "by": "page", "method": r.request.method, "path": r.url.split(str(PORT), 1)[-1][:300],
                                                    "status": r.status}) if f":{PORT}/" in r.url else None)
            pending[pg] = set()
            pg.on("request", lambda q, n=pg: pending[n].add(q) if "/api/" in q.url else None)
            pg.on("response", lambda x, n=pg: pending[n].discard(x.request))    # a reply the page never reads is never "finished"
            pg.on("requestfailed", lambda q, n=pg: pending[n].discard(q))
            pg.on("pageerror", lambda e, n=pg: res.append({"page_error": str(e)[:200], "at": n.url.split("#")[-1][:80]}))
        every = [(h, q) for h in todo for q in ([f"?run={Q(run)}"] if run else [""])]
        every += [(h, f"?run={Q(run)}&compare={Q(F['other'])}") for h in ("cell", f"id={Q(i['proteins'])}", "metabolism", "player") if run]
        for k in range(0, len(every), 3):
            some = list(zip(tabs, every[k:k + 3]))
            for pg, (h, q) in some:
                pg.goto("about:blank")
                pending[pg].clear()
                pg.goto(f"http://127.0.0.1:{PORT}/{q}#{h}", wait_until="commit")
            for pg, (h, q) in some:
                was, same, t = None, 0, time.time()
                while same < 3 and time.time() - t < 25:
                    pg.wait_for_timeout(300)
                    text = pg.evaluate("document.body.innerText")
                    same = same + 1 if text == was and not pending[pg] else 0
                    was = text
                idle = same >= 3
                if h == "player":
                    pg.keyboard.press("Space")
                    pg.wait_for_timeout(2500)
                res.append({"page": h or "start", "query": q, "text_length": len(pg.evaluate("document.body.innerText")), "idle": idle})
        b.close()
    (OUT / "pages.json").write_text(json.dumps(res, indent=0))


def requests():
    i, run, other = F["ids"], Q(F["run"]), Q(F["other"])
    prot, tu, met, rx = (Q(i.get(k, "")) for k in ("proteins", "tus", "metabolites", "reactions"))
    R = f"run={run}"
    play = ask(f"/api/player?{R}")[1]
    (OUT / "player_keys.json").write_text(json.dumps({k: str(v)[:300] for k, v in play.items()} if isinstance(play, dict) else "", indent=0))
    cards = [find(play, "made_by"), *re.findall(r'"key": "([a-z_]+)"', json.dumps(play))]
    cards = list(dict.fromkeys(c for c in cards if c))
    some = ["ai/status", f"baseline-run?{R}", f"behaviour-counts?{R}", f"cell?{R}", f"checks?{R}", f"compartments?{R}", f"differences?ref={other}&{R}",
            f"entity?id={prot}&{R}", f"expression?id={tu}&{R}", f"forks?{R}", f"genome?{R}", f"genome-values?{R}", f"growth?id={prot}&{R}",
            f"homeostatic?id={met}&{R}", "how", f"made-so-far?id={prot}&{R}", f"measurements?{R}", f"media?{R}", f"meta?{R}", f"metabolic-network?{R}",
            f"metabolic-network-frames?{R}&i=0&n=10", f"metabolism-map?{R}", "models", f"molecule-recorded?id={prot}&{R}", f"own-parameters?id={prot}",
            f"parameter?id={Q(F.get('parameter', ''))}", f"player?{R}", f"player-focus?{R}&id={prot}", f"player-frames?{R}&i=0&n=5",
            *(f"player-process?{R}&key={Q(k)}" for k in cards[:2]), f"player-molecules?{R}&i=0&n=5", f"process?path={Q(i.get('processes', '').split(':', 1)[-1])}&{R}", f"process-map?{R}&unique=1", f"process-reports?{R}",
            f"processes?{R}", f"reaction?id={rx}&{R}", f"reactions?id={met}&{R}", f"recorded?{R}", f"ribosomes?{R}", f"rnap-positions?{R}",
            f"run-molecule?id={prot}&{R}", f"run-order?{R}", "runs", "search?q=dnaA", "studies", f"tf-bound?{R}", f"tf-positions?{R}",
            f"tu-structure?id={tu}", f"tu-ticks?id={tu}&{R}", f"unique_pools?{R}&id={Q(i.get('unique', ''))}", "record-options", "replay", "comparisons",
            f"compare?with={Q(F['vs'])}&{R}", f"compare-measurements?b={other}&a={run}&{R}", f"contributions?id={prot}&{R}&b={other}", f"vs-entity?id={prot}&with={Q(F['vs'])}&{R}",
            f"replay-diff?{R}", "ask/runs", f"ask/signals?{R}"]
    sp = (ask(f"/api/run-molecule?id={prot}&{R}")[1] or {})
    species = next((str(s.get("species") or s.get("id")) for s in sp.get("species", []) if isinstance(s, dict)), "") if isinstance(sp, dict) else ""
    some.append(f"tick-trace?{R}&species={Q(species)}&tick=1")
    for d in F["lineages"][:1]:
        some += [f"lineage?dir={Q(d)}", f"lineage-columns?dir={Q(d)}", f"lineage-seeds?dir={Q(d)}", f"lineage-series?dir={Q(d)}&column=listeners__mass__cell_mass",
                 f"replay-plan?dir={Q(d)}&generation=2"]
    for x in some:
        ask("/api/" + x)
    ask("/api/ask/focus", {"run": F["run"], "page": "cell"})
    ask("/api/ask/check", {"text": "No numbers."})


def tools():
    def call(name, args):
        code, r = ask("/mcp", {"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": name, "arguments": args}})
        log.append({"group": "tools", "by": "tool", "method": "TOOL", "path": name, "status": code, "said": json.dumps(r)[:160]})
        return ((r or {}).get("result") or {}).get("structuredContent") or {} if isinstance(r, dict) else {}
    ask("/mcp", {"jsonrpc": "2.0", "id": 0, "method": "initialize", "params": {}})
    names = [t["name"] for t in ask("/mcp", {"jsonrpc": "2.0", "id": 0, "method": "tools/list"})[1]["result"]["tools"]]
    got = call("signals", {"run": F["run"]})
    field = next((str(x.get("field") or x.get("column")) for v in got.values() if isinstance(v, list) for x in v if isinstance(x, dict) and x.get("recorded", True)
                  and (x.get("field") or x.get("column"))), "listeners__mass__cell_mass")
    mol = F["ids"]["proteins"]
    args = {"runs": {}, "focus": {}, "summarize": {"run": F["run"], "field": field}, "compare": {"run_a": F["run"], "run_b": F["other"], "field": field},
            "source": {"run": F["run"], "field": field}, "check_answer": {"text": "No numbers."}, "changed_by": {"run": F["run"], "molecule": mol},
            "regulated_by": {"molecule": mol}, "causes": {"run": F["run"], "molecule": mol}, "parameter": {"name": F["ids"].get("parameters", "x").split(":", 1)[-1]},
            "plot": {"run": F["run"], "items": field}, "groups": {}, "contributions": {"run": F["run"], "compare_with": F["other"], "molecule": mol},
            "checks": {"run": F["run"]}}
    for n in names:
        if n != "signals":
            call(n, args.get(n, {}))


def find(x, key):
    """The first text under ``key``, or the first of a list of texts under it, anywhere in an answer."""
    if isinstance(x, dict):
        v = x.get(key)
        if isinstance(v, str) and v:
            return v
        if isinstance(v, list) and v and isinstance(v[0], str):
            return v[0]
        x = list(x.values())
    return next((got for v in x if isinstance(v, (dict, list)) for got in [find(v, key)] if got), None) if isinstance(x, list) else None


def comparisons():
    side = lambda x: {"lineage": x} if "/" in x else {"run": x}     # noqa: E731
    two = [F["run"], F["other"]] if F["other"] != F["run"] else (F["lineages"] + [F["run"]])[:2]
    if len(two) < 2 or two[0] == two[1]:
        two = [F["run"], F["run"]]                                  # one run only: refused as the same replicate twice, and logged so
    spec = {"name": "study 4", "groups": [{"name": "A", "samples": [side(two[0])]}, {"name": "B", "samples": [side(two[1])]}], "value": {"incomplete": True}}
    ask("/api/comparison", {"spec": spec})
    slug = (ask("/api/comparison", {"spec": spec, "save": True})[1] or {}).get("slug") or "study-4"
    ask("/api/comparison", {"spec": dict(spec, stats={"alpha": 0.01}), "save": True})                     # overwritten
    res = ask(f"/api/comparison?name={Q(slug)}")[1]
    (OUT / "comparison_keys.json").write_text(json.dumps({k: str(v)[:200] for k, v in res.items()} if isinstance(res, dict) else str(res)[:400], indent=0))
    sp = next(iter((res or {}).get("molecules") or []), None) if isinstance(res, dict) else None
    sp = sp or F["ids"]["proteins"] + "[c]"
    ask("/api/comparisons")
    ask(f"/api/comparison.csv?name={Q(slug)}")
    ask(f"/api/comparison-molecule?name={Q(slug)}&species={Q(sp)}")
    ask("/api/comparison-molecule", {"spec": spec, "species": sp})
    ask("/api/comparison-contributions", {"spec": spec, "species": sp})
    ask("/api/comparison-contributions", {"spec": spec, "summary": True})
    ask("/api/comparison", {"spec": dict(spec, name="study 4, kept"), "save": True})                      # stays
    ask("/api/comparison-delete", {"name": slug})


def wait_job(limit=5400):
    t = time.time()
    while time.time() - t < limit:
        s = ask("/api/replay")[1]
        log.pop()
        if s.get("state") != "running":
            return s
        time.sleep(5)
    return {"state": "still running"}


def record():
    ask("/api/record", {"name": "study4_s1", "seed": 1})
    log.append({"group": "record", "by": "script", "path": "(the job)", "status": 0, "said": json.dumps(wait_job())[:600]})


def condition():
    offer = ask("/api/record-options")[1]
    c = next((c["name"] for c in offer.get("conditions", []) if not c["own"] and not c["built"]), None)
    log.append({"group": "condition", "by": "script", "path": "(condition without a build)", "status": 0, "said": str(c)})
    if c:
        ask("/api/record", {"name": f"study4_{c}", "seed": 1, "condition": c})
        t = time.time()
        while time.time() - t < 1800:                               # until its build is there and the cell has been simulated for a minute
            s = ask("/api/replay")[1]
            log.pop()
            if s.get("state") != "running" or (s.get("sim_s") or 0) >= 60:
                break
            time.sleep(3)
        log.append({"group": "condition", "by": "script", "path": "(the job)", "status": 0, "said": json.dumps(s)[:600]})


def replay():
    d = next(x for x in F["lineages"] if "main_baseline_21gen_s0" in x)
    ask(f"/api/replay-plan?dir={Q(d)}&generation=2")
    ask("/api/replay", {"dir": d, "generation": 2, "mode": "exact"})
    ask("/api/replay", {"dir": d, "generation": 3, "mode": "exact", "queue": True})
    ask("/api/replay-unqueue", {"dir": d, "generation": 3})
    s = wait_job()
    log.append({"group": "replay", "by": "script", "path": "(the job)", "status": 0, "said": json.dumps(s)[:900]})
    name = s.get("name")
    if name:
        ask(f"/api/replay-diff?run={Q(name)}")
        shutil.copytree(M / "out/browser/runs" / name, OUT / name)   # for test 7, before the Explorer deletes it
        ask("/api/replay-delete", {"name": name})


def chat():
    ask("/api/chat/turn", {"prompt": "Which runs can you open?", "messages": [], "mode": "ask"}, {"Origin": f"http://127.0.0.1:{PORT}"}, timeout=300)


def stop():
    try:
        os.kill(proc.pid, signal.SIGTERM)
        proc.wait(20)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGTERM)
        proc.wait(20)


t0 = time.time()
began = time.strftime("%Y-%m-%d %H:%M:%S")
first, git0 = look(), status()
print("before:", len(first), "entries", round(time.time() - t0), "s", flush=True)
before = first
now = "start"
start()
try:
    settle()
    F = facts()
    (OUT / "facts.json").write_text(json.dumps(F, indent=1))
    for now in GROUPS:
        t = time.time()
        if now == "stop":
            stop()
        elif now != "start":
            globals()[now]()
            settle()
        after = look()
        groups[now] = dict(sort_out(diff(before, after)), seconds=round(time.time() - t))
        before = after
        print(now, {k: len(v) if isinstance(v, list) else v for k, v in groups[now].items()}, flush=True)
finally:
    if proc.poll() is None:
        stop()
last = look(full=True)
git1 = status()
refused = subprocess.run(["log", "show", "--start", began, "--style", "compact", "--predicate", 'sender == "Sandbox" AND eventMessage CONTAINS "file-write"'],
                         capture_output=True, text=True).stdout.splitlines()
refused = sorted({x.split("deny", 1)[-1].strip() for x in refused if "deny" in x and "file-write" in x})
spec = importlib.util.spec_from_file_location("check_coverage", HERE.parents[2] / "coverage/check_coverage.py")
cov = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cov)
listed = cov.from_code("8631d3e")
hit = {}
for x in log:
    p = urllib.parse.urlparse(x["path"]).path
    for r in listed["requests"]:
        if p == r or (r.endswith("/") and p.startswith(r)):
            hit.setdefault(r, set()).add(x["status"])
used = {x["path"] for x in log if x["by"] == "tool"}
res = {"model": a.model, "rehearsal": a.rehearse, "began": began, "groups_run": GROUPS, "whole_session": sort_out(diff(first, last)), "by_group": groups,
       "git_status_before": git0, "git_status_after": git1, "git_status_identical": git0 == git1, "writes_refused_by_the_sandbox": refused,
       "requests": {"listed": len(listed["requests"]), "answered": sorted(r for r, c in hit.items() if 200 in c or 202 in c),
                    "only_refused": {r: sorted(c) for r, c in sorted(hit.items()) if not c & {200, 202}}, "not_sent": sorted(listed["requests"] - hit.keys())},
       "tools_not_called": sorted(listed["chat_tools"] - used), "seconds": round(time.time() - t0)}
text = json.dumps(res, indent=1).replace(str(W), "<study>")
(OUT / "result.json").write_text(text)
(OUT / "log.jsonl").write_text("\n".join(json.dumps(x) for x in log))
w = res["whole_session"]
print("whole session: changed", len(w["changed"]), "removed", len(w["removed"]), "added in runs", len(w["added_in_existing_runs"]), "added outside", len(w["added_outside"]), "inside", w["added_inside"],
      "| git status identical", res["git_status_identical"], "| refused by the sandbox", len(refused), "| requests answered", len(res["requests"]["answered"]),
      "of", res["requests"]["listed"], "| seconds", res["seconds"])
