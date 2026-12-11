"""Check the Whole-Cell Explorer works for a new user -- not for whoever developed it.

It starts the Explorer the way a new user's would be started (the README, or the
workbench card): no recorded runs, a fresh name index, on a free port. Then it
checks, and prints, each of:

1. every model page with no run (search, a molecule, a reaction, a process, every
   category table, Measurements, media, All runs);
2. with ``--workspace``: a workbench run whose output is on this machine opens by
   generation, and its pages load;
3. unless ``--no-record``: a short run recorded while the Explorer is open is
   picked up without a restart, and its pages load.

Exit status 1 if anything failed. Nothing outside a temporary folder is written
(the cache must exist: ``.venv/bin/python scripts/build_cache.py``).

    .venv/bin/python -m viva_wholecell_explorer.check_server [--cache out/cache] [--workspace .] [--no-record]
"""
from __future__ import annotations

import argparse
import json
import os
import socket
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

RESULTS: list = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{f'  ({detail})' if detail else ''}", flush=True)
    return ok


def get(base, path, timeout=300):
    try:
        with urllib.request.urlopen(base + path, timeout=timeout) as r:
            body = r.read()
            return r.status, (json.loads(body) if r.headers.get_content_type() == "application/json" else body.decode())
    except urllib.error.HTTPError as e:
        try:
            return e.code, json.loads(e.read())
        except Exception:                  # noqa: BLE001
            return e.code, None
    except Exception as e:                 # noqa: BLE001 -- a refused or timed-out request is a failure
        return None, str(e)


def free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def q(x) -> str:
    return urllib.parse.quote(str(x), safe="")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cache", default="out/cache")
    p.add_argument("--workspace", action="append", default=[], help="a workspace whose workbench runs to open")
    p.add_argument("--no-record", action="store_true", help="skip recording a run (about a minute)")
    p.add_argument("--duration", type=float, default=30.0, help="seconds of cell time to record")
    a = p.parse_args(argv)
    cache = Path(a.cache)
    if not (cache / "simData.cPickle").exists():
        print(f"No cache at {cache}. Build it first: .venv/bin/python scripts/build_cache.py")
        return 1
    tmp = Path(tempfile.mkdtemp(prefix="explorer-check-"))
    runs_dir, index_dir = tmp / "runs", tmp / "index"
    runs_dir.mkdir()
    port = free_port()
    base = f"http://127.0.0.1:{port}"
    cmd = [sys.executable, "-m", "viva_wholecell_explorer", "--cache", str(cache), "--port", str(port),
           "--runs-dir", str(runs_dir), "--index-dir", str(index_dir)]
    for w in a.workspace:
        cmd += ["--workspace", str(Path(w).resolve())]
    log = open(tmp / "explorer.log", "wb")
    srv = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, PYTHONUNBUFFERED="1"))
    print(f"Explorer: {base}  (no recorded runs; a fresh index in {index_dir})", flush=True)
    try:
        for _ in range(600):
            if get(base, "/api/meta", timeout=2)[0] == 200:
                break
            if srv.poll() is not None:
                print((tmp / "explorer.log").read_text(encoding="utf-8")[-3000:])
                return check("the Explorer starts", False, "it exited") and 1
            time.sleep(0.5)
        if not check("the Explorer starts", get(base, "/api/meta")[0] == 200):
            return 1

        print("\n1. The model, with no run")
        code, page = get(base, "/")
        check("the page", code == 200 and 'id="q"' in str(page))
        code, s = get(base, "/api/search?q=dnaA")
        check("search", code == 200 and s["results"], f"{len(s['results']) if code == 200 else code} results")
        top = s["results"][0]["id"] if code == 200 and s["results"] else "PD03831"
        check("a molecule's page", get(base, f"/api/entity?id={q(top)}")[0] == 200, top)
        code, c = get(base, "/api/catalog?kind=counts")
        check("the landing counts", code == 200 and c.get("proteins"), "" if code == 200 else str(code))
        stale = code == 200 and c.get("catalog_unavailable")
        if stale:            # by design: the model's processes and its list of measurements need the build
            print(f"  NOTE  the cache is out of date ({stale.get('message', '')[:80]}): processes and Measurements"
                  f" are left out until it is rebuilt: {stale.get('fix') or '.venv/bin/python scripts/build_cache.py'}")
        for kind in ("metabolites", "proteins", "complexes", "tus", "tfs", "reactions", "processes", "unique", "parameters"):
            if stale and kind == "processes":
                print("  SKIP  the processes table (the cache is out of date)")
                continue
            code, t = get(base, f"/api/catalog?kind={kind}&size=2")
            ok = code == 200 and t.get("total", 0) > 0
            check(f"the {kind} table", ok, f"{t.get('total')} rows" if code == 200 else str(code))
            if ok and kind == "reactions":
                check("a reaction's page", get(base, f"/api/reaction?id={q(t['rows'][0]['id'])}")[0] == 200)
            if ok and kind == "processes":
                pid = str(t["rows"][0]["id"]).split(":", 1)[-1]
                check("a process's page", get(base, f"/api/process?path={q(pid)}")[0] == 200, pid)
        code, m = get(base, "/api/measurements")
        if stale:
            check("Measurements answers", code == 200, "the model's list needs a rebuilt cache")
        else:
            check("Measurements", code == 200 and m.get("areas"), f"{sum(x['n_fields'] for x in m['areas'])} fields" if code == 200 else str(code))
        check("media", get(base, "/api/media")[0] == 200)
        code, r = get(base, "/api/runs")
        check("no runs yet", code == 200 and r["runs"] == [])

        if a.workspace:
            print("\n2. A workbench run, opened by generation")
            for _ in range(300):                       # the workbench's run list is read in the background
                code, st = get(base, "/api/studies")
                if code == 200 and not st.get("reading"):
                    break
                time.sleep(2)
            runs = [r for g in st.get("investigations", []) for s_ in g["studies"] for v in s_["variants"] for r in v["runs"]]
            usable = [(r, lin) for r in runs for lin in r["lineages"] if lin.get("kept") not in (None, "saved states only") and lin.get("gens")]
            check("All runs lists the workspace's runs", code == 200 and not st.get("reading"),
                  f"{len(runs)} runs, {len(usable)} with output here")
            if usable:
                r, lin = usable[0]
                name = f"recorded:{lin['name']}:{lin['gens'][0]}"
                get(base, f"/api/meta?run={q(name)}")
                listed = any(x["name"] == name for x in get(base, "/api/runs")[1]["runs"])
                check("its generation opens", listed, name)
                for path in ("/api/cell", "/api/recorded"):
                    code, _ = get(base, f"{path}?run={q(name)}")
                    check(f"  {path} for it", code == 200, str(code))
                code, m = get(base, f"/api/measurements?run={q(name)}")
                n = sum(x["n_recorded"] for x in m["areas"]) if code == 200 else 0
                check("  its measurements, as recorded", code == 200 and m.get("run") == name and n > 0, f"{n} recorded")
            else:                                        # nothing to open yet is not a failure
                print("  SKIP  opening a generation: no workbench run has output on this machine yet")

        if not a.no_record:
            print(f"\n3. A run recorded while the Explorer is open ({a.duration:g} s of cell time)")
            out = runs_dir / "check-run"
            from viva_wholecell_explorer import builders, checkout
            from viva_wholecell_explorer.replays import model_python       # recorded by the model's code, as the Explorer does
            repo = checkout.find(cache) or checkout.default()
            rec = subprocess.run([model_python(repo), "-m", "viva_wholecell_explorer.ledger", "--cache", str(cache),
                                  "--out", str(out), "--duration", str(a.duration)],
                                 cwd=str(repo), env=builders.job_env(repo, Path(tmp) / "jobs"),
                                 capture_output=True, text=True)
            if check("the run records", rec.returncode == 0 and (out / "meta.json").exists(),
                     "" if rec.returncode == 0 else rec.stdout[-300:] + rec.stderr[-300:]):
                code, r = get(base, "/api/runs")
                names = [x["name"] for x in r["runs"]] if code == 200 else []
                check("it appears without a restart", "check-run" in names, ", ".join(names))
                for path in ("/api/cell", "/api/recorded", "/api/process-map", "/api/run-molecule?id=PD03831"):
                    sep = "&" if "?" in path else "?"
                    code, _ = get(base, f"{path}{sep}run=check-run")
                    check(f"  {path.split('?')[0]} for it", code == 200, str(code))
    finally:
        srv.terminate()
        try:
            srv.wait(10)
        except subprocess.TimeoutExpired:
            srv.kill()
        log.close()
    failed = [n for n, ok, _ in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(failed)} passed, {len(failed)} failed" + (f": {', '.join(failed)}" if failed else ""))
    print(f"(log and temporary files: {tmp})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
