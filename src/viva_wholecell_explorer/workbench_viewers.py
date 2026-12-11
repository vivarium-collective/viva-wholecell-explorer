"""The Explorer in the vivarium workbench: its launcher (an analysis viewer) for any model it reads.

The workbench discovers a ``<package>.workbench_viewers`` module and calls ``get_viewers(ws_root)``
to list viewers (a row under Extensions in its sidebar, and a button on each run in its Simulations
table). This is the Explorer's own: it starts the Explorer on the workspace's model (a v2ecoli or
vEcoli checkout) and opens it at a run. A model's package can also hand it on from its own
``workbench_viewers`` (``explorer_viewer``), for a workbench that discovers only the workspace package.

It runs in the workbench's worker for the workspace, in the workspace's own environment.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional
from urllib.parse import quote

import yaml

from viva_wholecell_explorer import checkout as _checkout

#: where each model keeps its model build by default, and how to make one: as each model's builders
#: declare (viva_wholecell_explorer_builders.FAMILY_INFO)
DEFAULT_CACHE = {f: i["build"] for f, i in _checkout.FAMILY_INFO.items() if i.get("build")}
BUILD_HINT = {f: i["build_hint"] for f, i in _checkout.FAMILY_INFO.items() if i.get("build_hint")}


def _family(ws_root, entry=None) -> "str | None":
    """The model family of a workspace's model: one ``ui.explorer.models`` names (an installed package, or a
    checkout), else the workspace's own checkout."""
    if entry and entry.get("package"):
        return next((f for f, p in _checkout.FAMILY_PACKAGES.items() if p == entry["package"]), None)
    where = Path(ws_root) / entry["checkout"] if entry and entry.get("checkout") else Path(ws_root)
    return _checkout.family_of(where)


def _models(ws_root) -> list:
    """The models a workspace says the Explorer reads (``ui.explorer.models``): each an installed package
    (``package: <name>``, in the workspace's environment) or a checkout (``checkout: <path>``), with its build
    (``build: <path>``) if not where the model keeps it. The first opens; the rest are offered to compare."""
    ui = _ui_config(Path(ws_root))
    cfg = ui.get("explorer") or ui.get("molecule_browser") or {}
    return [m for m in (cfg.get("models") or []) if isinstance(m, dict) and (m.get("package") or m.get("checkout"))]


def _spec(ws_root, entry) -> str:
    """How the Explorer's command line names a model: ``package:<name>`` or the checkout's path."""
    if entry.get("package"):
        return f"package:{entry['package']}"
    return str((Path(ws_root) / entry["checkout"]).resolve())


def _model_name(ws_root) -> str:
    ms = _models(ws_root)
    return _checkout.FAMILY_NAMES.get(_family(ws_root, ms[0] if ms else None) or "", "model")


def _ui_config(ws_root: Path) -> dict:
    """The ``ui:`` block from the workspace's ``workspace.yaml`` (or {})."""
    try:
        ws = yaml.safe_load(
            (Path(ws_root) / "workspace.yaml").read_text(encoding="utf-8")
        ) or {}
    except Exception:
        return {}
    return ws.get("ui") or {}


def _study_dir(ws_root: Path, slug: str) -> Path:
    """Resolve a study's directory via the shared ``viva_workspace`` resolver,
    which honours the ``layout:`` remap in workspace.yaml and searches nested
    ``investigations/<inv>/studies/`` in addition to the flat ``studies/`` root.

    ``must_exist`` is left at its default (False): the caller (``ptools_launch``)
    guards on ``sd.is_dir()`` and returns its own 404, so a not-yet-existing slug
    should resolve to the canonical path rather than raise here."""
    from viva_workspace import study_dir as _sd
    return Path(_sd(ws_root, slug))


_MB_DEFAULT_PORT = 8334


def _explorer_settings(ws_root: Path) -> dict:
    """Which models, cache and port the Explorer uses for this workspace.

    The models: ``ui.explorer.models`` in workspace.yaml (an installed package or a checkout each; the first
    opens, the rest are offered to compare), else the workspace's own checkout. The cache is the first
    model's build, never guessed from runs: ``ui.explorer.cache`` (the older ``ui.molecule_browser`` key is
    still read), else the first model's ``build``, else where that model keeps one (as its builders declare);
    None when nothing says (a workspace with no model of its own, or an installed package whose Explorer
    finds its build itself). A fresh ParCa's cache is opened by setting it there. A run made from another
    cache shows as a variant of it.
    """
    ws_root = Path(ws_root)
    ui = _ui_config(ws_root)
    key = "explorer" if ui.get("explorer") else "molecule_browser"
    cfg = ui.get(key) or {}
    port = int(cfg.get("port") or _MB_DEFAULT_PORT)
    runs_dir = ws_root / (cfg.get("runs_dir") or "out/browser/runs")
    ms = _models(ws_root)
    first = ms[0] if ms else None
    cache = cfg.get("cache")
    source = f"workspace.yaml ui.{key}.cache"
    if not cache and first and first.get("build"):
        cache, source = first["build"], f"workspace.yaml ui.{key}.models"
    if not cache and not (first and first.get("package")):
        cache, source = DEFAULT_CACHE.get(_family(ws_root, first) or ""), "default"
        if cache and first and first.get("checkout"):
            cache = str(Path(first["checkout"]) / cache)
    cache_path = None if not cache else Path(cache) if Path(cache).is_absolute() else ws_root / cache
    return {"port": port, "cache": cache_path, "cache_source": source, "runs_dir": runs_dir,
            "model": _spec(ws_root, first) if first else str(ws_root.resolve()),
            "compare": [[_spec(ws_root, m)] + ([str(ws_root / m["build"])] if m.get("build") else []) for m in ms[1:]]}


def _explorer_up(port: int) -> bool:
    return _explorer_serving(port) is not None


def _explorer_serving(port: int) -> "Optional[str]":
    """The workspace the Explorer on ``port`` serves ("" if it does not say:
    an older Explorer); None when no Explorer answers there."""
    import json
    import urllib.request
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/meta", timeout=1.5) as r:
            if r.status != 200:
                return None
            return str(json.loads(r.read() or b"{}").get("serves_workspace") or "")
    except Exception:  # noqa: BLE001
        return None


def _explorer_get(port: int, path: str) -> dict:
    import json
    import urllib.request
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}{path}", timeout=1.5) as r:
            return json.loads(r.read() or b"{}") if r.status == 200 else {}
    except Exception:  # noqa: BLE001
        return {}


def _explorer_stale(port: int, ws_root=None) -> "tuple[bool, Optional[int], str]":
    """(stale, its pid, why not restarted). An Explorer started before the code on disk
    changed (a pull, a branch switch, an edit) keeps serving the old code; its
    /api/meta says which code it started with. It is restarted only when no replay is
    running or queued there -- stopping it would not stop the replay, but its queue
    and progress would be lost. The code is this workspace's model and the Explorer package's own."""
    from viva_wholecell_explorer.replays import code_fingerprint
    meta = _explorer_get(port, "/api/meta")
    started = meta.get("started") or {}
    now = code_fingerprint(ws_root)
    if not started.get("fingerprint") or not now or started["fingerprint"] == now:
        return False, None, ""          # current -- or an Explorer too old to say: left alone
    job = _explorer_get(port, "/api/replay")
    if job.get("state") == "running" or job.get("queue"):
        return True, None, "it is running older code, but a replay is running or queued there; restart it after"
    return True, started.get("pid"), ""


def _stop_explorer(port: int, pid: int) -> bool:
    """Stop the stale Explorer serving this workspace on ``port`` (its own pid, from its
    /api/meta), and wait for the port to free up."""
    import os
    import signal
    import time
    try:
        os.kill(int(pid), signal.SIGTERM)
    except (OSError, ValueError, TypeError):
        return False
    for _ in range(40):
        if not _explorer_up(port) and _port_free(port):
            return True
        time.sleep(0.25)
    return False


def _await_start(proc, is_up, log: Path, log_from: int, what: str, tries: int = 120) -> "Optional[str]":
    """Wait for a viewer just started (``proc``) to answer (``is_up()``). None once it does; else why
    not. A process that has exited will never answer: say so at once, with what it wrote to ``log``
    since ``log_from``, instead of waiting out every try. The launch runs in the workbench's single
    worker for this workspace, so a wait spent on a dead process holds every other workbench call
    (they then fail as EnvWorkerUnavailable)."""
    import time
    for _ in range(tries):
        if is_up():
            return None
        code = proc.poll()
        if code is not None and not is_up():
            return f"{what} exited as it started (exit code {code}): {_log_tail(log, log_from) or 'no output'}. Log: {log}"
        time.sleep(0.5)
    return f"{what} did not start; see {log}"


def _log_tail(log: Path, start: int, lines: int = 6) -> str:
    """The last few lines written to ``log`` from byte ``start`` on, as one line."""
    try:
        with open(log, "rb") as f:
            f.seek(start)
            text = f.read().decode("utf-8", "replace")
    except OSError:
        return ""
    kept = [x.strip() for x in text.splitlines() if x.strip() and not x.startswith("skipping ")]
    return " | ".join(kept[-lines:])[:800]


def _port_free(port: int) -> bool:
    import socket
    with socket.socket() as s:
        try:
            s.bind(("127.0.0.1", port))
            return True
        except OSError:
            return False


def _explorer_port(ws_root: Path, preferred: int) -> "tuple[int, bool]":
    """(port, already running) for this workspace's Explorer. An Explorer
    already serving this workspace is reused; one serving ANOTHER workspace
    (another checkout's, on the default port) is left alone, and the next free
    port is used, so the card never opens someone else's runs and model."""
    me = str(Path(ws_root).resolve())
    first_free = None
    for port in range(preferred, preferred + 20):
        who = _explorer_serving(port)
        if who and Path(who).resolve() == Path(me):
            return port, True
        if who is None and first_free is None and _port_free(port):
            first_free = port
    return (first_free if first_free is not None else preferred), False


def _explorer_applies(ws_root) -> bool:
    """Shown wherever the Explorer can be started: a cache is built, or this is a model
    checkout (v2ecoli or vEcoli) that can build one (the launch then says how). Hiding it
    until the cache existed left a new user no way to find it."""
    if _models(ws_root):                    # the workspace names the models it reads
        return True
    s = _explorer_settings(Path(ws_root))
    return bool(s["cache"]) and _checkout.has_build(s["cache"], Path(ws_root)) or _checkout.is_checkout(Path(ws_root))


def _runs_dbs(ws_root: Path, study: Optional[str]) -> list:
    """The runs.db files to look a run up in: the study's own, else every
    study's under the workspace."""
    if study:
        try:
            sd = _study_dir(ws_root, study)
        except Exception:  # noqa: BLE001 — viva_workspace missing: flat layout
            sd = Path(ws_root) / "workspace" / "studies" / study
        return [sd / "runs.db"] if (sd / "runs.db").exists() else []
    # study=None: every runs.db under the workspace. Layout-aware — studies may be
    # at ``workspace/studies`` or at the root (per workspace.yaml ``layout:``), so
    # scan the layout-resolved studies dir as well as ``workspace/`` and a flat
    # ``studies/``. The old code only globbed ``workspace/**/runs.db``, which found
    # nothing in a root-layout workspace and hid every run from the Explorer card.
    bases = [Path(ws_root) / "workspace", Path(ws_root) / "studies"]
    try:
        from viva_workspace import WorkspacePaths
        bases.insert(0, Path(WorkspacePaths.load(ws_root).studies))
    except Exception:  # noqa: BLE001 — viva_workspace missing: scan the conventions
        pass
    dbs: set = set()
    for base in bases:
        try:
            dbs.update(base.glob("**/runs.db"))
        except OSError:
            pass
    return sorted(dbs)


def find_run_output(ws_root, study: Optional[str], run: str) -> Optional[Path]:
    """Where a study run's output lives: its ``runs_meta`` row's ``out_dir``
    (from the registered run config) or ``emitter_path``; else ``out/<run>``.
    Opens runs.db read-only."""
    import json
    import sqlite3

    ws_root = Path(ws_root)
    for db in _runs_dbs(ws_root, study):
        try:
            con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
            try:
                row = con.execute("SELECT params_json, emitter_path FROM runs_meta WHERE run_id = ?",
                                  (run,)).fetchone()
            finally:
                con.close()
        except sqlite3.Error:
            continue
        if not row:
            continue
        params = json.loads(row[0] or "{}") if row[0] else {}
        for cand in (params.get("out_dir"), row[1]):
            if not cand:
                continue
            # A stored path may be absolute, relative to the runs.db's OWN dir
            # (emitter_path is written like ``../../out/<run>``), or relative to
            # the workspace root. Try each — resolving emitter_path only against
            # ws_root (the old behavior) left it pointing outside the workspace,
            # so runs never resolved and the Explorer listed nothing.
            cp = Path(cand)
            tries = [cp] if cp.is_absolute() else [db.parent / cand, ws_root / cand]
            for path in tries:
                if path.is_dir():
                    return path.resolve()
                if path.is_file() and path.parent.is_dir():   # emitter_path may name a file
                    return path.parent.resolve()
    fallback = ws_root / "out" / run
    return fallback.resolve() if fallback.is_dir() else None


def _explorer_target(ws_root: Path, s: dict, study, run) -> "tuple[str, Optional[str]]":
    """The part of the Explorer URL that opens this run, or an error."""
    if not run:
        return "", None
    if (s["runs_dir"] / run / "meta.json").exists():          # an Explorer recording / replay
        return f"?run={quote(run)}", None
    out = find_run_output(ws_root, study, run)
    if out is None:
        # the workbench's own list may know where it is (the run log, a store path); if its
        # data is not on this machine, the Explorer's All runs page says so for this run
        from viva_wholecell_explorer import workbench_runs as _wb
        r = next((x for x in _wb.workspace_runs(ws_root) if x["run_id"] == run), None)
        if r and r.get("lineages"):
            return _first_generation(r["lineages"][0]) or "#lineage=" + quote(r["lineages"][0], safe=""), None
        return "#runs=" + quote(run, safe=""), None
    return _first_generation(out) or "#lineage=" + quote(str(out), safe=""), None


def _first_generation(lineage) -> Optional[str]:
    """The Explorer address that opens a run on its home page with its first recorded generation
    (``?run=recorded:<lineage>:<generation>``, the name the Explorer gives it): the run toolbar
    then moves between generations, and to the whole lineage. None -- open its lineage page
    instead -- when the run kept only saved states (no generation to show without a replay; the
    lineage page says how) or names no generation."""
    from viva_wholecell_explorer import lineages as _lin, recorded as _rec
    try:
        meta = _lin.lineage_meta(lineage)
    except Exception:  # noqa: BLE001 -- an unreadable lineage: its lineage page says what is wrong
        return None
    if not meta or meta.get("kept") == "saved states only":
        return None
    gens = sorted(g["gen"] for g in meta.get("gens") or [] if isinstance(g.get("gen"), int))
    return "?run=" + quote(_rec.run_name(meta["name"], gens[0]), safe="") if gens else None


RUN_PREFIX = "run:"          # older cards passed a run as study="run:<id>"; still read back (and model
                             # packages' own launchers build rows with it)
NO_STUDY = "(no study)"      # workbench_runs' name for runs no study registered


def _explorer_targets(ws_root) -> list:
    """One row per study with a run the Explorer can open on this machine, for the Explorer's
    run picker in the workbench.

    A row's ``study`` is the study's slug, as the workbench's viewer contract has it: Open sends
    it, ``_explorer_launch`` opens the Explorer's All runs page at that study (every run is still
    there, so another run is one click away), and the workbench's Explore card links back to the
    study. A study none of whose runs' output is here (run elsewhere, or cleared) is left off, as
    the Pathway Tools card leaves off studies with no exported files: the Explorer would show only
    its run names. All runs still lists it. Runs no study registered, Explorer recordings and
    replays are reached from the Explorer's front page (the picker's no-run choice), not listed here.
    """
    from viva_wholecell_explorer import workbench_runs as _wb
    studies: dict = {}
    for r in _wb.workspace_runs(Path(ws_root)):
        name = r.get("study")
        if not name or name == NO_STUDY:
            continue
        st = studies.setdefault(name, {"investigation": None, "runs": set(), "here": set()})
        st["investigation"] = st["investigation"] or r.get("investigation")
        st["runs"].add(r["run_id"])
        if r.get("lineages"):
            st["here"].add(r["run_id"])
    rows = []
    for name in sorted(studies):
        st = studies[name]
        n, k = len(st["runs"]), len(st["here"])
        if not k:
            continue
        detail = " · ".join(x for x in (
            st["investigation"], f"{n} run{'' if n == 1 else 's'}", f"{k} on this machine") if x)
        rows.append({"study": name, "label": name, "detail": detail})
    return rows


# A run's state as the picker's detail line says it: two to four words. The Explorer's All runs page,
# which a run that cannot open is opened on, says why at length and what to do.
_RUN_STATUS = {"opens": "on this machine", "on disk, not readable here": "not readable",
               "nothing recorded": "nothing written"}


def _run_status(r: dict) -> str:
    if r.get("lineages"):
        return "on this machine"
    data = r.get("data") or "not on this machine"
    return _RUN_STATUS.get(data, data)


def _explorer_run_rows(ws_root) -> list:
    """One row per run in the workspace, so the Explorer card's picker offers EVERY
    compatible simulation — not only the studies with on-machine output that
    ``_explorer_targets`` returns. Open opens the run's lineage page when its output
    is on this machine; otherwise the Explorer's All runs page at that run, which
    says why there is nothing to open ("not on this machine" / "no output
    recorded"; see ``_explorer_target``). Sorted with on-machine runs first so the
    menu preselects a directly-openable one.

    A row names its run as ``ref`` ("run:<id>") and has no ``study``: the workbench's
    Explore-tab card launches the picked row with ``study or ref`` only (never ``run``),
    so a row carrying its study opened that study's All runs page, not the run picked.
    The study is still named in ``detail``. (The list card sends ``run`` when there is
    no ``study``; ``_explorer_launch`` reads both forms back to the same run.)"""
    from viva_wholecell_explorer import workbench_runs as _wb
    rows = []
    for r in _wb.workspace_runs(Path(ws_root)):
        rid = r.get("run_id")
        if not rid:
            continue
        study = r.get("study")
        study = None if (not study or study == NO_STUDY) else study
        here = bool(r.get("lineages"))
        label = rid.rsplit(".", 1)[-1] or rid    # strip any dotted module prefix
        detail = " · ".join(x for x in (study, r.get("investigation"), _run_status(r)) if x)
        rows.append({"run": rid, "ref": RUN_PREFIX + rid, "label": label,
                     "detail": detail, "_here": here})
    rows.sort(key=lambda x: (not x["_here"], x["label"], x["run"]))
    return [{k: v for k, v in row.items() if k != "_here"} for row in rows]


def _explorer_card_rows(ws_root) -> list:
    """The Explorer's rows in the workbench's run picker: EVERY run in the workspace (so any
    compatible simulation can be opened straight from it). The Explorer's front page, with no run,
    is the picker's own first choice ("(default — no run)"); a study-level All runs page is
    reachable from there. Was one-row-per-on-machine-study, which hid every run when no study's
    output was local."""
    return _explorer_run_rows(ws_root)


def _explorer_runs(ws_root) -> list:
    """Every run the workbench lists, by run id, for the workbench's ``runs`` key: each gets
    the Explorer's button in the Runs tab and in its study's Simulations table, as the run's
    other actions are offered on every run. The button opens the run's lineage page when its
    output is on this machine; otherwise the Explorer's All runs page at that run, which says
    why there is nothing to open ("not on this machine", "no output recorded"); see
    ``_explorer_target``.

    Plain ids, not scoped to a study: the workbench's run log keys runs by id (unique per
    workspace), and its study name for a run can be an older slug than the study folder's
    (a renamed study), which a study-scoped entry would fail to match."""
    from viva_wholecell_explorer import workbench_runs as _wb
    return sorted({r["run_id"] for r in _wb.workspace_runs(Path(ws_root)) if r.get("run_id")})


def _explorer_launch(ws_root, study=None, run=None, ctx=None) -> dict:
    """Return the Explorer's URL, starting it (detached) if it is not running.

    From the run picker: a study row (``study`` only) opens the All runs page at that
    study, and no row (the picker's no-run choice) opens the Explorer's front page. From a run row
    in a study's Simulations table (``run`` set): an Explorer recording or replay
    opens directly; any other run opens its lineage page, which lists the
    generations already replayed and how to replay the rest.

    ``"proxy": True`` lets a workbench that can host a viewer serve the Explorer
    under its own address (the page requests its API relative to itself, so it
    works there and on its own port alike); an older workbench ignores the key.
    """
    import subprocess
    import sys

    ws_root = Path(ws_root)
    if run == "model:" or study == "model:":              # the front-page row older cards offered
        study = run = None
    if study and str(study).startswith(RUN_PREFIX):        # an older card's run row
        run, study = run or str(study)[len(RUN_PREFIX):], None
    s = _explorer_settings(ws_root)
    if study and not run:                                  # a study row: All runs, at that study
        suffix, err = "#runs=&study=" + quote(str(study), safe=""), None
    else:
        suffix, err = _explorer_target(ws_root, s, study, run)
    if err:
        return {"error": err, "status": 404}
    port, running = _explorer_port(ws_root, s["port"])
    s = dict(s, port=port)
    url = f"http://127.0.0.1:{port}/" + suffix
    if running:
        # one started before the code changed serves the old code: restart it, unless busy
        stale, pid, why = _explorer_stale(port, ws_root)
        if not stale or not pid:
            return {"url": url, "proxy": True, **({"note": f"The Whole-Cell Explorer ({_model_name(ws_root)}) was not restarted: {why}."} if why else {})}
        if not _stop_explorer(port, pid):
            # stopped, but its port is not free yet: start the new one on the next free port,
            # rather than returning the address of the one just stopped
            port, running = _explorer_port(ws_root, s["port"])
            s = dict(s, port=port)
            url = f"http://127.0.0.1:{port}/" + suffix
            if running:
                return {"url": url, "proxy": True}
    ms = _models(ws_root)
    installed_first = bool(ms and ms[0].get("package"))
    if s["cache"] is None and not installed_first:
        return {"error": "this workspace names no model for the Explorer: it is not a model's checkout, and its "
                         "workspace.yaml has no ui.explorer.models (or ui.explorer.cache). Name the model it reads "
                         "there (see the Explorer's README, Using the Explorer in a workspace).", "status": 404}
    if s["cache"] is not None and not _checkout.has_build(s["cache"], Path(ws_root)):
        py = ".venv/bin/python" if (Path(ws_root) / ".venv" / "bin" / "python").exists() else (sys.executable or "python")
        hint = BUILD_HINT.get(_family(ws_root, ms[0] if ms else None) or "", "the model's own build step, writing to {cache}")
        return {"error": f"no model build at {s['cache']} (from {s['cache_source']}). Build it first, "
                         f"in {Path(ws_root).resolve()}: {hint.format(py=py, cache=s['cache'])}, "
                         "then open the Explorer again.",
                "status": 404}
    log = ws_root / "out" / "browser" / "server.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    log_from = log.stat().st_size if log.exists() else 0
    with open(log, "ab") as fh:
        proc = subprocess.Popen(
            # the Explorer (its own package) reads this workspace's model: its code builds what
            # the Explorer shows of it, in the workspace's own environment
            [sys.executable, "-m", "viva_wholecell_explorer"] + (["--cache", str(s["cache"])] if s["cache"] else [])
            + ["--model-repo", s["model"]]
            + [x for c in s["compare"] for x in ["--compare-with", *c]] + [
             "--port", str(s["port"]), "--runs-dir", str(s["runs_dir"]),
             "--workspace", str(Path(ws_root).resolve())],     # its studies' runs, for the run registry
            cwd=str(ws_root), stdout=fh, stderr=subprocess.STDOUT,
            start_new_session=True)
    # the first start may build the name index
    why = _await_start(proc, lambda: _explorer_up(s["port"]), log, log_from, f"the Whole-Cell Explorer ({_model_name(ws_root)})")
    return {"url": url, "proxy": True} if why is None else {"error": why, "status": 503}



#: the Explorer's id among the workbench's viewers (its UID: ``<package>::wholecell-explorer``). It was
#: ``molecule-browser`` before 0.2: a link or a pinned panel that named that opens it again from the sidebar.
VIEWER_ID = "wholecell-explorer"


def explorer_viewer(ws_root) -> dict:
    """The Explorer's launcher, as the workbench's analysis-viewer contract has it."""
    return {
        "id": VIEWER_ID,
        "icon": "molecule",
        # one name in the sidebar whatever the model: the model is on its badge inside, and a workspace
        # that compares models reads more than one
        "title": "Whole-Cell Explorer",
        "description": (
            "Browse the model's species, reactions, regulation and parameters, "
            "each with its source. For recorded runs, break down each molecule's "
            "count into the processes that produced and consumed it over time."
        ),
        "kind": "launcher",
        # One row per run in the run picker. (No ``requires``: the workbench's capability tags come
        # from a run's store, which multigen run folders -- the runs the Explorer can replay -- never
        # get; declaring one only adds a "needs ..." badge.) The runs it can open are listed instead
        # (``runs``), for the per-run buttons; a workbench without that key ignores it.
        "targets": _explorer_card_rows,
        "runs": _explorer_runs,
        "applies": _explorer_applies,
        "launch": _explorer_launch,
    }


def get_viewers(ws_root) -> list:
    """The viewers this package contributes to the workbench: the Explorer."""
    return [explorer_viewer(ws_root)]
