"""Local HTTP server for the v2ecoli Explorer.

    python -m v2ecoli.browser --cache out/cache_main_9d146009_minimal

Endpoints (all GET, JSON):
    /api/meta                 index provenance (cache, sim_data hash, medium)
    /api/search?q=..&limit=N  ranked candidates for a free-text query
    /api/entity?id=..         one molecule: names, kind, compartments, counts
    /api/reactions?id=..      every reaction it takes part in or catalyses
    /api/runs                 recorded ledger runs available
    /api/run-molecule?id=..&run=..   count over time and what changed it, per species
    /api/run-order?run=..            the usual sequence of process calls in a tick
    /api/tick-trace?run=..&species=..&tick=N   one species' count through one tick
    /api/process?path=..&run=..      one process: contract, wiring, shared stores, run activity
    /api/process-map?run=..&exclude=A,B&only=X&unique=1   who feeds whom, through shared pools
"""
from __future__ import annotations

import argparse
import json
import os
import math
import sys
import threading
import traceback
import webbrowser
from functools import partial
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from v2ecoli.browser.name_index import REACTION_TYPES, NameIndex, load_or_build
from v2ecoli.browser import catalog as catalog_mod
from v2ecoli.browser import process_catalog
from v2ecoli.browser import regulation as regulation_mod
from v2ecoli.browser import anomalies
from v2ecoli.browser import lineages as lineages_mod
from v2ecoli.browser import measurements as measurements_mod
from v2ecoli.browser import differences as differences_mod
from v2ecoli.browser import behaviour as behaviour_mod
from v2ecoli.browser import stores as stores_mod
from v2ecoli.browser import workbench_runs as wb_runs
from v2ecoli.browser import recorded as recorded_mod
from v2ecoli.browser import replays as replay_jobs
from v2ecoli.browser import run_view
from v2ecoli.browser.run_view import ExchangeFluxes, MetabolismFluxes, ReactionRates, RunLedger, discover_runs

STATIC = Path(__file__).parent / "static"
_ENV_LOCK = threading.Lock()
LINEAGE_ROOTS = [Path("out")]          # where multigen lineages are looked for (--lineages-dir)
SEEN_LINEAGES: set = set()             # lineages opened by path (e.g. from another worktree's workbench)
WORKSPACES: list = []                  # workspaces whose studies' runs the Explorer lists (--workspace)


def _python_hint() -> str:
    """How to name this Python in a hint: the project's .venv when that is what runs, else the
    interpreter itself (conda, uv run, a system Python)."""
    venv = Path.cwd() / ".venv" / "bin" / "python"
    try:
        if venv.exists() and Path(sys.executable).resolve() == venv.resolve():
            return ".venv/bin/python"
    except OSError:
        pass
    return sys.executable or "python"


def known_workspaces() -> list:
    """The workspaces to read studies from: those given, this checkout's, and the
    workspace of every lineage opened by path (another worktree's studies)."""
    out = list(WORKSPACES)
    for p in [Path.cwd()] + [Path(d) for d in sorted(SEEN_LINEAGES)]:
        ws = wb_runs.workspace_of(p)
        if ws is not None:
            out.append(ws)
    return list(dict.fromkeys(Path(w).resolve() for w in out))


def run_registry(wait: bool = True) -> list:
    """Every workbench run in the known workspaces. With ``wait=False``, only the
    workspaces already read (the rest are read in the background)."""
    wss = known_workspaces()
    if wait:
        return wb_runs.registry(wss)
    wb_runs.warm(wss)
    out = []
    for ws in wss:
        got = wb_runs.cached(ws)
        # not read yet: the studies' runs.db alone (quick), until the full list is in
        out += got if got is not None else [dict(r, data="opens" if r["lineages"] else "not on this machine")
                                            for r in wb_runs.study_runs(ws)]
    return out
SEEN_FILE: "Path | None" = None        # kept on disk, so a shared ?run=recorded:... link works after a restart


def _remember_lineage(d: Path):
    if d in SEEN_LINEAGES:
        return
    SEEN_LINEAGES.add(d)
    if SEEN_FILE is None:
        return
    try:                                   # temp-write then move: never truncate the live file
        SEEN_FILE.parent.mkdir(parents=True, exist_ok=True)
        tmp = SEEN_FILE.with_suffix(".tmp")
        tmp.write_text(json.dumps(sorted(str(x) for x in SEEN_LINEAGES), indent=1))
        tmp.replace(SEEN_FILE)
    except OSError:
        pass


def _load_seen_lineages(path: Path):
    global SEEN_FILE
    SEEN_FILE = path
    try:
        for x in json.loads(path.read_text()):
            if Path(x).is_dir():
                SEEN_LINEAGES.add(Path(x))
    except (OSError, ValueError):
        pass


class _skip_cache_verify:
    """Build a run's model from its own cache even when this checkout's code
    has moved on (the model's documented switch for cross-version work). Only
    for the caches runs were made from: the Explorer's own --cache keeps the
    strict check, so a stale default still tells the user to rebuild it."""

    def __enter__(self):
        _ENV_LOCK.acquire()
        self._old = os.environ.get(replay_jobs.SKIP_VERIFY)
        os.environ[replay_jobs.SKIP_VERIFY] = "1"

    def __exit__(self, *exc):
        if self._old is None:
            os.environ.pop(replay_jobs.SKIP_VERIFY, None)
        else:
            os.environ[replay_jobs.SKIP_VERIFY] = self._old
        _ENV_LOCK.release()


class Model:
    """Everything that describes one ParCa cache: the name index, the process
    catalog and the regulation table. Loaded on first use, once."""

    def __init__(self, cache, index_dir="out/browser", flat_dir=None, index=None,
                 catalog=None, regulation=None, allow_stale=False):
        self.cache = Path(cache).resolve()
        self.allow_stale = allow_stale
        self.index_dir, self.flat_dir = index_dir, flat_dir
        self._index = index
        self._catalog_fn, self._regulation_fn = catalog, regulation
        self._lock = threading.Lock()
        self._cat = self._reg = None

    @property
    def index(self) -> NameIndex:
        with self._lock:
            if self._index is None:
                self._index = load_or_build(self.cache, index_dir=self.index_dir, flat_dir=self.flat_dir)
            return self._index

    catalog_error = None

    def catalog(self):
        """The process catalog. It builds the baseline composite, so a cache the
        current code rejects (StaleCacheError after main moved on) cannot give
        one; then an empty stand-in is returned and ``catalog_error`` says why,
        so everything that only borrows from the catalog (flags, settings,
        counts) keeps working and the pages can say what to do."""
        if self._catalog_fn is not None:
            return self._catalog_fn()
        with self._lock:
            if self._cat is None:
                try:
                    if self.allow_stale:
                        with _skip_cache_verify():
                            self._cat = process_catalog.load_or_build(self.cache, index_dir=self.index_dir)
                    else:                      # never while a run's model has the switch on
                        with _ENV_LOCK:
                            self._cat = process_catalog.load_or_build(self.cache, index_dir=self.index_dir)
                except Exception as e:            # noqa: BLE001 -- any build failure degrades the same way
                    traceback.print_exc()
                    msg = str(e).strip().splitlines()[0] if str(e).strip() else type(e).__name__
                    stale = type(e).__name__ == "StaleCacheError"
                    self.catalog_error = {
                        "kind": "stale_cache" if stale else "build_failed",
                        "message": f"{type(e).__name__}: {msg}",
                        "fix": f"{_python_hint()} scripts/build_cache.py" if stale else None,
                        "cache": str(self.cache)}
                    self._cat = {"processes": {}, "flags": {}, "unavailable": self.catalog_error}
            return self._cat

    def regulation(self):
        if self._regulation_fn is not None:
            return self._regulation_fn()
        with self._lock:
            if self._reg is None:
                self._reg = regulation_mod.load_or_build(self.cache, index_dir=self.index_dir)
            return self._reg

    def warm(self):
        """Build everything in the background so the first page is fast."""
        def go():
            for f in (lambda: self.index, self.catalog, self.regulation):
                try:
                    f()
                except Exception as exc:          # a cache that cannot load reports on use
                    print(f"  model {self.cache.name}: {type(exc).__name__}: {exc}")
        threading.Thread(target=go, daemon=True).start()


class Models:
    """One Model per cache directory; runs recorded from a different cache get
    that cache's model, so names and indices always match the run."""

    def __init__(self, default: Model):
        self.default = default
        self._by_cache = {default.cache: default}
        self._lock = threading.Lock()

    def for_cache(self, cache) -> Model:
        key = Path(cache).resolve()
        with self._lock:
            m = self._by_cache.get(key)
            if m is None:
                m = self._by_cache[key] = Model(key, self.default.index_dir, self.default.flat_dir,
                                                allow_stale=True)
                m.warm()
            return m


class RunRegistry(dict):
    """The recorded runs the Explorer lists, by name. ``refresh()`` picks up
    runs recorded (or replayed) after the server started, so a finished replay
    appears without a restart; models for new caches are warmed as they come."""

    def __init__(self, dirs=(), extra=(), models: "Models | None" = None):
        super().__init__()
        self.dirs = [Path(d) for d in dirs]
        self.models = models
        self._lock = threading.Lock()
        runs = [RunLedger(d) for d in extra]
        for d in self.dirs:
            runs += discover_runs(d)
        self._add(runs)

    def _add(self, runs):
        # newest recorder format first, so the default run carries order data
        for r in sorted(runs, key=lambda r: (-r.version, r.name)):
            if r.name not in self:
                self[r.name] = r
                cache = r.meta.get("cache_dir")
                if self.models is not None and cache and (Path(cache) / "simData.cPickle").exists() and \
                        Path(cache).resolve() != self.models.default.cache:
                    self.models.for_cache(r.meta["cache_dir"])

    def open_recorded(self, name: str):
        """A generation opened from its lineage's own output (no replay),
        by its ``recorded:<experiment>:<gen>`` name; added on first use, so
        it is then listed like any run."""
        if name in self or recorded_mod.parse_name(name) is None:
            return self.get(name)
        root = (Path(self.models.default.index_dir) if self.models is not None else Path("out/browser")) / "recorded"
        try:
            r = recorded_mod.open_recorded(name, discover_lineages(LINEAGE_ROOTS, self), root)
            if r is None:
                # any lineage the workbench lists (All runs, the compare menu), not only those seen here
                exp = recorded_mod.parse_name(name)[0]
                for p in dict.fromkeys(p for x in run_registry(wait=False) for p in x.get("lineages") or []):
                    m = lineages_mod.lineage_meta(p)
                    if m is not None and m["name"] == exp:
                        r = recorded_mod.open_recorded(name, [{"name": exp, "path": p}], root)
                        _remember_lineage(Path(p).resolve())
                        break
        except Exception:              # a lineage that cannot be opened: not found
            traceback.print_exc()
            return None
        if r is not None:
            with self._lock:
                self._add([r])
        return r

    def refresh(self):
        with self._lock:
            new = []
            for d in self.dirs:
                if not d.exists():
                    continue
                for meta in d.glob("*/meta.json"):
                    if meta.parent.name not in self and (meta.parent / "ledger.npz").exists():
                        try:
                            new.append(RunLedger(meta.parent))
                        except Exception:     # a run still being written: next time
                            continue
            self._add(new)
        return self


def _run_flags(r) -> list:
    """What is unusual about a recorded run (see anomalies.run_flags)."""
    log = anomalies.replay_log(r.dir.parent, r.name) if hasattr(r, "dir") else None
    flags = anomalies.run_flags(r.meta, log, replay_jobs.cache_check(r.meta.get("cache_dir")))
    # a generation opened from its lineage also carries what the lineage summary flags for it
    have = {f["code"] for f in flags}
    return flags + [f for f in getattr(r, "gen_flags", []) if f["code"] not in have]


def install_store_reader(models: "Models") -> None:
    """Let the Explorer read any emitter's output: zarr stores and sqlite
    databases are converted once (stores.py) into parquet lineages under the
    index folder, naming listener fields and molecules from the default model."""
    state: dict = {}

    def read(path, run_id=None):
        if "fl" not in state:
            try:
                cat = models.default.catalog()
            except Exception:                    # noqa: BLE001 -- without it, fields keep their own names
                cat = {}
            fields = cat.get("listener_fields")
            if not fields:                       # the model cannot be built (a stale cache): the newest
                import glob                      # catalog this Explorer saved; field names rarely change
                for f in sorted(glob.glob(str(Path(models.default.index_dir) / "process_catalog_*_v*.json")),
                                key=os.path.getmtime, reverse=True):
                    try:
                        fields = json.loads(Path(f).read_text()).get("listener_fields")
                    except (OSError, ValueError):
                        fields = None
                    if fields:
                        break
            if not fields:                       # none saved: build it once, tolerating the stale cache,
                try:                             # only to read the listener field names
                    with _skip_cache_verify():
                        fields = process_catalog.load_or_build(models.default.cache,
                                                               index_dir=models.default.index_dir).get("listener_fields")
                except Exception:                # noqa: BLE001 -- then fields keep their own names
                    traceback.print_exc()
            state["fl"] = stores_mod.field_listener_map(fields or [])
            state["ids"] = stores_mod.cache_bulk_ids(models.default.cache)
        dest = Path(models.default.index_dir) / "converted"
        done = stores_mod.converted_lineages(path, dest, sim_id=run_id)
        if done is not None:                      # converted already, from this version: no waiting
            return done
        key = str(Path(path).resolve())
        if stores_mod.still_being_written(path):  # a run still writing it: left until it settles
            wb_runs.STORE_STATUS[key] = "still being written"
            return []
        if wb_runs.STORE_STATUS.get(key, "").startswith(("converting", "failed")):
            return []
        wb_runs.STORE_STATUS[key] = "converting"

        def work():                               # in the background: no page waits on a conversion
            try:
                stores_mod.readable_lineages(path, dest, state["fl"], state["ids"], sim_id=run_id)
                wb_runs.STORE_STATUS.pop(key, None)
            except Exception as e:                # noqa: BLE001 -- said on the run, not only in the log
                traceback.print_exc()
                wb_runs.STORE_STATUS[key] = f"failed: {type(e).__name__}: {str(e).splitlines()[0][:160] if str(e) else ''}"
            wb_runs.forget()                      # the run lists read it again, converted
        threading.Thread(target=work, daemon=True).start()
        return []
    wb_runs.STORE_READER = read


def _stores_under(root: Path, depth: int = 5) -> list:
    """zarr stores and sqlite emitter databases under a folder, up to ``depth``
    folders down (a workflow writes out/<experiment>/zarr/<lineage>.zarr). It
    does not look inside a store, a lineage's history, or hidden folders."""
    root = Path(root)
    if not root.is_dir():
        return []
    found = []
    base = len(root.parts)
    for d, dirs, files in os.walk(root, followlinks=False):
        here = Path(d)
        keep = []
        for x in dirs:
            if x.endswith(".zarr"):
                found.append(here / x)                       # a store: listed, not entered
            elif not x.startswith(".") and x != "history" and not x.startswith(("generation=", "agent_id=")):
                keep.append(x)
        dirs[:] = keep if len(here.parts) - base < depth else []
        found += [here / f for f in files if f == "composite-runs.db"]
    return found


def discover_lineages(roots, runs: dict) -> list:
    """Every lineage the Explorer can show, any layout (lineages.py) and any
    emitter (a zarr store or sqlite database, converted once): under ``roots``,
    opened by path before, or the source of a replay. Each opens its page,
    where a generation is opened or replayed."""
    found = []
    for root in roots:
        found += lineages_mod.find_lineages(Path(root))
        for st in _stores_under(Path(root)):
            found += [Path(p) for p in wb_runs.lineages_at(st)]
    # the sqlite emitter's default database: <workspace>/.pbg/composite-runs.db
    for ws in known_workspaces():
        db = Path(ws) / ".pbg" / "composite-runs.db"
        if db.is_file():
            found += [Path(p) for p in wb_runs.lineages_at(db)]
    found += [Path(d) for d in sorted(SEEN_LINEAGES)]
    for r in runs.values():
        src = (r.meta.get("replay") or {}).get("source_run")
        if src and Path(src).is_dir():
            found.append(Path(src).resolve())
    out, seen = [], set()
    for d in found:
        d = Path(d).resolve()
        if d in seen:
            continue
        seen.add(d)
        meta = lineages_mod.lineage_meta(d)
        if meta is None:
            continue
        replayed = sorted(g for g in ((r.meta.get("replay") or {}).get("generation") for r in runs.values()
                                      if Path((r.meta.get("replay") or {}).get("source_run") or "/-").resolve() == d)
                          if g is not None)
        gf = anomalies.generation_flags(meta["gens"], meta["max_min"])
        out.append({"path": str(d), "name": meta["name"], "label": meta["label"], "layout": meta["layout"],
                    "variant": meta["variant"], "seed": meta["seed"],
                    "flagged": sorted(g for g, f in gf.items() if any(x["level"] == "warn" for x in f)),
                    "generations": len(meta["gens"]) or meta["cfg"].get("generations"),
                    "cache_dir": meta["cache_dir"], "replayed": replayed})
    return sorted(out, key=lambda x: x["name"])


def _studies_view(reg: list) -> list:
    """The workbench's runs by investigation, study and variant, for the All runs
    page. What can be opened on this machine comes first at every level."""
    chains = wb_runs.chains(reg)
    # worktrees of one repo share its committed run records: one row per (study, run),
    # the copy whose data is on this machine kept
    best: dict = {}
    for r in reg:
        k = (r["study"], r["run_id"])
        if k not in best or (r["lineages"] and not best[k]["lineages"]):
            best[k] = dict(r, workspaces=sorted({*best.get(k, {}).get("workspaces", []), r["workspace"]}))
        else:
            best[k]["workspaces"] = sorted({*best[k]["workspaces"], r["workspace"]})
    reg = list(best.values())
    studies: dict = {}
    for r in reg:
        st = studies.setdefault(r["study"], {"workspace": r["workspace"], "study": r["study"],
                                                               "title": r["study_title"], "variants": {},
                                                               "investigation": None})
        st["investigation"] = st["investigation"] or r.get("investigation")
        lins = []
        for p in r["lineages"]:
            m = lineages_mod.lineage_meta(p)
            if m is not None:
                lins.append({"path": p, "label": m["label"], "kept": m["kept"], "generations": len(m["gens"]),
                             "name": m["name"], "gens": [g["gen"] for g in m["gens"]]})
        st["variants"].setdefault(r["variant"] or "(no variant named)", []).append({
            "run_id": r["run_id"], "seed": r["seed"], "status": r["status"], "note": r["note"],
            "start_gen": r["start_gen"], "generations": r["generations"], "lineages": lins,
            "data": r.get("data"), "store_path": r.get("store_path"), "emitter": r.get("emitter"),
            "investigation": r.get("investigation"), "config": r.get("config") or {},
            "chain": len(chains.get(r["out"], [])) if r.get("out") else 0, "started_at": r.get("started_at")})
    here = lambda x: 0 if x["lineages"] else 1                      # noqa: E731 -- on this machine first
    out = []
    for st in studies.values():
        vs = [{"variant": v, "n_readable": sum(1 for x in rs if x["lineages"]),
               "runs": sorted(rs, key=lambda x: (here(x), str(x["seed"]), x["start_gen"] or 0, x["run_id"]))}
              for v, rs in st["variants"].items()]
        vs.sort(key=lambda x: (x["n_readable"] == 0, x["variant"]))
        out.append(dict(st, variants=vs, n_runs=sum(len(v["runs"]) for v in vs),
                        n_readable=sum(v["n_readable"] for v in vs),
                        investigation=st["investigation"] or "(no investigation)"))
    out.sort(key=lambda x: (x["n_readable"] == 0, x["study"]))
    return out


def _unregistered_view(reg: list, runs: dict) -> list:
    """Lineages on this machine (under out/, opened by path, replayed) that no
    workbench run points to -- listed too, so All runs has every lineage."""
    known = {p for r in reg for p in r.get("lineages", [])} | {r["out"] for r in reg if r.get("out")}
    rows = []
    for x in discover_lineages(LINEAGE_ROOTS, runs):
        if x["path"] in known:
            continue
        m = lineages_mod.lineage_meta(x["path"])
        gs = [g["gen"] for g in (m or {}).get("gens", [])]
        rows.append({"run_id": x["label"], "seed": x.get("seed"), "status": None, "note": None,
                     "start_gen": min(gs) if gs else None, "generations": len(gs) or None,
                     "lineages": [{"path": x["path"], "label": x["label"], "kept": (m or {}).get("kept"),
                                   "generations": len(gs), "name": x["name"], "gens": gs}],
                     "data": "opens", "store_path": None, "emitter": None, "investigation": None,
                     "config": {}, "chain": 0, "started_at": None})
    if not rows:
        return []
    return [{"workspace": str(Path.cwd()), "study": "lineages on this machine", "title": "not in any study",
             "investigation": "(not in a study)", "n_runs": len(rows), "n_readable": len(rows),
             "variants": [{"variant": "lineages under out/ and opened by path", "n_readable": len(rows),
                           "runs": sorted(rows, key=lambda r: r["run_id"])}]}]


def _investigations_view(studies: list) -> list:
    """Studies grouped by investigation; investigations with runs on this machine first."""
    inv: dict = {}
    for st in studies:
        g = inv.setdefault(st["investigation"], {"investigation": st["investigation"], "studies": []})
        g["studies"].append(st)
    out = []
    for g in inv.values():
        g["n_runs"] = sum(s["n_runs"] for s in g["studies"])
        g["n_readable"] = sum(s["n_readable"] for s in g["studies"])
        out.append(g)
    out.sort(key=lambda g: (g["n_readable"] == 0, g["investigation"] in ("(no investigation)", "(not in a study)"),
                            g["investigation"]))
    return out


def lineage_info(path, runs: dict) -> dict:
    """A lineage, any layout: its config, generations (with flags), what it
    kept per tick, which generations can be replayed (runner lineages with saved
    states), and the replays already made from it. A folder holding several
    lineages (a workflow sweep) lists them instead."""
    d = Path(path).resolve()
    if not d.is_dir():
        return {"error": f"no run folder at {path}"}
    meta = lineages_mod.lineage_meta(d)
    if meta is None:
        inside = lineages_mod.container_lineages(d)
        if len(inside) == 1:
            return lineage_info(inside[0]["path"], runs)
        if inside:
            for x in inside:
                _remember_lineage(Path(x["path"]))
            return {"container": True, "path": str(d), "name": d.name, "lineages": inside}
        return {"error": f"{d} holds no multigeneration output the Explorer can read"}
    _remember_lineage(d)
    cfg, sj = meta["cfg"], meta["summary"]
    runner = meta["layout"] == "runner"
    completed = sj.get("generations_completed")
    states = sorted(int(p.stem[3:]) for p in (d / "gen_dills").glob("gen*.dill") if p.stem[3:].isdigit()) \
        if runner else []
    start = int(cfg.get("start_gen", 1) or 1)
    # generation N starts from gen{N-1}.dill; the first from the cache, or from the saved state of
    # the run it resumes (resume_dill), which must still be on disk
    resume = cfg.get("resume_dill")
    start_state = replay_jobs.resolve_run_path(resume, d) if resume else None
    start_missing = bool(resume) and not start_state.exists()
    replayable = sorted(({start} if not start_missing else set()) | {g + 1 for g in states}) if runner else []
    # only generations the run itself made: there is no original to check beyond
    last = start + int(completed) - 1 if completed else (max(states) if states else None)
    if last is not None:
        replayable = [g for g in replayable if g <= last]
    replays = []
    for r in runs.values():
        rp = r.meta.get("replay") or {}
        if rp.get("source_run") and Path(rp["source_run"]).resolve() == d:
            c = rp.get("check") or {}
            replays.append({"name": r.name, "generation": rp.get("generation"),
                            "divided": r.meta.get("divided"), "simulated_s": r.meta.get("simulated_s"),
                            "division_error": rp.get("division_error"),
                            "flags": _run_flags(r),
                            "identical": c.get("identical") if c.get("compared") else None,
                            "check": c})
    replays.sort(key=lambda x: x["generation"] or 0)
    gflags = anomalies.generation_flags(meta["gens"], meta["max_min"])
    try:
        rel = d.relative_to(Path.cwd())
    except ValueError:
        rel = d
    cache = replay_jobs.resolve_cache(cfg.get("cache_dir"), d, cfg.get("out_dir")) if cfg.get("cache_dir") else None
    reg = run_registry(wait=False)
    wrun = wb_runs.run_for(d, reg)
    chain = []
    if wrun is not None:
        by_out = {r["out"]: r for r in reg if r.get("out")}
        for seg in wb_runs.chains(reg).get(wrun["out"], []):
            sr = by_out.get(seg, {})
            sm = lineages_mod.lineage_meta(seg)
            gs = [g["gen"] for g in (sm or {}).get("gens", [])]
            chain.append({"path": seg, "run_id": sr.get("run_id"), "current": seg == wrun["out"],
                          "first": min(gs) if gs else sr.get("start_gen"), "last": max(gs) if gs else None,
                          "readable": sm is not None})
    if wrun is not None and not cache and wrun.get("cache_dir"):
        cache = replay_jobs.resolve_cache(wrun["cache_dir"], d, None)
    return {
        "study": ({k: wrun.get(k) for k in ("study", "study_title", "variant", "note", "status", "run_id", "workspace")}
                  if wrun else None),
        "chain": chain,
        "path": str(d), "name": d.name, "run_name": meta["name"], "label": meta["label"], "layout": meta["layout"],
        "experiment_id": meta["experiment_id"], "variant": meta["variant"],
        "seed": meta["seed"], "cache_dir": cfg.get("cache_dir"), "perturbations": meta["perturbations"],
        "generations": cfg.get("generations") or len(meta["gens"]), "history": meta["kept"], "saved_states": states,
        "replayable": replayable, "replays": replays, "is_lineage": True,
        "converted_from": meta.get("converted_from"),
        "start_state_missing": str(resume) if start_missing else None, "start_gen": start,
        "command": f"python scripts/replay_generation.py --run {rel} --generation {{N}}" if runner else None,
        "max_min": meta["max_min"],
        "kept_kind": meta["kept"],
        "opened": sorted((r.generation, r.name) for r in runs.values()
                         if isinstance(r, recorded_mod.RecordedRun) and r.lineage == d),
        "gens": [dict({k: g.get(k) for k in ("gen", "duration_min", "wall_seconds", "divided",
                                              "final_dry_mass_fg")}, flags=gflags.get(g.get("gen"), []))
                 for g in meta["gens"]],
        "code": replay_jobs.code_check(((cfg.get("run_identity") or {}).get("code") or {}).get("commit"))
                if runner else None,
        "cache_check": replay_jobs.cache_check(str(cache)) if cache else None,
        "cache_unknown": cache is None,
    }


class Handler(BaseHTTPRequestHandler):
    def __init__(self, *args, models: "Models", runs: dict | None = None,
                 jobs: "replay_jobs.ReplayJobs | None" = None, **kwargs):
        self.jobs = jobs
        self.models = models
        # an empty RunRegistry is falsy (a dict): keep it, so runs recorded or opened later are
        # added to it -- a new user starts with none, and then nothing opened (#895 follow-up)
        self.runs = runs if runs is not None else {}
        self._use(models.default)
        super().__init__(*args, **kwargs)

    def log_message(self, fmt, *args):   # keep the terminal quiet
        pass

    def _send(self, status, body: bytes, ctype: str):
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj, status=200):
        # JSON has no Infinity / NaN; Python writes them anyway and the browser then
        # rejects the whole reply. Send them as null instead (cleaned only when present).
        try:
            body = json.dumps(obj, allow_nan=False)
        except ValueError:
            body = json.dumps(_finite(obj), allow_nan=False)
        self._send(status, body.encode(), "application/json")

    def _use(self, model: "Model"):
        self.model = model
        self.index = model.index
        self.catalog = model.catalog          # callables, built lazily
        self.regulation = model.regulation

    def do_GET(self):
        # One guard for every endpoint: a handler that raises (a stale cache,
        # a failed composite/catalog build, a bad id) returns a JSON 500 with
        # the message instead of resetting the connection, so the UI can show
        # what went wrong. Without this the client just sees a dropped request.
        try:
            self._route()
        except BrokenPipeError:
            raise
        except Exception as e:
            traceback.print_exc()
            try:
                self._json({"error": f"{type(e).__name__}: {e}"}, 500)
            except Exception:
                pass

    def do_POST(self):
        try:
            url = urlparse(self.path)
            if url.path != "/api/replay":
                return self._json({"error": "not found"}, 404)
            n = int(self.headers.get("Content-Length") or 0)
            try:
                body = json.loads(self.rfile.read(n) or b"{}")
            except ValueError:
                return self._json({"error": "body is not JSON"}, 400)
            if self.jobs is None:
                return self._json({"error": "this Explorer was started without a runs folder"}, 501)
            try:
                gen = int(body.get("generation"))
            except (TypeError, ValueError):
                return self._json({"error": "generation must be a number"}, 400)
            if hasattr(self.runs, "refresh"):
                self.runs.refresh()
            info = lineage_info(body.get("dir", ""), self.runs)
            if "error" in info:
                return self._json(info, 404)
            self._json(*self.jobs.start(info, gen))
        except BrokenPipeError:
            raise
        except Exception as e:
            traceback.print_exc()
            self._json({"error": f"{type(e).__name__}: {e}"}, 500)

    def _route(self):
        url = urlparse(self.path)
        qs = {k: v[0] for k, v in parse_qs(url.query).items()}
        # a request about a run is answered from the model of the cache that run used
        if qs.get("run") and qs["run"] not in self.runs and hasattr(self.runs, "refresh"):
            self.runs.refresh()
            if qs["run"] not in self.runs and hasattr(self.runs, "open_recorded"):
                self.runs.open_recorded(qs["run"])
        run = self.runs.get(qs.get("run", ""))
        if run is not None:
            # a run whose cache is gone is shown with the Explorer's own model (and flagged)
            cache = run.meta.get("cache_dir")
            ok = bool(cache) and (Path(cache) / "simData.cPickle").exists()
            self._use(self.models.for_cache(cache) if ok else self.models.default)
        if url.path in ("/", "/index.html"):
            self._send(200, (STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
        elif url.path == "/api/meta":
            # which workspace this Explorer serves, so a launcher can tell it from another one
            self._json(dict(self.index.meta, serves_workspace=str(WORKSPACES[0].resolve()) if WORKSPACES
                            else str(Path.cwd().resolve())))
        elif url.path == "/api/search":
            try:
                limit = max(1, min(int(qs.get("limit", 12)), 50))
            except ValueError:
                limit = 12
            q = qs.get("q", "")
            results = self.index.search(q, limit)
            procs = []
            # Process matches need the composite catalog, which builds the
            # baseline (and so validates the cache). If that fails, still return
            # the molecule/reaction matches we already have rather than failing
            # the whole search.
            if self.catalog is not None and len(q.strip()) >= 3:
                try:
                    proc_hits = process_catalog.search(self.catalog(), q)
                except Exception:
                    traceback.print_exc()
                    proc_hits = []
                for p in proc_hits:
                    procs.append({"id": "process:" + p["path"], "name": p["label"], "kind": "process",
                                  "process_kind": p["kind"], "in_model": True, "in_medium": False,
                                  "n_reactions": 0, "total_count": 0, "compartments": [],
                                  "matched": {"how": "process", "text": p["process_class"].rsplit(".", 1)[-1],
                                              "exact": True}})
            rx_strong, rx_weak = [], []
            qs_ = q.strip()       # an id: has - or _, or is all capitals (ATPSYN), not 'alaT'
            id_like = any(ch in qs_ for ch in "-_") or (qs_.isupper() and len(qs_) >= 4)
            for tier, rid, how in self.index.search_reactions(q):
                r = self.index.reactions[rid]
                item = {"id": "reaction:" + rid, "name": self.index.reaction_text(rid), "kind": "reaction",
                        "reaction_type": REACTION_TYPES.get(r["type"], r["type"]), "in_model": True,
                        "in_medium": False, "n_reactions": 0, "total_count": 0, "compartments": [],
                        "rid": rid, "catalysts": [self.index.entries.get(c.split("[")[0], {}).get("short", c)
                                                  for c in r["catalysts"]][:3],
                        "matched": {"how": "reaction id" if how == rid else how,
                                    "text": rid if how == rid else
                                    (", ".join(self.index.entries.get(c.split("[")[0], {}).get("name", c)
                                               for c in r["catalysts"]) if how == "enzyme" else q),
                                    "exact": tier == 0}}
                if tier == 1 and not id_like:
                    continue          # 'alaT' inside MALATE is not a reaction match
                (rx_strong if tier <= 1 else rx_weak).append(item)
            # a process whose name starts with the query is usually what it means: list it first;
            # other process matches follow the molecules. A reaction-id query puts its
            # reactions next, otherwise reactions follow molecules
            ql = q.strip().lower()
            p_first = [x for x in procs if x["name"].lower().startswith(ql)]
            p_rest = [x for x in procs if x not in p_first]
            cols = self._search_columns(q, qs) if len(ql) >= 3 else []
            self._json({"q": q, "results": p_first + rx_strong + results[:3] + cols + results[3:] + p_rest + rx_weak})
        elif url.path == "/api/reactions":
            eid = qs.get("id", "")
            if eid not in self.index.entries:
                self._json({"error": "unknown id"}, 404)
            else:
                self._json(self._reactions(eid, qs))
        elif url.path == "/api/runs":
            if hasattr(self.runs, "refresh"):
                self.runs.refresh()
            out = []
            for r in self.runs.values():
                cache = Path(r.meta["cache_dir"]).resolve()
                out.append(dict(r.summary(), model=cache.name,
                                model_default=cache == self.models.default.cache,
                                cache_exists=(cache / "simData.cPickle").exists(),
                                cache_check=replay_jobs.cache_check(str(cache)),
                                flags=_run_flags(r),
                                generation=r.meta.get("generation", 1),
                                replay=r.meta.get("replay")))
            self._json({"runs": out, "lineages": discover_lineages(LINEAGE_ROOTS, self.runs)})
        elif url.path == "/api/run-molecule":
            self._json(*self._run_molecule(qs))
        elif url.path == "/api/run-order":
            run = self._run(qs)
            if run is None or not run.has_order:
                self._json({"error": "run has no order data"}, 404)
            else:
                self._json(dict(run.order(), run=run.name))
        elif url.path == "/api/tick-trace":
            run = self._run(qs)
            sp = qs.get("species", "")
            if run is None or not run.has_order or sp not in run.species_index:
                self._json({"error": "unknown run/species or no order data"}, 404)
            else:
                try:
                    tick = int(qs.get("tick", 0))
                except ValueError:
                    tick = 0
                self._json(run.tick_trace(sp, tick))
        elif url.path == "/api/process":
            self._json(*self._process(qs))
        elif url.path == "/api/process-map":
            run = self._run(qs)
            if run is None:
                self._json({"error": "no recorded runs"}, 404)
            elif not hasattr(run, "process_map"):
                self._json({"error": "the process map needs a replay of this generation",
                            "needs_replay": True, "run": run.summary()}, 404)
            else:
                split = lambda k: {x for x in qs.get(k, "").split(",") if x}
                m = run.process_map(exclude=split("exclude"), only=split("only") or None,
                                    unique=qs.get("unique", "1") != "0")
                for l in m["links"]:
                    for sp in l["species"]:
                        b = sp["species"].rsplit("[", 1)[0]
                        sp["id"] = b
                        sp["name"] = self.index.entries.get(b, {}).get("short", b)
                self._json(dict(m, run=run.summary()))
        elif url.path == "/api/processes":
            cat = self.catalog() if self.catalog else {"processes": {}}
            self._json({"processes": [{k: p[k] for k in ("path", "label", "kind", "process_class")}
                                      for p in cat["processes"].values()],
                        "unavailable": cat.get("unavailable")})
        elif url.path == "/api/catalog":
            if qs.get("format") == "csv":
                self._catalog_csv(qs)
            else:
                self._json(*self._catalog(qs))
        elif url.path == "/api/media":
            self._json(*self._media(qs))
        elif url.path == "/api/cell":
            self._json(*self._cell(qs))
        elif url.path == "/api/differences":
            self._json(*self._differences(qs))
        elif url.path == "/api/measurements":
            # every listener measurement the model declares or the open run recorded, by area
            try:
                cat = self.catalog() if self.catalog else None
            except Exception:                  # noqa: BLE001 -- without the catalog: what the run recorded
                cat = None
            run = self._run(qs)
            rec = None
            if run is not None:
                v, code = self._recorded(qs)
                rec = v if code == 200 else None
            self._json(dict(measurements_mod.measurements(cat, rec), run=run.name if run else None,
                            kept=getattr(run, "kept", None) if run is not None else None))
        elif url.path == "/api/recorded":
            self._json(*self._recorded(qs))
        elif url.path == "/api/molecule-recorded":
            # what the selected run recorded about this entity (its counts, listeners naming it)
            run = self._run(qs)
            eid = qs.get("id", "")
            v = run_view.entity_series(run, eid, self.index, self.regulation() if self.regulation else None) \
                if run is not None and eid in self.index.entries else None
            if v is None:
                self._json({"error": "nothing recorded about this in this run"}, 404)
            else:
                e = self.index.entries[eid]
                self._json(dict(v, run=run.name, name=e.get("short") or e.get("name") or eid))
        elif url.path == "/api/replay":
            if self.jobs is None:
                self._json({"state": "unavailable"})
            else:
                if self.jobs.status().get("state") == "done" and hasattr(self.runs, "refresh"):
                    self.runs.refresh()
                self._json(self.jobs.status())
        elif url.path == "/api/lineage-columns":
            d = Path(qs.get("dir", "")).resolve()
            if lineages_mod.lineage_meta(d) is None:
                self._json({"error": "not a lineage"}, 404)
            else:
                meta = lineages_mod.lineage_meta(d)
                self._json({"columns": [{"column": c, "label": lb, "unit": u, "group": run_view.column_group(c)}
                                        for c, lb, u in run_view.lineage_columns(d)],
                            # a full history has every molecule's count: any molecule can be followed too
                            "molecules": meta["kept"] == "full history"})
        elif url.path == "/api/lineage-seeds":
            d = Path(qs.get("dir", "")).resolve()
            if lineages_mod.lineage_meta(d) is None:
                self._json({"error": "not a lineage"}, 404)
            else:
                self._json(wb_runs.seed_set(d, run_registry(wait=False)))
        elif url.path == "/api/lineage-series":
            d = Path(qs.get("dir", "")).resolve()
            col = qs.get("column", "")
            meta = lineages_mod.lineage_meta(d) if d.is_dir() else None
            # a molecule (bulk:<species>) is asked of any lineage: its series says when it was not kept
            ok = meta is not None and (col in {c for c, _, _ in run_view.lineage_columns(d)}
                                       or (col.startswith("bulk:") and meta["kept"] in ("full history", "distilled")))
            if not ok:
                self._json({"error": "unknown lineage or column"}, 404)
            else:
                dirs = [d]
                if qs.get("chain") == "1":           # every segment of the lineage this run continues
                    reg = run_registry(wait=False)
                    wrun = wb_runs.run_for(d, reg)
                    segs = wb_runs.chains(reg).get(wrun["out"], []) if wrun else []
                    dirs = [Path(x) for x in segs if lineages_mod.lineage_meta(x) is not None] or [d]
                key = (tuple(str(x) for x in dirs), col)
                v = self._lin_cache.get(key)
                if v is None:
                    v = self._lin_cache[key] = run_view.chain_series(dirs, col)
                self._json(v)
        elif url.path == "/api/studies":
            reg = run_registry(wait=False)
            sv = _studies_view(reg) + _unregistered_view(reg, self.runs)
            self._json({"workspaces": [str(w) for w in known_workspaces()], "studies": sv,
                        "investigations": _investigations_view(sv), "reading": wb_runs.busy()})
        elif url.path == "/api/lineage":
            if hasattr(self.runs, "refresh"):
                self.runs.refresh()
            info = lineage_info(qs.get("dir", ""), self.runs)
            self._json(info, 404 if "error" in info else 200)
        elif url.path == "/api/reaction":
            self._json(*self._reaction(qs))
        elif url.path == "/api/expression":
            self._json(*self._expression(qs))
        elif url.path == "/api/entity":
            e = self.index.entity(qs.get("id", ""))
            self._json(e if e else {"error": "unknown id"}, 200 if e else 404)
        else:
            self._json({"error": "not found"}, 404)


    def _run(self, qs):
        return self.runs.get(qs.get("run", "")) or next(iter(self.runs.values()), None)

    # ---- which molecules came out differently from the compared run (recorded counts)
    _means_cache: dict = {}
    _behav_cache: dict = {}

    def _means(self, run):
        m = self._means_cache.get(run.name)
        if m is None:
            m = self._means_cache[run.name] = behaviour_mod.species_means(run)
        return m

    _lin_means: dict = {}

    def _lineage_means(self, path):
        p = Path(path).resolve()
        changed = max([x.stat().st_mtime for x in [p / "distilled.pq", *p.glob("generation=*")] if x.exists()]
                      or [0.0])
        key = (str(p), changed)                    # a lineage still growing is read again
        m = self._lin_means.get(key)
        if m is None:
            store = Path(self.models.default.index_dir) / "means" if self.models is not None else None
            m = (behaviour_mod.lineage_species_means_saved(str(p), changed, store) if store is not None
                 else behaviour_mod.lineage_species_means(str(p)))
            self._lin_means[key] = m
        return m

    def _behaviour_lineages(self, qs):
        """In a Multigeneration or Multiseed view: this lineage (its variant's
        seeds) against the compared variant's (?vsl=<lineage>&seeds=1)."""
        run = self._run(qs)
        mine = getattr(run, "lineage", None) or ((run.meta.get("replay") or {}).get("source_run") if run else None)
        other = qs.get("vsl")
        if not mine or not other or lineages_mod.lineage_meta(other) is None:
            return None
        seeds = qs.get("seeds") == "1"
        reg = run_registry(wait=False)
        set_of = lambda d: [x["path"] for x in wb_runs.seed_set(d, reg)["seeds"]] if seeds else [str(Path(d).resolve())]  # noqa: E731
        A, B = set_of(mine) or [str(mine)], set_of(other) or [str(other)]
        stamp = lambda xs: tuple(max([q.stat().st_mtime for q in Path(x).glob("generation=*")] or [0.0]) for x in xs)  # noqa: E731
        key = ("lineages", tuple(A), tuple(B), stamp(A), stamp(B))
        hit = self._behav_cache.get(key)
        if hit is None:
            # every seed of both sides read at once: a long full history takes seconds each
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=min(8, len(A) + len(B))) as pool:
                got = list(pool.map(self._lineage_means, [*A, *B]))
            ma = [m for m in got[:len(A)] if m]
            mb = [m for m in got[len(A):] if m]
            diff, n = behaviour_mod.compare_sets(ma, mb) if ma and mb else ({}, 0)
            label = (lineages_mod.lineage_meta(other) or {}).get("label") or Path(other).name
            hit = self._behav_cache[key] = (behaviour_mod.by_entity_sets(diff, self.index),
                                            qs.get("vslabel") or label, n, len(ma), len(mb))
        return hit

    def _behaviour(self, qs):
        if qs.get("vsl"):
            got = self._behaviour_lineages(qs)
            return None if got is None else got[:3] + ({"mode": "seeds" if qs.get("seeds") == "1" else "lineage",
                                                         "n_mine": got[3], "n_ref": got[4]},)
        run = self._run(qs)
        name = qs.get("cmp", "")
        ref = self.runs.get(name) or (self.runs.open_recorded(name) if hasattr(self.runs, "open_recorded") else None)
        if run is None or ref is None or ref.name == run.name:
            return None
        key = (run.name, ref.name)
        hit = self._behav_cache.get(key)
        if hit is None:
            diff, n = behaviour_mod.compare(self._means(run), self._means(ref))
            hit = self._behav_cache[key] = (behaviour_mod.by_entity(diff, self.index), ref.name, n)
        return hit + ({"mode": "generation", "n_mine": 1, "n_ref": 1},)

    # ---- what differs between the open run and a reference (main's model, or another run)
    _diff_cache: dict = {}

    def _model_of(self, run):
        cache = run.meta.get("cache_dir") if run is not None else None
        ok = bool(cache) and (Path(cache) / "simData.cPickle").exists()
        return self.models.for_cache(cache) if ok else self.models.default

    @staticmethod
    def _perturbations(run) -> dict:
        """What the run changed when it started: its lineage's config, else the run's own record."""
        if run is None:
            return {}
        d = getattr(run, "lineage", None) or (run.meta.get("replay") or {}).get("source_run")
        meta = lineages_mod.lineage_meta(d) if d else None
        got = (meta or {}).get("perturbations") or run.meta.get("perturbations") or {}
        if not got and d:
            w = wb_runs.run_for(d, run_registry(wait=False))
            got = (w or {}).get("perturbations") or {}
        return {str(k): v for k, v in got.items()}

    def _differences(self, qs):
        run = self._run(qs)
        if run is None or self.models is None:
            return {"error": "no recorded runs"}, 404
        ref_name = qs.get("ref") or "main"
        ref_run = None if ref_name == "main" else (self.runs.get(ref_name) or
                                                   (self.runs.open_recorded(ref_name) if hasattr(self.runs, "open_recorded") else None))
        if ref_name != "main" and ref_run is None:
            return {"error": f"no run {ref_name!r}"}, 404
        # a run whose model build is not on this machine cannot be compared: say so, rather than
        # silently comparing the Explorer's own model with itself ("same model")
        for r_ in (run, ref_run):
            c_ = r_.meta.get("cache_dir") if r_ is not None else "-"
            if r_ is not None and not (c_ and (Path(c_) / "simData.cPickle").exists()):
                return {"error": f"the model build of {r_.name} is not on this machine, so how it was set up "
                                 "cannot be compared", "no_model": True}, 404
        ma, mb = self._model_of(run), (self._model_of(ref_run) if ref_run is not None else self.models.default)
        same_model = Path(ma.cache).resolve() == Path(mb.cache).resolve()
        key = (str(Path(ma.cache).resolve()), str(Path(mb.cache).resolve()))
        model = self._diff_cache.get(key)
        if model is None:
            if same_model:
                model = {"species_new": [], "species_removed": [], "reactions_new": [], "reactions_removed": [],
                         "inputs": [], "refit": [], "refit_small": {}}
            else:
                try:
                    model = differences_mod.model_diff(ma.index, ma.regulation(), mb.index, mb.regulation(), catalog_mod)
                except Exception as e:           # noqa: BLE001 -- a model that cannot be read: said, not hidden
                    traceback.print_exc()
                    return {"error": f"could not compare the models: {type(e).__name__}: {e}"}, 500
            self._diff_cache[key] = model
        reg_b = mb.regulation()
        basal = {differences_mod.entity_of(t["id"]): t.get("basal_prob") for t in reg_b.get("tus") or []}
        perts = differences_mod.perturbation_diff(self._perturbations(run),
                                                  self._perturbations(ref_run) if ref_run is not None else {}, basal)
        # a transcription unit's knob also shows on its genes' proteins
        reg_a = ma.regulation()
        mono_of = {}
        for mid, m in (reg_a.get("monomers") or {}).items():
            mono_of.setdefault(m.get("cistron"), []).append(mid)
        tu_by_id = {differences_mod.entity_of(t["id"]): t for t in reg_a.get("tus") or []}
        for p in perts:
            t = tu_by_id.get(p["entity"])
            p["name"] = (ma.index.entries.get(p["entity"]) or {}).get("short") or (ma.index.entries.get(p["entity"]) or {}).get("name") or p["entity"]
            p["also"] = [{"id": m, "name": (ma.index.entries.get(m) or {}).get("short") or m}
                         for c in (t or {}).get("cistrons") or [] for m in mono_of.get(c, [])]
        ents = differences_mod.by_entity(model, perts)
        for p in perts:
            for m in p["also"]:
                ents.setdefault(m["id"], []).append(dict(p, kind="perturbation", via=p["entity"]))
        # how much differs per landing category (badges)
        tus = set(tu_by_id)
        mons = set((reg_a.get("monomers") or {}).keys())
        per = {"parameters": len(model["inputs"]) + len(model["refit"]),
               "tus": sum(1 for e in ents if e in tus), "proteins": sum(1 for e in ents if e in mons),
               "complexes": sum(1 for x in model["species_new"] if "complex" in str(x.get("kind") or "")),
               "metabolites": sum(1 for x in model["species_new"] if x.get("kind") in catalog_mod.METABOLITE_KINDS),
               "reactions": len(model["reactions_new"])}
        label = "main's model" if ref_run is None else ref_run.name
        return {"run": run.name, "ref": ref_name, "ref_label": label, "same_model": same_model,
                "model_a": Path(ma.cache).name, "model_b": Path(mb.cache).name,
                "perturbations": perts, "model": model, "by_entity": ents, "per_category": per,
                "refit_threshold": differences_mod.REFIT_THRESHOLD}, 200

    _cell_cache: dict = {}

    def _cell(self, qs):
        """The whole cell over a run: masses, volume, growth, replication."""
        run = self._run(qs)
        if run is None:
            return {"error": "no recorded runs"}, 404
        if not run_view.CellSeries.available(run):
            return {"error": "this run kept no listener history (record it with parquet output)",
                    "run": run.name}, 404
        cs = self._cell_cache.get(run.name)
        if cs is None:
            cs = self._cell_cache[run.name] = run_view.CellSeries(run)
        rnd = lambda a: [None if not np.isfinite(v) else round(float(v), 6) for v in a]
        return {"run": run.name, "summary": run.summary(), "time": rnd(cs.time),
                "series": {k: rnd(v) for k, v in cs.series.items()}, "units": cs.units,
                "events": cs.events(), "cell": cs.summary(), "divided": bool(run.meta.get("divided"))}, 200

    _col_names: dict = {}
    _lin_cache: dict = {}

    def _search_columns(self, q, qs, limit=5):
        """Columns the selected run recorded whose label or name holds every word
        of the query ('free pool nM' -> a listener column with those words)."""
        run = self._run(qs)
        if run is None or not (run.meta.get("parquet_dir") or hasattr(run, "read_history")):
            return []
        names = self._col_names.get(run.name)
        if names is None:
            try:
                schema = run_view.history_schema(run)
                names = [(f.name, run_view._column_label(f.name)) for f in schema if f.name not in run_view._SKIP]
            except Exception:
                names = []
            self._col_names[run.name] = names
        words = [w for w in q.lower().split() if w]
        out = []
        for col, label in names:
            hay = (label + " " + col.replace("__", " ").replace("_", " ")).lower()
            if words and all(w in hay for w in words):
                out.append({"id": "col:" + col, "name": label, "kind": "recorded column", "in_model": True,
                            "in_medium": False, "n_reactions": 0, "total_count": 0, "compartments": [],
                            "matched": {"how": "recorded column", "text": col, "exact": False}})
        return out[:limit]

    _recorded_cache: dict = {}

    def _recorded(self, qs):
        """Every column the run kept, grouped and ready to plot."""
        run = self._run(qs)
        if run is None:
            return {"error": "no recorded runs"}, 404
        if not (run.meta.get("parquet_dir") or hasattr(run, "read_history")):
            return {"error": "this run kept no per-tick output", "run": run.name}, 404
        v = self._recorded_cache.get(run.name)
        if v is None:
            v = self._recorded_cache[run.name] = run_view.recorded_columns(run, index=self.index)
        return dict(v, run=run.name, summary=run.summary()), 200

    def _run_molecule(self, qs):
        run = self._run(qs)
        if run is None:
            return {"error": "no recorded runs"}, 404
        eid = qs.get("id", "")
        e = self.index.entries.get(eid)
        if e is None:
            return {"error": "unknown id"}, 404
        if eid.startswith("unique:"):
            v = run.unique(eid.split(":", 1)[1])
            return {"run": run.summary(),
                    "matches_index": run.meta["sim_data_sha256"] == self.index.meta.get("sim_data_sha256"),
                    "species": [dict(v, partition=[], metabolism=None)] if v else []}, 200
        species = []
        for c in e["compartments"]:
            v = run.species(c["species"])
            if v is not None:
                v["partition"] = run.partition(c["species"])
                v["metabolism"] = self._metabolism_split(run, c["species"])
                species.append(v)
        wu = run.writer_unique()
        for v in species:
            for w in v["writers"]:
                if w["writer"] in wu:
                    w["unique"] = wu[w["writer"]]
        return {"run": run.summary(),
                "matches_index": run.meta["sim_data_sha256"] == self.index.meta.get("sim_data_sha256"),
                "species": [s for s in species if s is not None]}, 200


    def _process(self, qs):
        if self.catalog is None:
            return {"error": "no process catalog"}, 404
        cat = self.catalog()
        if cat.get("unavailable"):
            return {"error": cat["unavailable"]["message"], "unavailable": cat["unavailable"]}, 503
        path = qs.get("path", "")
        p = cat["processes"].get(path)
        if p is None:
            return {"error": "unknown process"}, 404
        out = dict(p)
        out["shared_stores"] = _shared_stores(cat, path)
        run = self._run(qs)
        if run is not None:
            v = run.process(path)
            if v is not None:
                names = lambda sp: dict(sp, name=self.index.entries.get(sp["species"].rsplit("[", 1)[0], {}).get("short", sp["species"]),
                                        id=sp["species"].rsplit("[", 1)[0])
                v["molecules"] = [names(m) for m in v["molecules"]]
                if v.get("partition"):
                    for k in ("short", "unused", "top"):
                        v["partition"][k] = [names(m) for m in v["partition"][k]]
                if run.has_order:
                    o = run.order()
                    v["order"] = [{"path": s["path"], "label": s["label"], "kind": s["kind"]} for s in o["steps"]]
            out["run"] = run.summary()
            out["activity"] = v
        return out, 200

    _flux_cache: dict = {}
    _rate_cache: dict = {}

    def _rates_for(self, qs, out):
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        run = self._run(qs)
        if run is None or run.meta.get("sim_data_sha256") != self.index.meta.get("sim_data_sha256") \
                or not MetabolismFluxes.available(run):
            return None, run
        rates = self._rate_cache.get(run.name)
        if rates is None:
            try:
                rates = self._rate_cache[run.name] = ReactionRates(run, flags.get("kinetic_reactions"))
            except Exception as exc:
                out["rate_error"] = f"{type(exc).__name__}: {exc}"
                return None, run
        out["run"] = run.name
        return rates, run

    def _enrich(self, r, rates):
        """Sources, rate constants, kinetics and run rate for one reaction."""
        from v2ecoli.browser.provenance import definition_of
        srcs = (self.regulation() if self.regulation else {}).get("sources") or {}
        rsrc = srcs.get("reactions") or {}
        kind = {"complexation": "complexation", "equilibrium": "equilibrium",
                "metabolic": "metabolic"}.get(r.get("type"))
        if kind:
            d = definition_of(rsrc, kind, r["id"], r.get("base"))
            if d:
                r["definition"] = d
        if r.get("type") == "complexation" and rsrc.get("complexation"):
            r["complexation"] = rsrc["complexation"]
        if r.get("type") != "metabolic":
            b = (srcs.get("binding") or {}).get(r["id"])
            if b:
                r["binding"] = b
            return r
        kin = srcs.get("kinetics") or {}
        k = kin.get(r["id"]) or kin.get(r["id"] + " (reverse)")
        if k:
            r["kinetics"] = k
        if rates is not None:
            r["rate"] = rates.of(r["id"])
        return r

    _catalog_cache: dict = {}

    def _overlaid(self, kind, qs, run, rec):
        key = ("overlay", id(self.index), run.name, kind)
        hit = self._catalog_cache.get(key)
        if hit is None:
            base, _ = self._catalog_rows(kind, qs, model_only=True)
            if base is None:
                return None
            hit = self._catalog_cache[key] = catalog_mod.overlay_recorded(base, rec, kind)
        return hit

    def _catalog_rows(self, kind, qs, model_only=False):
        """(columns, rows, filters, summary) for one category, model and run."""
        out: dict = {}
        rates, run = (None, None) if model_only else self._rates_for(qs, out)
        run_ok = run is not None and run.meta.get("sim_data_sha256") == self.index.meta.get("sim_data_sha256")
        if model_only:
            run_ok = False
        key = (id(self.index), run.name if run_ok else None, kind)
        hit = self._catalog_cache.get(key)
        if hit is not None:
            return hit, (run.name if run_ok else None)
        if kind == "metabolites":
            mf = None
            if rates is not None:
                mf = self._flux_cache.get(run.name) or MetabolismFluxes(run)
                self._flux_cache[run.name] = mf
            built = catalog_mod.metabolites(self.index, run if run_ok else None, mf, rates)
        elif kind == "proteins":
            series = None
            reg = self.regulation()
            if run_ok and regulation_mod.ExpressionSeries.available(run):
                series = self._expr_cache.get(run.name) or regulation_mod.ExpressionSeries(run, reg)
                self._expr_cache[run.name] = series
            built = catalog_mod.proteins(self.index, reg, run if run_ok else None, series)
        elif kind == "reactions":
            built = catalog_mod.reactions(self.index, self.regulation(), rates)
        elif kind == "complexes":
            built = catalog_mod.complexes(self.index, self.regulation(), run if run_ok else None)
        elif kind == "tus":
            series = None
            reg = self.regulation()
            if run_ok and regulation_mod.ExpressionSeries.available(run):
                series = self._expr_cache.get(run.name) or regulation_mod.ExpressionSeries(run, reg)
                self._expr_cache[run.name] = series
            built = catalog_mod.tus(self.index, reg, series)
        elif kind == "tfs":
            series = None
            reg = self.regulation()
            if run_ok and regulation_mod.ExpressionSeries.available(run):
                series = self._expr_cache.get(run.name) or regulation_mod.ExpressionSeries(run, reg)
                self._expr_cache[run.name] = series
            built = catalog_mod.tfs(self.index, reg, series)
        elif kind == "processes":
            built = catalog_mod.processes(self.catalog(), run if run_ok else None)
        elif kind == "unique":
            built = catalog_mod.unique(self.index, self.catalog() if self.catalog else {}, run if run_ok else None)
        elif kind == "parameters":
            sub = qs.get("sub") or "scalars"
            key = (id(self.index), None, kind, sub)       # no run columns; one table per subcategory
            hit = self._catalog_cache.get(key)
            if hit is not None:
                return hit, None
            built = catalog_mod.parameters(self.index, self.regulation(), self.catalog(), sub)
            self._catalog_cache[key] = built
            return built, None
        else:
            return None, None
        self._catalog_cache[key] = built
        return built, (run.name if run_ok else None)

    _rec_cache: dict = {}

    def _recorded_for(self, qs):
        """(run, entity -> what it recorded) for a generation opened from its
        distilled output; (None, None) otherwise (a replay or full history has
        counts for every molecule already)."""
        run = self._run(qs)
        if not isinstance(run, recorded_mod.RecordedRun) or run.kept != "distilled":
            return None, None
        rec = self._rec_cache.get(run.name)
        if rec is None:
            rec = self._rec_cache[run.name] = run_view.recorded_entities(run, self.models.for_cache(
                run.meta["cache_dir"]).index if run.meta.get("cache_dir") and (Path(run.meta["cache_dir"]) / "simData.cPickle").exists()
                else self.models.default.index)
        return run, rec

    def _catalog(self, qs):
        kind = qs.get("kind", "")
        if kind == "counts":
            rrun, rec = self._recorded_for(qs)
            recorded = None
            if rec is not None:
                recorded = {k: self._overlaid(k, qs, rrun, rec)[3].get("recorded", 0)
                            for k in ("metabolites", "proteins", "complexes", "tus", "tfs", "unique")}
                recorded.update(reactions=0, processes=0)
            reg = self.regulation()
            n_met = sum(1 for e in self.index.entries.values()
                        if e.get("kind") in catalog_mod.METABOLITE_KINDS and e.get("in_model"))
            n_cplx = self._catalog_rows("complexes", {})[0][3]["total"]      # same rule as the page
            return {"metabolites": n_met, "proteins": len(reg["monomers"]), "complexes": n_cplx,
                    "tus": len(reg["tus"]),
                    "reactions": len(self.index.reactions), "tfs": len(reg["tfs"]),
                    "processes": len(self.catalog()["processes"]),
                    "unique": sum(1 for k in self.index.entries if k.startswith("unique:")),
                    "parameters": sum(catalog_mod.param_counts(reg, self.catalog(), self.index).values()),
                    "catalog_unavailable": self.catalog().get("unavailable"),
                    "recorded": recorded}, 200
        rrun, rec = self._recorded_for(qs)
        if rec is not None and kind != "parameters":
            built, run_name = self._overlaid(kind, qs, rrun, rec), rrun.name
        else:
            built, run_name = self._catalog_rows(kind, qs)
        if built is None:
            return {"error": f"unknown category {kind!r}", "kinds": list(catalog_mod.KINDS)}, 404
        # how the run was set up differently from the reference (main's model, or ?ref=<run>):
        # only when asked (?ref=), so the tables are the model's own unless someone turns it on
        # (parameters only: a molecule's own list shows what it recorded, not how it was set up)
        if qs.get("ref") and kind == "parameters":
            diff, code = self._differences(qs)
            if code == 200:
                built = catalog_mod.overlay_setup(built, diff, kind, qs.get("sub") or "scalars")
        # which molecules came out differently from the run in Compare with (?cmp=<run>)
        if (qs.get("cmp") or qs.get("vsl")) and kind in ("proteins", "complexes", "tus", "tfs", "metabolites"):
            got = self._behaviour(qs)
            if got is not None:
                ents, label, n_compared, how = got
                built = catalog_mod.overlay_behaviour(built, ents, label, n_compared)
                built = built[:3] + (dict(built[3], behav_mode=how["mode"], behav_n_mine=how["n_mine"],
                                          behav_n_ref=how["n_ref"]),)
        cols, rows, filters, summary = built
        try:
            page = max(0, int(qs.get("page", 0)))
            size = max(1, min(int(qs.get("size", 100)), 500))
        except ValueError:
            page, size = 0, 100
        fl = [f for f in qs.get("f", "").split(",") if f]
        total, page_rows = catalog_mod.query(rows, qs.get("q", ""), fl, qs.get("sort") or None,
                                             qs.get("dir", "desc") != "asc", page, size)
        out = {"kind": kind, "title": catalog_mod.KINDS[kind], "columns": cols, "filters": filters,
               "summary": summary, "total": total, "page": page, "size": size, "rows": page_rows,
               "run": run_name}
        if kind == "parameters":
            counts = catalog_mod.param_counts(self.regulation(), self.catalog(), self.index)
            out["sub"] = qs.get("sub") or "scalars"
            out["subs"] = [{"key": k, "label": lab, "help": h, "count": counts.get(k, 0)}
                           for k, lab, h in catalog_mod.PARAM_SUBS]
        return out, 200

    def _catalog_csv(self, qs):
        """The whole filtered, sorted table (every page) as CSV, for a spreadsheet."""
        import csv
        import io
        out, status = self._catalog(dict(qs, page="0", size="1"))      # columns, and the same overlay/run
        if status != 200:
            return self._json(out, status)
        kind = qs.get("kind", "")
        rrun, rec = self._recorded_for(qs)
        built = self._overlaid(kind, qs, rrun, rec) if rec is not None and kind != "parameters" \
            else self._catalog_rows(kind, qs)[0]
        cols, rows = built[0], built[1]
        fl = [f for f in qs.get("f", "").split(",") if f]
        _, allrows = catalog_mod.query(rows, qs.get("q", ""), fl, qs.get("sort") or None,
                                       qs.get("dir", "desc") != "asc", 0, 10 ** 9)
        buf = io.StringIO()
        w = csv.writer(buf)
        keys = ["id"] + [c["key"] for c in cols if c["key"] != "id"]
        w.writerow(["id"] + [c["label"] for c in cols if c["key"] != "id"])
        for r in allrows:
            w.writerow(["" if r.get(k) is None else r.get(k) for k in keys])
        run = out.get("run") or "model"
        name = f"{kind}{'-' + qs.get('sub') if qs.get('sub') else ''}-{run}".replace(":", "_").replace("/", "_")
        body = buf.getvalue().encode()
        self.send_response(200)
        self.send_header("Content-Type", "text/csv; charset=utf-8")
        self.send_header("Content-Disposition", f'attachment; filename="{name}.csv"')
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    _exch_cache: dict = {}

    def _media(self, qs):
        """The medium (recipe, or the run's), the model's conditions, and the
        run's exchange with the environment."""
        reg = self.regulation()
        md = reg.get("media") or {}
        name = lambda b: self.index.entries.get(b, {}).get("short", b)
        cond = md.get("condition")
        out = {"condition": cond, "conditions": [], "tf_conditions": [], "run": None, "exchange": None}
        for c, v in (md.get("conditions") or {}).items():
            out["conditions"].append(dict(v, name=c, current=c == cond))
        for tf, v in (md.get("tf_conditions") or {}).items():
            t = next((x for x in reg["tfs"] if x["id"] == tf), {})
            g = t.get("gene") or tf
            out["tf_conditions"].append(dict(v, tf=tf, name=g[:1].upper() + g[1:]))
        run = self._run(qs)
        media_id = qs.get("medium") or (md.get("conditions", {}).get(cond, {}) or {}).get("nutrients")
        if run is not None and run.meta.get("sim_data_sha256") == self.index.meta.get("sim_data_sha256") \
                and run.meta.get("parquet_dir") and Path(run.meta["parquet_dir"]).exists():
            ex = self._exch_cache.get(run.name)
            if ex is None:
                try:
                    ex = self._exch_cache[run.name] = ExchangeFluxes(run, md.get("exchange_ids") or [])
                except Exception as exc:
                    out["exchange_error"] = f"{type(exc).__name__}: {exc}"
            if ex is not None:
                out["run"] = run.name
                if not qs.get("medium") and ex.media_ids:
                    media_id = ex.media_ids[0]
                out["run_media"] = ex.media_ids
                rows = []
                for i, sid in enumerate(ex.ids):
                    b = sid.rsplit("[", 1)[0]
                    rows.append({"species": sid, "id": b, "name": name(b), "mean": float(ex.mean[i]),
                                 "lo": float(ex.lo[i]), "hi": float(ex.hi[i])})
                rows.sort(key=lambda r: -abs(r["mean"]))
                out["exchange"] = rows
        recipe = (md.get("media") or {}).get(media_id) or {}
        out["medium"] = media_id
        out["media_ids"] = sorted((md.get("media") or {}).keys())
        out["composition"] = sorted(
            ({"id": k, "name": name(k), "mM": v, "unlimited": v is None} for k, v in recipe.items()),
            key=lambda r: (not r["unlimited"] and not r["mM"], r["name"].lower()))
        return out, 200

    def _reactions(self, eid, qs):
        rxns = self.index.reactions_of(eid)
        out = {"id": eid, "reactions": rxns}
        rates, _ = self._rates_for(qs, out)
        for r in rxns:
            self._enrich(r, rates)
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        out["kinetic_objective_weight"] = flags.get("kinetic_objective_weight")
        rsrc = ((self.regulation() if self.regulation else {}).get("sources") or {}).get("reactions") or {}
        seen = set()
        out["removed"] = [x for x in (rsrc.get("removed") or {}).get(eid, [])
                          if not (x["id"] in seen or seen.add(x["id"]))]
        return out

    def _reaction(self, qs):
        rid = qs.get("id", "")
        r = self.index.reaction(rid)
        if r is None:
            return {"error": "unknown reaction"}, 404
        out = {}
        rates, run = self._rates_for(qs, out)
        self._enrich(r, rates)
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        out.update(reaction=r, text=self.index.reaction_text(rid),
                   kinetic_objective_weight=flags.get("kinetic_objective_weight"),
                   n_kinetic_targets=len(flags.get("kinetic_reactions") or []) or None)
        base = r.get("base") or rid
        out["instances"] = [{"id": x, "catalysts": [c["short"] for c in self.index.reaction(x)["catalysts"]]}
                            for x in self.index.instances_of(base) if x != rid][:20]
        if base != rid and base in self.index.reactions:
            out["parent"] = base
        series = rates.series(rid) if rates is not None and r.get("type") == "metabolic" else None
        if series:
            out["series"] = series
            v = np.asarray(series["rate"])
            out["stats"] = {"mean": float(v.mean()), "peak": float(v[np.argmax(np.abs(v))]) if len(v) else 0.0,
                            "turnovers": float(np.abs(v).sum()), "net": float(v.sum()),
                            "active_frac": float((np.abs(v) > 0.5).mean()) if len(v) else 0.0,
                            "n_ticks": int(len(v))}
        if run is not None:
            out["participants"] = self._reaction_participants(run, r, series)
            out["enzymes"] = self._reaction_enzymes(run, r, series)
        return out, 200

    @staticmethod
    def _bins(v, n=48):
        v = np.asarray(v, float)
        if not len(v):
            return []
        edges = np.linspace(0, len(v), min(n, len(v)) + 1).astype(int)
        return [float(v[a:b].mean()) for a, b in zip(edges[:-1], edges[1:])]

    def _reaction_participants(self, run, r, series):
        """Each molecule's count over the run and, for an FBA reaction, its
        share of all FBA flux making / using that molecule over the run
        (rate x stoichiometry summed per reaction, from the metabolism split)."""
        out = []
        mf = None
        if series:
            mf = self._flux_cache.get(run.name)
            if mf is None:
                try:
                    mf = self._flux_cache[run.name] = MetabolismFluxes(run)
                except Exception:
                    mf = None
        for side, ps in (("reactant", r["left"]), ("product", r["right"])):
            for p in ps:
                c = run.bulk_counts(p["species"])
                row = {"species": p["species"], "id": p["id"], "short": p["short"], "side": side,
                       "coeff": p.get("coeff", 1), "compartment": p["compartment"]}
                if c is not None and len(c):
                    row.update(first=float(c[0]), last=float(c[-1]), spark=self._bins(c))
                if series and mf is not None:
                    sp = mf.split(p["species"], top=100000)
                    if sp:
                        me = next((x for x in sp["reactions"] if x["reaction"] == r["id"]), None)
                        tot_made = sum(x["made"] for x in sp["reactions"])
                        tot_used = sum(x["used"] for x in sp["reactions"])
                        if me:
                            row["made_here"], row["used_here"] = me["made"], me["used"]
                            row["fba_made"], row["fba_used"] = tot_made, tot_used
                            row["n_fba_reactions"] = sp["n_reactions"]
                out.append(row)
        return out

    def _reaction_enzymes(self, run, r, series):
        srcs = (self.regulation() if self.regulation else {}).get("sources") or {}
        k = (srcs.get("kinetics") or {}).get(r["id"]) or {}
        kcat = (k.get("kcat_range") or [None, None])[1] if k.get("used_in_fba") else None
        out = []
        for c in r["catalysts"]:
            cnt = run.bulk_counts(c["species"])
            if cnt is None:
                continue
            row = {"species": c["species"], "id": c["id"], "short": c["short"],
                   "first": float(cnt[0]), "last": float(cnt[-1]), "mean": float(cnt.mean()), "spark": self._bins(cnt)}
            if kcat and series and len(r["catalysts"]) == 1:
                cap = kcat * cnt[: len(series["rate"])]
                with np.errstate(divide="ignore", invalid="ignore"):
                    used = np.abs(np.asarray(series["rate"])) / cap
                ok = np.isfinite(used)
                row["kcat"] = kcat
                row["capacity_mean"] = float(cap.mean())
                row["used_frac"] = float(used[ok].mean()) if ok.any() else None
            out.append(row)
        return out
    _expr_cache: dict = {}
    _gene_maps: dict = {}

    def _genes(self):
        """EcoCyc gene frame -> symbol and the entity to link (protein first)."""
        gm = Handler._gene_maps.setdefault(id(self.index), {})
        if not gm:
            best = {}
            for eid, e in self.index.entries.items():
                g = e.get("gene")
                if not g or not g.get("id"):
                    continue
                r = 0 if "protein" in (e.get("kind") or "") else 1
                if g["id"] not in best or r < best[g["id"]][0]:
                    best[g["id"]] = (r, {"symbol": g.get("symbol") or g["id"], "entity": eid,
                                         "url": g.get("url")})
            gm.update({k: v[1] for k, v in best.items()})
        return gm

    def _expression(self, qs):
        if self.regulation is None:
            return {"error": "no regulation table"}, 404
        eid = qs.get("id", "")
        e = self.index.entries.get(eid)
        if e is None:
            return {"error": "unknown id"}, 404
        reg = self.regulation()
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        run = self._run(qs)
        series = None
        if run is not None and run.meta.get("sim_data_sha256") == self.index.meta.get("sim_data_sha256") \
                and regulation_mod.ExpressionSeries.available(run):
            series = self._expr_cache.get(run.name)
            if series is None:
                try:
                    series = self._expr_cache[run.name] = regulation_mod.ExpressionSeries(run, reg)
                except Exception as exc:
                    series = None
                    flags = dict(flags, series_error=f"{type(exc).__name__}: {exc}")
        symbol = (e.get("gene") or {}).get("symbol")
        v = regulation_mod.expression_view(reg, eid, symbol, series=series,
                                           autoreg_wired=bool(flags.get("dnaa_autoreg_wired")))
        if v is None:
            return {"id": eid, "none": True}, 200
        genes = self._genes()
        name = lambda b: self.index.entries.get(b, {}).get("short", b)

        def gene(gid):
            g = genes.get(gid)
            return {"id": gid, "symbol": g["symbol"] if g else gid,
                    "entity": g["entity"] if g else None, "url": g["url"] if g else None}
        for t in v["tus"]:
            t["genes"] = [gene(g) for g in t["genes"]]
            t["name"] = name(t["id"].rsplit("[", 1)[0])
            for x in t["tfs"]:
                x["name"] = name(x["id"])
            if t.get("attenuated"):
                adj = reg["tus"][t["index"]]["attenuation_adj"]
                t["attenuation_adj"] = adj
        for c in v["cistrons"]:
            c["gene"] = gene(c["gene_id"])
        if v["tf"]:
            v["tf"]["name"] = name(v["tf"]["id"])
            for x in v["tf"]["targets"] + v["tf"]["listed_unfitted"]:
                x["genes"] = [gene(g) for g in x["genes"]]
        if v["subunits"]:
            for x in v["subunits"]:
                x["name"] = name(x["monomer"])
                x["gene"] = (self.index.entries.get(x["monomer"], {}).get("gene") or {}).get("symbol")
        if v["monomer"] and v["monomer"].get("run"):
            for p in v["monomer"]["run"]["parts"]:
                b = p["where"].rsplit("[", 1)[0]
                if p["kind"] == "bound TF":
                    p["name"], p["id"] = f"{name(b)} on promoters", b
                else:
                    p["name"] = name(b) if p["kind"] in ("free", "complex") else p["where"].replace("_", " ")
                    p["id"] = b if p["kind"] in ("free", "complex") else None
        if v["monomer"]:
            held = {sid for sid, _ in reg["membership"].get(eid, [])}
            bad = [x for x in reg.get("not_unpacked", []) if any(k in held for k, c in x["stoich"].items() if c < 0)]
            v["listener_overcount"] = [x["reaction"] for x in bad]
            v["listener_overcount_products"] = sorted({k for x in bad for k, c in x["stoich"].items()
                                                       if c > 0 and k.rsplit("[", 1)[0] != eid
                                                       and k not in reg["membership"].get(eid, [])
                                                       and not any(k == sid for sid, _ in reg["membership"].get(eid, []))})
        v["flags"] = {k: x for k, x in flags.items() if k != "kinetic_reactions"}
        v["run"] = run.summary() if series is not None else None
        v["not_unpacked"] = reg.get("not_unpacked", [])
        return v, 200

    def _metabolism_split(self, run, species_id):
        if not MetabolismFluxes.available(run):
            return None
        mf = self._flux_cache.get(run.name)
        if mf is None:
            try:
                mf = self._flux_cache[run.name] = MetabolismFluxes(run)
            except Exception as exc:          # parquet missing/odd: say so, don't 500
                return {"error": f"{type(exc).__name__}: {exc}"}
        split = mf.split(species_id)
        if split is None:
            return None
        for r in split["reactions"]:
            r["equation"] = self._equation(r["reaction"])
            rx = self.index.reactions.get(r["reaction"])
            r["ecocyc"] = rx.get("ecocyc") if rx else None
        return split

    def _equation(self, rid):
        r = self.index.reactions.get(rid)
        if r is None:
            return None
        side = lambda sign: " + ".join(
            (f"{abs(c):g} " if abs(c) != 1 else "") + self.index._participant(sp)["short"]
            + (f"[{sp.rsplit('[', 1)[1]}" if not sp.endswith("[c]") else "")
            for sp, c in r["stoich"].items() if (c > 0) == sign)
        return f"{side(False)} {'⇌' if r['reversible'] else '→'} {side(True)}"


COMMON_STORE_MIN = 9   # a store wired to more processes than this is "common"


def _overlap(a: str, b: str) -> bool:
    """Same store, or one nested in the other (allocate vs allocate/<process>)."""
    return a == b or a.startswith(b + "/") or b.startswith(a + "/")


def _finite(o):
    """``o`` with every non-finite float (inf, nan) replaced by None."""
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):
        return {k: _finite(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_finite(v) for v in o]
    return o


def _shared_stores(cat: dict, path: str) -> dict:
    """Stores this process is wired to read or write, and which other processes
    are wired to the same store (or a parent / child of it). Stores nearly
    every process is wired to (bulk, listeners, global_time ...) are returned
    separately as `common`, so the specific channels stand out.

    This is wiring, not activity: a port wired to a store may not write to it
    every tick (bulk activity is in the run ledger instead)."""
    procs = {q: p for q, p in cat["processes"].items() if p["kind"] != "unique update"}
    me = cat["processes"][path]
    channels, common = [], []
    for st in sorted(set(me["inputs"].values()) | set(me["outputs"].values())):
        if st.startswith("{"):
            continue
        # listeners are wired to read nearly everything; leave them out of the lists
        writers = [p["label"] for q, p in procs.items() if q != path and p["kind"] != "listener"
                   and any(_overlap(st, v) for v in p["outputs"].values())]
        readers = [p["label"] for q, p in procs.items() if q != path and p["kind"] != "listener"
                   and any(_overlap(st, v) for v in p["inputs"].values())]
        row = {"store": st, "reads": st in me["inputs"].values(), "writes": st in me["outputs"].values(),
               "other_writers": writers, "other_readers": readers}
        # listeners read almost everything; they do not make a store "common"
        active = {p["label"] for q, p in procs.items() if q != path and p["kind"] not in ("listener", "infrastructure")
                  and p["label"] in set(writers) | set(readers)}
        (common if len(active) >= COMMON_STORE_MIN else channels).append(row)
    return {"channels": channels, "common": common}


def make_server(index: NameIndex | None = None, host="127.0.0.1", port=8334, runs=None, catalog=None,
                regulation=None, models: "Models | None" = None,
                jobs: "replay_jobs.ReplayJobs | None" = None) -> ThreadingHTTPServer:
    if models is None:
        models = Models(Model(index.meta.get("cache_dir", "."), index=index,
                              catalog=catalog, regulation=regulation))
    if not isinstance(runs, RunRegistry):
        reg = RunRegistry(models=models)
        reg._add(list(runs or []))
        runs = reg
    return ThreadingHTTPServer((host, port), partial(Handler, models=models, runs=runs, jobs=jobs))


def main(argv=None):
    p = argparse.ArgumentParser(description="v2ecoli Explorer")
    p.add_argument("--cache", required=True, help="ParCa cache dir (simData.cPickle + initial_state.json)")
    p.add_argument("--index-dir", default="out/browser", help="where the built name index is kept")
    p.add_argument("--flat-dir", default=None, help="vEcoli flat files (default: installed package)")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=8334)
    p.add_argument("--open", action="store_true", help="open a browser tab")
    p.add_argument("--runs-dir", default="out/browser/runs",
                   help="folder of recorded ledger runs (python -m v2ecoli.browser.ledger)")
    p.add_argument("--run", action="append", default=[], help="an extra recorded run dir (repeatable)")
    p.add_argument("--workspace", action="append", default=[],
                   help="a workspace whose studies' runs (runs.db, study.yaml) to list; repeatable "
                        "(this checkout's, and those of lineages opened by path, are added anyway)")
    p.add_argument("--lineages-dir", action="append", default=None,
                   help="folder of multigen lineages for the Run menu (default: out; repeatable)")
    a = p.parse_args(argv)

    default = Model(a.cache, index_dir=a.index_dir, flat_dir=a.flat_dir)
    index = default.index
    default.warm()
    models = Models(default)
    install_store_reader(models)
    from v2ecoli.browser.housekeeping import tidy_in_background
    tidy_in_background(a.index_dir)       # derived copies of runs that are gone; never blocks start-up
    runs = RunRegistry(dirs=[a.runs_dir], extra=a.run, models=models)
    if a.lineages_dir:
        LINEAGE_ROOTS[:] = [Path(d) for d in a.lineages_dir]
    _load_seen_lineages(Path(a.index_dir) / "seen_lineages.json")
    WORKSPACES[:] = [Path(w) for w in a.workspace]
    wb_runs.warm(known_workspaces())      # the workbench's run list takes a while for a big workspace
    jobs = replay_jobs.ReplayJobs(a.runs_dir, on_done=runs.refresh)
    # the cache checks take a second or two each; do them before the first page asks
    threading.Thread(target=lambda: [replay_jobs.cache_check(r.meta.get("cache_dir")) for r in list(runs.values())],
                     daemon=True).start()
    srv = make_server(host=a.host, port=a.port, runs=runs, models=models, jobs=jobs)
    url = f"http://{a.host}:{a.port}/"
    print(f"v2ecoli Explorer: {url}  ({index.meta['n_entries']:,} entries, "
          f"sim_data {index.meta['sim_data_sha256'][:12]}; {len(runs)} recorded run(s))")
    if a.open:
        threading.Timer(0.5, webbrowser.open, (url,)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
