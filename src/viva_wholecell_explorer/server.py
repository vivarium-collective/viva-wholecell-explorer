"""Local HTTP server for the Whole-Cell Explorer.

    python -m viva_wholecell_explorer --cache out/cache_main_9d146009_minimal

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
    /api/process-reports?run=..&paths=a,b   what each process reports about itself (its listener fields)
"""
from __future__ import annotations

import argparse
import json
import re
import os
import math
import sys
import threading
import time
import traceback
import webbrowser
from functools import partial
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from viva_wholecell_explorer.name_index import REACTION_TYPES, NameIndex, load_or_build
from viva_wholecell_explorer import catalog as catalog_mod
from viva_wholecell_explorer import builders, process_catalog
from viva_wholecell_explorer import units as units_mod
from viva_wholecell_explorer import run_view as run_view_mod
from viva_wholecell_explorer import checkout as checkout_mod
from viva_wholecell_explorer import regulation as regulation_mod
from viva_wholecell_explorer import anomalies
from viva_wholecell_explorer import lineages as lineages_mod
from viva_wholecell_explorer import measurements as measurements_mod
from viva_wholecell_explorer import differences as differences_mod
from viva_wholecell_explorer import stores as stores_mod
from viva_wholecell_explorer import molecule_ids
from viva_wholecell_explorer import workbench_runs as wb_runs
from viva_wholecell_explorer import recorded as recorded_mod
from viva_wholecell_explorer import replays as replay_jobs
from viva_wholecell_explorer import compare as compare_mod
from viva_wholecell_explorer import matching as matching_mod
from viva_wholecell_explorer import model_flow as model_flow_mod
from viva_wholecell_explorer import param_flow, process_face
from viva_wholecell_explorer import datachecks as datachecks_mod
from viva_wholecell_explorer import baseline as baseline_mod
from viva_wholecell_explorer import run_view
from viva_wholecell_explorer import ask, ask_routes, chat, comparison_routes, mcp, genome_routes, metabolism_routes, network_routes, player_routes
from viva_wholecell_explorer.run_view import (ExchangeFluxes, MetabolismFluxes, ReactionFluxes, ReactionRates, RecordedRates,
                                               RunLedger, discover_runs)

STATIC = Path(__file__).parent / "static"
_ENV_LOCK = threading.Lock()
REFUSED: dict = {}                     # run name -> why it is not shown (a distilled file changed after its run)
LINEAGE_ROOTS = [Path("out")]          # where multigen lineages are looked for (--lineages-dir)
SEEN_LINEAGES: set = set()             # lineages opened by path (e.g. from another worktree's workbench)
WORKSPACES: list = []                  # workspaces whose studies' runs the Explorer lists (--workspace)


def _python_hint(repo=None) -> str:
    """How to run the model checkout's Python in a hint (a rebuild is the model's job, done with its
    own environment): ``.venv/bin/python`` when the hint is read in that checkout, else its full path."""
    repo = Path(repo) if repo else checkout_mod.default()
    venv = repo / ".venv" / "bin" / "python"
    if not venv.exists():
        return "python"
    try:
        return ".venv/bin/python" if Path.cwd().resolve() == repo.resolve() else str(venv)
    except OSError:
        return str(venv)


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
        tmp.write_text(json.dumps(sorted(str(x) for x in SEEN_LINEAGES), indent=1), encoding="utf-8")
        tmp.replace(SEEN_FILE)
    except OSError:
        pass


def _load_seen_lineages(path: Path):
    global SEEN_FILE
    SEEN_FILE = path
    try:
        for x in json.loads(path.read_text(encoding="utf-8")):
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
                 catalog=None, regulation=None, allow_stale=False, settings=None, checkout=None):
        self.cache = Path(cache).resolve()
        # the checkout whose code reads this model, when it is given (a model to compare with: any
        # model, any branch); else found from the cache (``code``)
        self.checkout = Path(checkout).resolve() if checkout else None
        self.allow_stale = allow_stale
        # the model settings a run ran with (run_identity.env): part of its model, so its views are
        # built with them (a branch that switches steps on by a setting lists them); None: the
        # Explorer's own model, built with the environment it has
        self.settings = dict(settings) if settings else None
        self.index_dir, self.flat_dir = index_dir, flat_dir
        self._index = index
        self._catalog_fn, self._regulation_fn = catalog, regulation
        self._lock = threading.Lock()
        self._cat = self._reg = None

    @property
    def index(self) -> NameIndex:
        with self._lock:
            if self._index is None:
                code = self.code()
                self._index = load_or_build(self.cache, index_dir=self.index_dir, flat_dir=self.flat_dir,
                                            repo=code["checkout"], skip_verify=self._skip(code),
                                            settings=self.settings)
            return self._index

    catalog_error = None

    def catalog(self):
        """The process catalog, built by the model's own code (``viva_wholecell_explorer.builders``), in
        the background. While it builds, or when it cannot be built, an empty stand-in is
        returned and ``catalog_error`` says why, so everything that only borrows from the
        catalog (flags, settings, counts) keeps working and the pages can say what to do."""
        if self._catalog_fn is not None:
            return self._catalog_fn()
        with self._lock:
            if self._cat is not None:
                return self._cat
            code = self.code()
            got = builders.get("process_catalog", self.cache, code["checkout"], self.index_dir,
                               skip_verify=self._skip(code), settings=self.settings)
            if got["state"] == "ready":
                self.catalog_error = None
                self._cat = dict(got["view"], built_by=code if code["other"] else None,
                                 column_units=units_mod.of(code["checkout"]))
                return self._cat
            if got["state"] == "building":           # not kept: asked again until it is built
                self.catalog_error = {"kind": "building", "message": f"building with {code['name']}'s code",
                                      "own_code": code, "fix": None, "cache": str(self.cache), "log": None}
                return {"processes": {}, "flags": {}, "unavailable": self.catalog_error}
            stale = bool(got.get("stale")) and not code["other"]
            print(f"  process catalog of {self.cache.name}: {got.get('message')}", flush=True)
            self.catalog_error = {
                "kind": "stale_cache" if stale else "other_code_failed" if code["other"] else "build_failed",
                "message": got.get("message") or "the build failed",
                "fix": f"{_python_hint(code['checkout'])} scripts/build_cache.py" if stale else None,
                "own_code": code, "cache": str(self.cache), "log": got.get("log")}
            self._cat = {"processes": {}, "flags": {}, "unavailable": self.catalog_error}
            return self._cat

    _code = None

    def code(self) -> dict:
        """The checkout whose code reads this model: the one its cache lies in when the cache is
        current there (an investigation branch's), else the Explorer's model checkout.
        ``other`` says it is not the latter."""
        if self._code is None and self.checkout is not None:
            try:
                other = self.checkout != checkout_mod.default().resolve()
            except checkout_mod.NoCheckout:
                other = True
            self._code = {"checkout": str(self.checkout), "name": self.checkout.name, "other": other,
                          "branch": (replay_jobs._git_at(self.checkout, "branch", "--show-current") or "").strip()
                          or None,
                          "commit": (replay_jobs._git_at(self.checkout, "rev-parse", "HEAD") or "").strip() or None}
        if self._code is None:
            own, tell = None, True
            try:
                own = replay_jobs.own_code_check(self.cache)
            except replay_jobs.CannotTell:    # the model checkout for now; asked again next time
                tell = False
            except Exception:                 # noqa: BLE001 -- cannot tell: the model checkout
                traceback.print_exc()
                tell = False
            if own and own.get("current"):
                code = dict(own, other=True)
            else:
                repo = checkout_mod.default()
                code = {"checkout": str(repo), "name": repo.name, "other": False,
                        "branch": (replay_jobs._git_at(repo, "branch", "--show-current") or "").strip() or None}
            code["commit"] = (replay_jobs._git_at(code["checkout"], "rev-parse", "HEAD") or "").strip() or None
            if not tell:
                return code                   # not kept: a later ask checks again
            self._code = code
        return self._code

    def regulation(self):
        if self._regulation_fn is not None:
            return self._regulation_fn()
        with self._lock:
            if self._reg is None:
                code = self.code()
                self._reg = regulation_mod.load_or_build(self.cache, index_dir=self.index_dir,
                                                         repo=code["checkout"], skip_verify=self._skip(code),
                                                         settings=self.settings)
            return self._reg

    _facts = None

    def facts(self) -> dict:
        """What the model's lists are made of (``viva_wholecell_explorer_builders.v2ecoli.model_facts``):
        built once, by the model's own code; {} when it cannot be (the pages then go without)."""
        with self._lock:
            if self._facts is None:
                code = self.code()
                try:
                    self._facts = builders.build_now("model_facts", self.cache, code["checkout"], self.index_dir,
                                                     self._skip(code), settings=self.settings)
                except builders.BuildFailed as e:
                    print(f"  model facts of {self.cache.name}: {e}", flush=True)
                    self._facts = {}
            return self._facts

    def identity(self) -> dict:
        """What the model is, for the page (``model_identity``: organism, logo, linked database,
        examples), from the model's own builder; {} when it has none (the page then names no organism)."""
        with self._lock:
            if getattr(self, "_identity", None) is None:
                code = self.code()
                try:
                    self._identity = builders.build_now("model_identity", self.cache, code["checkout"],
                                                        self.index_dir, self._skip(code), settings=self.settings)
                except builders.BuildFailed as e:
                    print(f"  model identity of {self.cache.name}: {e}", flush=True)
                    self._identity = {}
            return self._identity

    @property
    def family(self) -> "str | None":
        """The model family of the checkout whose code reads this model (v2ecoli, vecoli, mgen ...)."""
        return checkout_mod.family_of(self.code()["checkout"])

    def pipeline(self) -> dict:
        """How a model without ParCa is made (its family's ``model_pipeline`` view), built by its own code."""
        with self._lock:
            if getattr(self, "_pipeline", None) is None:
                code = self.code()
                self._pipeline = builders.build_now("model_pipeline", self.cache, code["checkout"], self.index_dir,
                                                    self._skip(code), settings=self.settings)
            return self._pipeline

    def _skip(self, code) -> bool:
        """A run's model is shown although its cache is stale for the model checkout (and says so);
        never when it is read by the checkout it belongs to, whose code checks its own cache."""
        return bool(self.allow_stale and not code["other"])

    def warm(self):
        """Build everything in the background so the first page is fast."""
        def go():
            for f in (lambda: self.index, self.catalog, self.regulation):
                try:
                    f()
                except Exception as exc:          # a cache that cannot load reports on use
                    print(f"  model {self.cache.name}: {type(exc).__name__}: {exc}")
        threading.Thread(target=go, daemon=True).start()


def run_settings(meta: dict) -> "dict | None":
    """The model settings a run ran with: a recorded run's (its run_identity.env, ``settings``), or
    a replay's -- the ones it set again (``replay.config.env.applied``). None when it ran with none."""
    if meta.get("settings"):
        return dict(meta["settings"])
    applied = (((meta.get("replay") or {}).get("config") or {}).get("env") or {}).get("applied")
    return {str(k): str(v) for k, v in applied.items()} if isinstance(applied, dict) and applied else None


class Models:
    """One Model per cache directory; runs recorded from a different cache get
    that cache's model, so names and indices always match the run."""

    def __init__(self, default: Model):
        self.default = default
        self._by_cache = {default.cache: default}
        self._lock = threading.Lock()
        #: models to compare with this one: key -> Model (``add_compared``)
        self.compared: dict = {}

    def key_of(self, cache) -> "str | None":
        """Which model a build is: "this" (the Explorer's own), a compared model's key, or None (another).
        A compared model's build is its folder, or a copy of it: a run often keeps the build it ran with
        beside its output (vEcoli's runs, ``<run>/parca/kb``), the same files in another place."""
        path = Path(cache).resolve()
        if path == self.default.cache:
            return "this"
        key = next((k for k, m in self.compared.items() if m.cache == path), None)
        if key is None:
            key = next((k for k, m in self.compared.items() if _same_build(path, m)), None)
        return key

    def add_compared(self, checkout, cache) -> str:
        """Another model to compare with -- any model, or another build (branch) of this one: its build
        and the checkout whose code reads it. Its views are built by that checkout's own code. Returns
        its key (the model's name and its branch, else its build's folder)."""
        checkout, cache = Path(checkout).resolve(), Path(cache).resolve()
        m = Model(cache, self.default.index_dir, self.default.flat_dir, checkout=checkout)
        code = m.code()
        base = f"{checkout_mod.model_name(checkout)}@{code.get('branch') or cache.name}"
        key, n = base, 2
        with self._lock:
            while key in self.compared:
                key, n = f"{base}#{n}", n + 1
            self.compared[key] = m
        m.warm()
        return key

    def for_cache(self, cache, settings=None) -> Model:
        """The model of a cache, as run with ``settings`` (a run's recorded model settings): one per
        (cache, settings), so two runs of one build with different settings each get their own."""
        path = Path(cache).resolve()
        if not settings:                      # a build of a model compared with (or a copy): that model, read by its own code
            key = self.key_of(path)
            if key not in (None, "this"):
                return self.compared[key]
        key = (path, tuple(sorted((settings or {}).items()))) if settings else path
        with self._lock:
            m = self._by_cache.get(key)
            if m is None:
                m = self._by_cache[key] = Model(path, self.default.index_dir, self.default.flat_dir,
                                                allow_stale=True, settings=settings)
                m.warm()
            return m

    def for_run(self, run) -> Model:
        """A run's model: its cache's, with the settings it ran with, when that cache is on this
        machine; else the Explorer's own (and the run is flagged)."""
        if run is None:
            return self.default
        cache = run.meta.get("cache_dir")
        key = self.key_of(cache) if cache else None
        if key not in (None, "this"):         # a run of a model compared with: that model (its own family's build)
            return self.compared[key]
        if not (cache and checkout_mod.has_build(cache)):
            return self.default
        settings = run_settings(run.meta)
        if not settings and Path(cache).resolve() == self.default.cache:
            return self.default
        return self.for_cache(cache, settings)


_BUILD_SHA: dict = {}


def _same_build(path: Path, model) -> bool:
    """Whether the build folder ``path`` holds the same files as ``model``'s build (by content: name, size, then
    SHA-256; each file's hash kept by its path, size and time, so a large build is read once)."""
    import hashlib
    try:
        mine = checkout_mod.build_files(path, model.checkout)
        theirs = checkout_mod.build_files(model.cache, model.checkout)
        if [f.name for f in mine] != [f.name for f in theirs] or not all(f.exists() for f in mine + theirs):
            return False
        if [f.stat().st_size for f in mine] != [f.stat().st_size for f in theirs]:
            return False

        def sha(f):
            st = f.stat()
            key = (str(f.resolve()), st.st_size, st.st_mtime)
            if key not in _BUILD_SHA:
                h = hashlib.sha256()
                with open(f, "rb") as fh:
                    for chunk in iter(lambda: fh.read(1 << 20), b""):
                        h.update(chunk)
                _BUILD_SHA[key] = h.hexdigest()
            return _BUILD_SHA[key]
        return all(sha(a) == sha(b) for a, b in zip(mine, theirs))
    except (OSError, checkout_mod.NoCheckout):
        return False


def _cache_media(cache: Path) -> "str | None":
    """The medium a cache was built for, from its own metadata.json (save_sim_input writes
    ``media_id``): what is left to say about a run's condition when its model is gone."""
    try:
        return json.loads((Path(cache) / "metadata.json").read_text(encoding="utf-8")).get("media_id") or None
    except (OSError, ValueError, AttributeError):
        return None


def _folder_bytes(d) -> "int | None":
    if d is None:
        return None
    try:
        return sum(f.stat().st_size for f in Path(d).rglob("*") if f.is_file())
    except OSError:
        return None


def _run_gone(r) -> bool:
    """A run recorded to a folder (a recording or a replay) whose folder is gone, or a
    generation opened from a lineage whose folder is gone."""
    lin = getattr(r, "lineage", None)
    if isinstance(lin, Path):                 # opened from a lineage: its own folder holds derived files only
        return not lin.exists()
    d = getattr(r, "dir", None)
    return isinstance(d, Path) and not (d / "meta.json").exists()


def _as_written(run):
    """``run``, or ChangedOutput: one opened before its files changed is refused now too, not served from memory."""
    if run is not None and hasattr(run, "verify_output"):
        try:
            run.verify_output()
        except lineages_mod.ChangedOutput as e:
            e.run = run.name                    # the page says it once, in place of everything about this run
            raise
    return run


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
                if self.models is not None and cache and checkout_mod.has_build(cache) and \
                        Path(cache).resolve() != self.models.default.cache:
                    self.models.for_run(r)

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
        except lineages_mod.ChangedOutput as e:
            REFUSED[name] = str(e)       # said instead of "not found" (_no_run)
            return None
        except Exception:              # a lineage that cannot be opened: not found
            traceback.print_exc()
            return None
        if r is not None:
            REFUSED.pop(name, None)      # the file was put back as the run wrote it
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
            # and drops runs whose folder is gone (deleted by hand, or from the run page), with
            # whatever the server cached for them: a new replay of that generation reuses the name
            for name in [n for n, r in self.items() if _run_gone(r)]:
                self.forget(name)
        return self

    def forget(self, name: str):
        """Stop listing a run, and drop every cached reply built from it."""
        self.pop(name, None)
        forget_run_caches(name)


# run=lineage:<dir>: every generation of a lineage end to end (Handler._lineage_runs)
LINEAGE_KEY = "lineage:"


def _run_flags(r) -> list:
    """What is unusual about a recorded run (see anomalies.run_flags)."""
    log = anomalies.replay_log(r.dir.parent, r.name) if hasattr(r, "dir") else None
    flags = anomalies.run_flags(r.meta, log, replay_jobs.cache_check(r.meta.get("cache_dir")))
    # a generation opened from its lineage also carries what the lineage summary flags for it
    cut = anomalies.ends_flag(getattr(r, "ends", None), r.meta.get("divided"))
    flags += [cut] if cut else []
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
                for f in sorted(glob.glob(str(Path(models.default.index_dir) / "views" / "process_catalog_*_v*.json")),
                                key=os.path.getmtime, reverse=True):
                    try:
                        fields = json.loads(Path(f).read_text(encoding="utf-8")).get("listener_fields")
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
        found += [here / f for f in files if stores_mod.is_emitter_db(here / f)]   # any name: by its tables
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
        # lineages kept as one parquet file each, in the root or a folder just inside it
        # (out/<distilled>/<lineage>.parquet): read through a folder of the Explorer's own
        root = Path(root)
        for folder in [root] + (sorted(x for x in root.iterdir() if x.is_dir() and not x.name.startswith("."))
                                if root.is_dir() else []):
            for f in lineages_mod.lineage_files_in(folder):
                found += [Path(p) for p in wb_runs.lineages_at(f)]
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
    # the copy whose data is on this machine kept. A run is one run whether a checkout's
    # workbench ids it "<study>:<name>" (a study with no runs.db) or its record names it
    # plainly, so the key drops that prefix: otherwise another checkout's copy of a run
    # whose output is here showed as a second row, "not on this machine".
    best: dict = {}
    for r in reg:
        rid, st = str(r["run_id"]), str(r["study"])
        k = (r["study"], rid[len(st) + 1:] if rid.startswith(st + ":") else rid)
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
    # within a study, newest first: a study reads as a log of its runs. Runs with no recorded start
    # follow, in the order they had (on this machine first, then seed, start, name)
    newest = lambda x: (x["started_at"] is None, -(x["started_at"] or 0),             # noqa: E731
                        here(x), str(x["seed"]), x["start_gen"] or 0, x["run_id"])
    latest = lambda rs: max((x["started_at"] for x in rs if x["started_at"] is not None), default=None)  # noqa: E731
    out = []
    for st in studies.values():
        vs = [{"variant": v, "n_readable": sum(1 for x in rs if x["lineages"]),
               "runs": sorted(rs, key=newest), "latest": latest(rs)}
              for v, rs in st["variants"].items()]
        # the variant with the most recent run first; undated variants after, readable ones first
        vs.sort(key=lambda x: (x["latest"] is None, -(x["latest"] or 0), x["n_readable"] == 0, x["variant"]))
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
    return [{"workspace": str(Path.cwd()), "study": "lineages on this machine", "title": "No study",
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
                            "check": c, "git_commit": r.meta.get("git_commit"), "code": rp.get("code"),
                            "mode": (rp.get("config") or {}).get("mode"),
                            "size_bytes": _folder_bytes(getattr(r, "dir", None))})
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
    # a run the workbench launched: replayable from its own record (from the start: it keeps no
    # state between generations), every generation it made
    wbrec = replay_jobs.workbench_record(wrun) if wrun is not None and not runner else None
    # a v2ecoli-workflow sweep's branch: replayable from the sweep's launch record, every
    # generation it made (from the start: the sweep keeps no state between generations)
    # a vEcoli run (its Nextflow tasks ran vEcoli's runner): each generation replays with its own command
    vrec = replay_jobs.vecoli_record(d) if not runner and not wbrec else None
    if vrec:
        replayable = sorted(vrec["gens"])
        if not cache:
            cache = Path(vrec["cache"])
    wfrec = replay_jobs.workflow_record(d) if not runner and not wbrec and not vrec else None
    if wfrec:
        replayable = [g["gen"] for g in meta["gens"] if g.get("gen") is not None] if wfrec.get("record") else []
        rcfg = (wfrec.get("record") or {}).get("config") or {}
        if not cache and rcfg.get("cache_dir"):
            cache = replay_jobs.resolve_run_path(rcfg["cache_dir"], Path(wfrec["root"]))
    if wbrec:
        replayable = [g["gen"] for g in meta["gens"] if g.get("gen")]
        if not cache:
            man = wbrec["manifest"]
            sha = (man.get("code_version") or {}).get("git_sha")
            cd = (man.get("params") or {}).get("cache_dir") or replay_jobs._generator_default(sha, man["spec_id"], "cache_dir")
            if cd:
                cache = Path(cd) if Path(cd).is_absolute() else Path(wbrec["workspace"]) / cd
    return {
        "study": ({k: wrun.get(k) for k in ("study", "study_title", "variant", "note", "status", "run_id", "workspace")}
                  if wrun else None),
        "chain": chain,
        "path": str(d), "name": d.name, "run_name": meta["name"], "label": meta["label"], "layout": meta["layout"],
        "experiment_id": meta["experiment_id"], "variant": meta["variant"],
        "seed": meta["seed"], "cache_dir": cfg.get("cache_dir"), "perturbations": meta["perturbations"],
        "generations": cfg.get("generations") or len(meta["gens"]), "history": meta["kept"], "saved_states": states,
        "replayable": replayable, "replays": replays, "is_lineage": True,
        "workbench": ({k: wrun.get(k) for k in ("workspace", "study", "run_id", "out")} if wbrec else None),
        "vecoli": bool(vrec),
        "workflow": ({"root": wfrec["root"], "variant": wfrec["variant"], "seed": wfrec["seed"],
                      "recorded": bool(wfrec.get("record"))} if wfrec else None),
        # the model settings the run recorded from its environment (run_identity.env), which a
        # replay sets again; None when the runner recorded none (then a replay uses code defaults)
        "recorded_env": ((cfg.get("run_identity") or {}).get("env")) if isinstance((cfg.get("run_identity") or {}).get("env"), dict) else None,
        "converted_from": meta.get("converted_from"),
        "start_state_missing": str(resume) if start_missing else None, "start_gen": start,
        "command": f"python scripts/replay_generation.py --run {rel} --generation {{N}}" if runner else None,
        "max_min": meta["max_min"],
        "kept_kind": meta["kept"],
        "opened": sorted((r.generation, r.name) for r in runs.values()
                         if isinstance(r, recorded_mod.RecordedRun) and r.lineage == d),
        "gens": [dict({k: g.get(k) for k in ("gen", "duration_min", "length_from", "wall_seconds", "divided",
                                              "final_dry_mass_fg", "ends")}, flags=gflags.get(g.get("gen"), []))
                 for g in meta["gens"]],
        "code": replay_jobs.code_check(((cfg.get("run_identity") or {}).get("code") or {}).get("commit"))
                if runner else None,
        "cache_check": replay_jobs.cache_check(str(cache)) if cache else None,
        "cache_unknown": cache is None,
    }


def forget_run_caches(name: str):
    """Drop what the handler cached for run ``name``: keys equal to it, or tuples holding it."""
    for attr, v in list(vars(Handler).items()):
        if attr.endswith("_cache") and isinstance(v, dict):
            for k in [k for k in list(v) if k == name or (isinstance(k, tuple) and name in k)]:
                v.pop(k, None)


# what one item of a matched list is called, where a parameter says what it is of
_ONE_OF = {"metabolites": "metabolite", "proteins": "protein", "complexes": "complex", "tus": "transcription unit",
           "tfs": "transcription factor", "reactions": "reaction", "processes": "process"}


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

    def _family(self) -> "str | None":
        """The family of the model this request is about (the Explorer's own, a run's, or one compared with)."""
        m = getattr(self, "model", None)
        try:
            return m.family if m is not None and hasattr(m, "code") else checkout_mod.family_of(checkout_mod.default())
        except checkout_mod.NoCheckout:
            return None

    def _supports(self) -> dict:
        """What the page can offer for the model this request is about (``_supports`` of its family)."""
        return _supports(self._family())

    def _model_name(self) -> str:
        m = getattr(self, "model", None)
        try:
            return checkout_mod.model_name(m.code()["checkout"]) if m is not None and hasattr(m, "code") else checkout_mod.model_name()
        except Exception:                     # noqa: BLE001
            return checkout_mod.model_name()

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
            if not mcp.own_host(self):     # a page whose own name was pointed here (DNS rebinding) reads nothing
                return self._json({"error": "refused: this Explorer answers only to this computer's own address. From another device, "
                                         "tunnel to it (ssh -L), or start it with --allow-host <this name>: see docs/running.md, Safety"}, 403)
            self._route()
        except BrokenPipeError:
            raise
        except lineages_mod.ChangedOutput as e:
            # a distilled file changed after its run: refused with the reason, not shown
            self._json({"error": str(e), "changed_output": True, "run": getattr(e, "run", None)}, 409)
        except Exception as e:
            traceback.print_exc()
            try:
                if run_view.is_missing(e):     # the run left it out: no fault of the Explorer
                    return self._json({"error": run_view.said(e), "not_recorded": True}, 404)
                self._json({"error": f"internal error ({type(e).__name__}): {e}"}, 500)
            except Exception:
                pass

    def do_POST(self):
        try:
            url = urlparse(self.path)
            # a POST changes something (a recording, a replay, a saved comparison, a chat turn at the person's cost):
            # only from this computer, and from a browser only the Explorer's own page. /mcp only reads: an assistant's
            # page on this computer (another port) may use it, and mcp.handle refuses other sites
            page_ok = not mcp.foreign_origin(self.headers.get("Origin")) if url.path == "/mcp" else mcp.own_page(self)
            if not mcp.own_host(self) or not page_ok:
                return self._json({"error": "refused: requests from other sites or other addresses are not accepted"}, 403)
            if url.path == "/mcp":                          # the read-only tools, for an assistant run on its own
                return mcp.handle(self, self.rfile.read(int(self.headers.get("Content-Length") or 0)))
            if url.path == "/api/chat/turn":                # the chat of an Explorer without the workbench
                try:
                    body = json.loads(self.rfile.read(int(self.headers.get("Content-Length") or 0)) or b"{}")
                except ValueError:
                    return self._json({"error": "body is not JSON"}, 400)
                return chat.stream(self, body if isinstance(body, dict) else {})
            if url.path in ("/api/comparison", "/api/comparison-delete", "/api/comparison-molecule", "/api/comparison-contributions"):   # variants compared; kept or removed; one molecule
                try:
                    body = json.loads(self.rfile.read(int(self.headers.get("Content-Length") or 0)) or b"{}")
                except ValueError:
                    return self._json({"error": "body is not JSON"}, 400)
                return comparison_routes.post(self, url.path, body if isinstance(body, dict) else {})
            if url.path not in ("/api/replay", "/api/replay-delete", "/api/replay-unqueue", "/api/record",
                                "/api/ask/focus", "/api/ask/check"):
                return self._json({"error": "not found"}, 404)
            n = int(self.headers.get("Content-Length") or 0)
            try:
                body = json.loads(self.rfile.read(n) or b"{}")
            except ValueError:
                return self._json({"error": "body is not JSON"}, 400)
            if url.path.startswith("/api/ask/"):           # the page's own: what it shows, check an answer
                return ask_routes.post(self, url.path, body if isinstance(body, dict) else {})
            if self.jobs is None:
                return self._json({"error": "this Explorer was started without a runs folder"}, 501)
            if url.path == "/api/record":                   # a new run of this Explorer's model, recorded
                try:
                    seed = int(body.get("seed") or 0)       # an empty seed field: seed 0
                except (TypeError, ValueError):
                    return self._json({"error": "seed must be an integer"}, 400)
                # one generation: until the cell divides (the recorder stops there), capped in case it never does
                family = checkout_mod.family_of(checkout_mod.default())
                cap = replay_jobs.record_cap_s(family)
                # what the model lets a recording turn on (its builder's RECORD), and a medium of its cache's own
                offer = self._record_offer()
                options = [str(k) for k in (body.get("options") or [])]
                unknown = [k for k in options if k not in {o["key"] for o in offer["options"]}]
                if unknown:
                    return self._json({"error": f"this model offers no recording option {', '.join(unknown)}"}, 400)
                media = str(body.get("media") or "") or None
                if media and media not in offer["media"]:
                    return self._json({"error": f"{media} is not one of this model's saved media"}, 400)
                # a cell of another of the model's conditions: from that condition's cache, built first if it is not yet
                cname = str(body.get("condition") or "") or None
                cond = next((c for c in offer.get("conditions") or [] if c["name"] == cname), None) if cname else None
                if cname and cond is None:
                    return self._json({"error": f"{cname} is not one of this model's conditions"}, 400)
                if cond and not cond["own"]:
                    if media:
                        return self._json({"error": "a condition's cell grows in its own medium; a shift to another "
                                                    "medium starts from the Explorer's own cell"}, 400)
                    cache = replay_jobs.condition_cache(replay_jobs.REPO, cond["name"])
                    build = None if cond["built"] else replay_jobs.condition_build_command(
                        replay_jobs.REPO, cond["name"], cond["media"], cache)
                    return self._json(*self.jobs.record(str(cache), str(body.get("name") or ""), seed=seed,
                                                        duration_s=cap, options=options, condition=cond["name"],
                                                        build=build))
                return self._json(*self.jobs.record(self.index.meta.get("cache_dir"), str(body.get("name") or ""),
                                                    seed=seed, duration_s=cap, options=options, media=media))
            if url.path == "/api/replay-delete":            # one replay's folder and log, from the run page
                reply, code = self.jobs.delete(str(body.get("name") or ""))
                if code == 200 and hasattr(self.runs, "forget"):
                    self.runs.forget(reply["deleted"])
                return self._json(reply, code)
            try:
                gen = int(body.get("generation"))
            except (TypeError, ValueError):
                return self._json({"error": "generation must be an integer"}, 400)
            if url.path == "/api/replay-unqueue":
                return self._json(*self.jobs.unqueue(str(Path(body.get("dir", "")).resolve()), gen))
            if hasattr(self.runs, "refresh"):
                self.runs.refresh()
            info = lineage_info(body.get("dir", ""), self.runs)
            if "error" in info:
                return self._json(info, 404)
            mode = "exact" if body.get("mode") == "exact" else "today"
            self._json(*self.jobs.start(info, gen, queue=bool(body.get("queue")), mode=mode))
        except BrokenPipeError:
            raise
        except Exception as e:
            traceback.print_exc()
            self._json({"error": f"internal error ({type(e).__name__}): {e}"}, 500)

    def _route(self):
        url = urlparse(self.path)
        qs = {k: v[0] for k, v in parse_qs(url.query).items()}
        # a request about a run is answered from the model of the cache that run used
        if qs.get("run") and qs["run"] not in self.runs and hasattr(self.runs, "refresh"):
            self.runs.refresh()
            if qs["run"] not in self.runs and hasattr(self.runs, "open_recorded"):
                self.runs.open_recorded(qs["run"])
        run = self.runs.get(qs.get("run", ""))
        if qs.get("model") in self.models.compared:
            # a request about the model in Compare with (a molecule's counterpart): answered from that model,
            # whatever run of this model is open
            self._use(self.models.compared[qs["model"]])
        elif run is not None:
            # its model (cache and settings); a run whose cache is gone: the Explorer's own (and flagged)
            self._use(self.models.for_run(run))
            # a molecule of this model asked about in a run of the model compared with (a card switched to
            # that model): its counterpart there. One with none, or more than one candidate, is not there.
            key = next((k for k, m in self.models.compared.items() if m is self.model), None)
            if key is not None and qs.get("id"):
                qs["id"] = self._counterpart_id(key, qs["id"])
            if key is not None and qs.get("path") and url.path == "/api/process":
                qs["path"] = self._counterpart_id(key, qs["path"], "process:")
        if url.path in ("/", "/index.html"):
            self._send(200, (STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
        elif url.path == "/api/how":
            # how the model is made, data files to recorded run, for the model shown: ParCa's pipeline
            # (model_flow.py) for the ParCa lineage; another family's own (its model_pipeline view)
            if not self._supports()["pipeline"]:
                self._json({"error": f"model pipeline not available for {self._model_name()}"}, 404)
                return
            if not self._supports()["parca"]:
                try:
                    view = self.model.pipeline()
                except builders.BuildFailed as e:
                    self._json({"error": f"model pipeline unreadable: {e}"}, 500)
                    return
                try:
                    cat = self.catalog() if self.catalog else None
                except Exception:              # noqa: BLE001
                    cat = None
                self._json(dict(view, model_name=self._model_name(),
                                n_processes=len((cat or {}).get("processes") or {}) or None,
                                n_species=sum(len(e.get("compartments") or []) for e in self.index.entries.values()
                                              if e.get("in_model")),
                                n_reactions=len(self.index.reactions), n_runs=len(self.runs) if self.runs else 0))
                return
            try:
                cat = self.catalog() if self.catalog else None
            except Exception:                  # noqa: BLE001 -- the page says the cell's counts are unknown
                cat = None
            try:
                n_runs = len(self.runs)
            except TypeError:
                n_runs = None
            meta = dict(self.index.meta, model_source=_model_source(self.index.meta.get("cache_dir")))
            self._json(model_flow_mod.model_flow(meta, cat, n_runs))
        elif url.path == "/api/meta":
            # which workspace this Explorer serves, so a launcher can tell it from another one
            asked = qs.get("run", "")
            # a run named that cannot be opened: why, so the page says so instead of quietly showing another
            run_error = None if not asked or asked in self.runs else (
                REFUSED.get(asked) or f"no run {asked!r} here: it may have been moved or deleted, or its output cleared")
            m_ = getattr(self, "model", None) or (self.models.default if self.models is not None else None)
            mc = m_.code() if m_ is not None and hasattr(m_, "code") else None
            self._json(dict(self.index.meta, model_source=_model_source(self.index.meta.get("cache_dir")),
                            organism=_organism(self.index.meta.get("flat_dir")), run_error=run_error,
                            # which code reads this model, and the settings it runs with: a run's model is
                            # its code, its cache and the settings it ran with
                            model_code=({k: mc.get(k) for k in ("name", "branch", "commit", "checkout", "other")}
                                        if mc else None),
                            model_settings=(dict(m_.settings) if m_ is not None and getattr(m_, "settings", None)
                                            else None),
                            code=replay_jobs.explorer_code(),           # what a replay here runs with
                            # the code this process loaded, and its pid: a launcher restarts it when stale
                            started=STARTED,
                            # the model this Explorer reads, by its own name: the page calls itself after it
                            model_name=self._model_name(),
                            identity=_identity_of(m_),
                            supports=self._supports(),
                            recorder=replay_jobs.RECORDERS.get(self._family() or "v2ecoli"),
                            compare_models=list(self.models.compared),
                            # how many of the model's parts are processes and how many steps (its catalog):
                            # a model of processes alone has no order within a step
                            part_kinds=_part_kinds(self.catalog),
                            serves_workspace=str(WORKSPACES[0].resolve()) if WORKSPACES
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
                self._json({"error": "unknown identifier"}, 404)
            else:
                self._json(self._reactions(eid, qs))
        elif url.path == "/api/models":
            self._json(self._models_list())
        elif url.path == "/api/vs-entity":
            self._json(*self._vs_entity(qs))
        elif url.path == "/api/compare":
            self._json(*self._compare(qs))
        elif url.path == "/api/runs":
            if hasattr(self.runs, "refresh"):
                self.runs.refresh()
            out = []
            for r in self.runs.values():
                cache = Path(r.meta["cache_dir"]).resolve()
                mk = self.models.key_of(cache)
                # a compared model's build is that model's family's (viva-mgen's datasets folder)
                exists = checkout_mod.has_build(cache, path=self.models.compared[mk].checkout
                                                if mk not in (None, "this") else None)
                # the cache the run points to was rebuilt after it was recorded: its own model build
                # is gone, so model values beside its counts are the new build's; its per-gene records
                # (stored by position) are read only when the new build has the run's layout. None when it
                # is the same build.
                rebuilt, same_layout = None, False
                if exists and r.meta.get("sim_data_sha256"):
                    m = self.models.default if cache == self.models.default.cache else self.models.for_cache(cache)
                    now = m.index.meta.get("sim_data_sha256")
                    if now and now != r.meta["sim_data_sha256"]:
                        rebuilt = now
                        same_layout = bool(r.meta.get("layout")) and r.meta["layout"] == _model_layout(m)
                mf = self._medium_flag(r, cache) if exists else None
                out.append(dict(r.summary(), model=cache.name,
                                model_default=cache == self.models.default.cache,
                                # which model it is a run of: this one, or one compared with (its key)
                                model_key=mk,
                                cache_exists=exists, rebuilt_build=rebuilt,
                                # the run's own medium when its model is not here (the Explorer then shows
                                # its own model, whose condition is not the run's); None if not recorded
                                cache_media=None if exists else _cache_media(cache),
                                cache_check=replay_jobs.cache_check(str(cache)),
                                flags=_run_flags(r) + ([anomalies.rebuilt_flag(r.meta, rebuilt, r.name, same_layout)] if rebuilt else [])
                                + ([mf] if mf else []),
                                generation=r.meta.get("generation", 1),
                                replay=r.meta.get("replay")))
            self._json({"runs": out, "lineages": discover_lineages(LINEAGE_ROOTS, self.runs)})
        elif url.path == "/api/parameter":                   # one of the model's own numbers, and where it goes
            self._json(*self._parameter(qs))
        elif url.path == "/api/own-parameters":              # the constants a molecule's page lists in a panel of their own
            lists = {k: self._catalog_rows("parameters", {"sub": k})[0][1] for k in catalog_mod.OWN_LISTS} \
                if self._supports()["parca"] else {}
            self._json({"rows": catalog_mod.own_parameters(lists, qs.get("id", ""))})
        elif url.path == "/api/tf-bound":
            self._json(*self._tf_bound(qs))
        elif url.path == "/api/forks":
            self._json(*self._forks(qs))
        elif url.path == "/api/tf-positions":
            self._json(*self._tf_positions(qs))
        elif url.path == "/api/tu-structure":
            self._json(*self._tu_structure(qs))
        elif url.path == "/api/made-so-far":
            self._json(*self._made_so_far(qs))
        elif url.path == "/api/tu-ticks":
            self._json(*self._tu_ticks(qs))
        elif url.path == "/api/growth":
            self._json(*self._growth(qs))
        elif url.path == "/api/ribosomes":
            self._json(*self._ribosomes(qs))
        elif url.path == "/api/baseline-run":
            self._json(*self._baseline_run(qs))
        elif url.path == "/api/behaviour-counts":
            self._json(*self._behaviour_counts(qs))
        elif url.path == "/api/unique_pools":
            self._json(*self._unique_pools(qs))
        elif url.path == "/api/homeostatic":
            self._json(*self._homeostatic(qs))
        elif url.path == "/api/rnap-positions":
            self._json(*self._rnap_positions(qs))
        elif url.path == "/api/checks":
            self._json(*self._checks(qs))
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
        elif url.path == "/api/process-reports":
            self._json(*self._process_reports(qs))
        elif url.path == "/api/process-map":
            run = self._run(qs)
            if run is None:
                self._json(*self._no_run(qs))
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
        elif url.path == "/api/record-options":           # what "Record a run" offers for this model
            self._json(self._record_offer())
        elif url.path == "/api/media":
            if not self._supports()["media"]:
                self._json({"error": f"media and conditions not available for {self._model_name()}"}, 404)
                return
            self._json(*self._media(qs))
        elif url.path == "/api/cell":
            self._json(*self._cell(qs))
        elif url.path == "/api/compartments":             # each compartment: what is in it, what moves in and out
            self._json(*self._compartments())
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
            if rec is not None:                    # the model's own columns too, so one the run left out can be named
                from viva_wholecell_explorer_builders import whole_cell
                cat = measurements_mod.with_declared_columns(cat, whole_cell(self._family()))
            meas = measurements_mod.measurements(cat, rec)
            nm = self._measure_new_missing(run, meas) if run is not None else None
            if run is not None and qs.get("lists") == "1":     # asked for by Measurements pages only:
                self._describe_lists(run, meas)                  # the first time takes seconds
            self._json(dict(meas, run=run.name if run else None, new_missing=nm,
                            kept=getattr(run, "kept", None) if run is not None else None))
        elif url.path == "/api/recorded":
            self._json(*self._recorded(qs))
        elif url.path == "/api/molecule-recorded":
            # what the selected run recorded about this entity (its counts, listeners naming it)
            run = self._run(qs)
            eid = qs.get("id", "")
            v = run_view.entity_series(run, eid, self.index, self.regulation() if self.regulation else None) \
                if run is not None and eid in self.index.entries else None
            if v is None:          # an answer, not an error: a 404 is logged as one in the browser
                self._json({"none": True, "note": "not recorded in this run"})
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
        elif url.path == "/api/replay-plan":
            # can this generation be replayed exactly (the run's code, packages, cache, settings)?
            try:
                gen = int(qs.get("generation", ""))
            except ValueError:
                return self._json({"error": "generation must be an integer"}, 400)
            info = lineage_info(qs.get("dir", ""), self.runs)
            if "error" in info:
                return self._json(info, 404)
            self._json(replay_jobs.exact_plan(info, gen, workbench=replay_jobs.workbench_record(info.get("workbench")),
                                              workflow=replay_jobs.workflow_record(info["path"]) if info.get("workflow") else None))
        elif url.path == "/api/replay-diff":
            # where a replay differs from its original: the columns its check flagged, each
            # as recorded in both (the whole-cell page's "Where it differs")
            run = _as_written(self.runs.get(qs.get("run", "")))
            rp = (run.meta.get("replay") or {}) if run is not None else {}
            c = rp.get("check") or {}
            if not rp or not c.get("compared"):
                return self._json({"error": "not a replay compared with its original"}, 404)
            cols = [d["column"] for d in c.get("differences") or [] if d.get("column")]
            out = replay_jobs.replay_vs_original(run.dir, run.meta, cols)
            out["differences"] = c.get("differences") or []
            self._json(out, 404 if "error" in out else 200)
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
            if meta is None:
                self._json({"error": "unknown lineage or column"}, 404)
            elif not ok:
                # a lineage that did not keep this column: an answer (the page says so), not an error --
                # a 404 is logged in the browser as one, on every page that asks
                self._json({"column": col, "label": col.split("__")[-1], "unit": "", "time": [], "values": [],
                            "generations": [], "divisions": [], "not_kept": True})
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
            if e:
                e = dict(e, **self._rna_role(e.get("id") or qs.get("id", "")))
            self._json(e if e else {"error": "unknown identifier"}, 200 if e else 404)
        elif url.path == "/api/ai/status":                   # what the chat of an Explorer on its own can answer with
            if mcp.foreign_origin(self.headers.get("Origin")):
                return self._json({"error": "requests from other sites are refused"}, 403)
            self._json(chat.status())
        elif url.path == "/mcp":                             # MCP over HTTP: JSON-RPC by POST, no event stream
            self._json({"error": "POST JSON-RPC to /mcp (MCP Streamable HTTP); this server sends no event stream"}, 405)
        elif url.path.startswith("/api/ask/"):
            # small cited answers for a chat (ask.py); the workbench plugin forwards to these
            ask_routes.get(self, url.path, qs)
        elif url.path == "/api/player":                       # the Cell player: a run's ticks and declared quantities
            player_routes.meta(self, qs)
        elif url.path == "/api/player-frames":                # ... and its chromosome, a few ticks at a time
            player_routes.frames(self, qs)
        elif url.path == "/api/player-focus":                 # ... and one protein followed through it
            player_routes.focus(self, qs)
        elif url.path == "/api/player-process":               # ... and one process drawn as its own picture
            player_routes.process(self, qs)
        elif url.path == "/api/genome":                       # the Genome page: every gene where the model puts it
            genome_routes.get(self, qs)
        elif url.path == "/api/genome-values":                # ... and each gene's mRNA in a run
            genome_routes.values(self, qs)
        elif url.path == "/api/metabolism-map":               # the Metabolism page: a run's fluxes on a map
            metabolism_routes.get(self, qs)
        elif url.path == "/api/metabolic-network":            # the Metabolic network page: the model's own network
            network_routes.get(self, qs)
        elif url.path == "/api/metabolic-network-frames":     # ... and its fluxes, a few ticks at a time
            network_routes.frames(self, qs)
        elif url.path == "/api/player-molecules":             # ... and its transcripts and ribosomes, each on its own
            player_routes.molecules(self, qs)
        elif url.path == "/api/contributions":                # ... one molecule's difference, by process
            comparison_routes.side_contributions(self, qs)
        elif url.path == "/api/compare-measurements":         # Compare with / Multiseed: every recorded field
            comparison_routes.side_measurements(self, qs)
        elif url.path in ("/api/comparisons", "/api/comparison", "/api/comparison.csv", "/api/comparison-molecule", "/api/comparison-contributions"):
            comparison_routes.get(self, url.path, qs)          # variants compared (comparisons.py)
        else:
            self._json({"error": "not found"}, 404)


    def _no_run(self, qs) -> tuple:
        """Why a request about a run has none: the run it names cannot be found, or there is none."""
        name = qs.get("run", "")
        if name in REFUSED:
            return {"error": REFUSED[name], "changed_output": True, "run": name}, 409
        if name:
            return {"error": f"run {name!r} not found (moved, deleted, or output cleared)"}, 404
        return {"error": "no recorded runs"}, 404

    def _run(self, qs):
        """The run a request names (opened by name if it is a generation not opened yet); None when it
        names none -- the model's own values, never a recording nobody asked for (the first one may be
        weeks old, of another model) -- or when the named run cannot be found (never another run's
        data under its name)."""
        name = qs.get("run", "")
        if not name:
            got = None
        else:
            got = self.runs.get(name)
            if got is None and hasattr(self.runs, "open_recorded"):
                try:
                    got = self.runs.open_recorded(name)
                except Exception:                    # noqa: BLE001 -- not openable: not found
                    got = None
        return _as_written(got)

    # ---- what differs from the compared run, lineage or seeds
    def _compare_sides(self, qs) -> "dict | None":
        """The two sides of what Compare with or Multiseed compares now, as samples a comparison of variants takes:
        {"mode", "groups": [{name, samples}, {name, samples}]}, this side first; None without a comparison."""
        run = self._run(qs)
        if run is None:
            return None
        if qs.get("vsl"):
            mine = getattr(run, "lineage", None) or (run.meta.get("replay") or {}).get("source_run")
            other = qs["vsl"]
            if not mine or lineages_mod.lineage_meta(other) is None:
                return None
            seeds = qs.get("seeds") == "1"
            reg = run_registry(wait=False)

            def side(d):
                if seeds:
                    got = [{"lineage": x["path"], "label": x.get("label") or x["path"]}
                           for x in wb_runs.seed_set(d, reg)["seeds"]]
                    if got:
                        return got
                p = str(Path(d).resolve())
                return [{"lineage": p, "label": (lineages_mod.lineage_meta(p) or {}).get("label") or Path(p).name}]
            label = qs.get("vslabel") or (lineages_mod.lineage_meta(other) or {}).get("label") or Path(other).name
            here = (lineages_mod.lineage_meta(mine) or {}).get("label") or Path(str(mine)).name
            return {"mode": "seeds" if seeds else "lineage",
                    "groups": [{"name": f"this {'variant' if seeds else 'lineage'} ({here})", "samples": side(mine)},
                               {"name": label, "samples": side(other)}]}
        name = qs.get("cmp", "")
        if not name or name == run.name:
            return None
        return {"mode": "generation", "groups": [{"name": f"this run ({run.name})", "samples": [{"run": run.name, "label": run.name}]},
                                                 {"name": name, "samples": [{"run": name, "label": name}]}]}

    def _behaviour(self, qs):
        """Which molecules differ from what Compare with or Multiseed compares now: (marks by entity, the compared
        side's name, how many molecules both recorded, how it was done); None without a comparison. The analysis
        is Compare variants' (comparison_routes.side_marks)."""
        from viva_wholecell_explorer import behaviour
        sides = self._compare_sides(qs)
        if sides is None:
            return None
        ref = sides["groups"][1]["name"]
        how = {"mode": sides["mode"], "n_mine": 0, "n_ref": 0, "tested": False}
        try:
            res, marks = comparison_routes.side_marks(self, sides)
        except ValueError as e:
            return {}, ref, 0, dict(how, methods=f"Not compared: {e}.")
        both = sum(a is not None and b is not None for a, b in zip(res["means"][0], res["means"][1]))
        return marks, ref, both, dict(how, n_mine=res["groups"][0]["n"], n_ref=res["groups"][1]["n"],
                                      methods=behaviour.how(res), tested=bool(res["contrasts"][0]["tested"]),
                                      key=behaviour.key(res), warning=(res.get("versions") or {}).get("warning"))

    # ---- what differs between the open run and a reference (the baseline model, or another run)
    _diff_cache: dict = {}

    def _model_of(self, run):
        return self.models.for_run(run)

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
            return self._no_run(qs)
        ref_name = qs.get("ref") or "main"
        ref_run = None if ref_name == "main" else (self.runs.get(ref_name) or
                                                   (self.runs.open_recorded(ref_name) if hasattr(self.runs, "open_recorded") else None))
        _as_written(ref_run)
        if ref_name != "main" and ref_run is None:
            return {"error": f"no run {ref_name!r}"}, 404
        # a run whose model build is not on this machine cannot be compared: say so, rather than
        # silently comparing the Explorer's own model with itself ("same model")
        for r_ in (run, ref_run):
            c_ = r_.meta.get("cache_dir") if r_ is not None else "-"
            if r_ is not None and not (c_ and checkout_mod.has_build(c_)):
                # its code can still be compared: that needs only what the run wrote
                return {"error": f"the model build of {r_.name} is not on this machine, so its parameters "
                                 "cannot be compared", "no_model": True,
                        # an answer the page shows (the chip says why), not an error: a 404 is logged in the
                        # browser on every page of such a run
                        "code": self._code_diff(run, ref_run)}, 200
        ma, mb = self._model_of(run), (self._model_of(ref_run) if ref_run is not None else self.models.default)
        same_model = Path(ma.cache).resolve() == Path(mb.cache).resolve()
        key = (str(Path(ma.cache).resolve()), str(Path(mb.cache).resolve()))
        model = self._diff_cache.get(key)
        if model is None:
            if same_model:
                model = {"species_new": [], "species_removed": [], "reactions_new": [], "reactions_removed": [],
                         "inputs": [], "refit": [], "refit_small": {}, "params_only": {}, "categories": {}}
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
        # what each category's table marks (catalog.overlay_setup marks a row whose entity is here)
        tfs = {str(t.get("id")) for t in (reg_a.get("tfs") or [])}
        kind_of = lambda e: (ma.index.entries.get(e) or {}).get("kind")        # noqa: E731
        per = {"parameters": len(model["inputs"]) + len(model["refit"]) + len(perts),
               "tus": sum(1 for e in ents if e in tus), "proteins": sum(1 for e in ents if e in mons),
               "complexes": sum(1 for e in ents if "complex" in str(kind_of(e) or "")),
               "metabolites": sum(1 for e in ents if kind_of(e) in catalog_mod.METABOLITE_KINDS),
               "tfs": sum(1 for e in ents if e in tfs),
               "reactions": sum(1 for e in ents if e in ma.index.reactions)}
        label = "the baseline model" if ref_run is None else ref_run.name
        code = self._code_diff(run, ref_run)
        # which ParCa built each model: when both are main's ParCa (the shipped fixture, a fresh run)
        # and nothing was perturbed, the models differ only by which ParCa built them -- not a variant
        from viva_wholecell_explorer.parca_source import only_parca_differs
        pa, pb = _model_source(str(ma.cache)), _model_source(str(mb.cache))
        parca_only = only_parca_differs(pa, pb, same_model, perts)
        # why the run's cell is set up differently from the reference, the strongest reason first:
        # perturbed or its own model build ("variant"); its model built by older code than this
        # checkout ("older"); built by another ParCa of main ("parca"); none when the model and the
        # starting state are the same -- what its code records is a separate matter (Measurements)
        # Against another run, only what tells the two apart: perturbations ("variant"), another ParCa
        # of the same model ("parca"), else different model builds ("model"); a model built by older
        # code than this checkout is about the run alone, so that reason is only against the baseline
        cc = replay_jobs.cache_check(str(ma.cache)) if not same_model and ref_run is None else None
        older = bool(cc) and cc.get("fresh") is False and not cc.get("missing")
        reason = ("variant" if perts else "older" if older else "parca" if parca_only
                  else None if same_model else "model" if ref_run is not None else "variant")
        return {"run": run.name, "ref": ref_name, "ref_label": label, "same_model": same_model, "code": code,
                "parca": {"run": pa, "ref": pb, "only": parca_only}, "reason": reason,
                "older": cc if older else None,
                "model_a": Path(ma.cache).name, "model_b": Path(mb.cache).name,
                "perturbations": perts, "model": model, "by_entity": ents, "per_category": per,
                "refit_threshold": differences_mod.REFIT_THRESHOLD}, 200

    _cell_cache: dict = {}

    def _cell(self, qs):
        """The whole cell over a run: masses, volume, growth, replication."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        spec = units_mod.spec_for(self)
        if spec is None:
            return {"error": f"{self._model_name()} declares no whole-cell quantities", "run": run.name}, 404
        if not run_view.CellSeries.available(run):
            return {"error": "no listener time series recorded for this run (requires Parquet output)",
                    "run": run.name}, 404
        cs = self._cell_cache.get(run.name)
        if cs is None:
            cs = self._cell_cache[run.name] = run_view.CellSeries(run, spec)
        rnd = lambda a: [None if not np.isfinite(v) else run_view.sent(v) for v in a]
        return {"run": run.name, "summary": run.summary(), "time": rnd(cs.time),
                "series": {k: rnd(v) for k, v in cs.series.items()}, "units": cs.units,
                "no_unit": list(getattr(cs, "no_unit", [])),          # the quantities the page must say have none
                "events": cs.events(), "cell": cs.summary(), "divided": bool(run.meta.get("divided")),
                "ends": getattr(run, "ends", None),
                # what to draw, as the model declares it: each panel's quantities by key (not their columns)
                "panels": [dict(p, series=[{"key": x["key"], "label": x["label"]} for x in p["series"]])
                           for p in run_view.panels_said(spec["panels"], cs.series, getattr(cs, "no_unit", []))],
                "not_kept": run_view.not_kept(spec["panels"], cs.series),
                "sources": spec.get("sources") or [],
                "counts_unique": any(q.get("unique") for q in run_view.CellSeries.quantities(spec))}, 200

    def _compartments(self):
        """The model's compartments, each with the molecules in it by kind, their copies at the start and the
        reactions that move a molecule into or out of it (the lists' compartment filters, by tag)."""
        rows = catalog_mod.compartments(self.index)
        if not rows:
            return {"error": f"{self._model_name()} names no compartments"}, 404
        return {"compartments": rows}, 200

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
            return self._no_run(qs)
        if not (run.meta.get("parquet_dir") or hasattr(run, "read_history")):
            return {"error": "no per-time-step output recorded for this run", "run": run.name}, 404
        v = self._recorded_cache.get(run.name)
        if v is None:
            v = self._recorded_cache[run.name] = run_view.recorded_columns(run, index=self.index)
        return dict(v, run=run.name, summary=run.summary()), 200

    def _run_molecule(self, qs):
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        eid = qs.get("id", "")
        e = self.index.entries.get(eid)
        if e is None:
            return {"error": "unknown identifier"}, 404
        if eid.startswith("unique:"):
            v = run.unique(eid.split(":", 1)[1])
            out = {"run": run.summary(),
                   "matches_index": run.meta["sim_data_sha256"] == self.index.meta.get("sim_data_sha256"),
                   "species": [dict(v, partition=[], metabolism=None)] if v else []}
            if not v:
                out["not_recorded"] = _not_recorded(run, e)
            return out, 200
        species, missing = [], []
        for c in e["compartments"]:
            v = self._tu_mrna(run, c["species"]) or run.species(c["species"])
            if v is not None and not v.get("tu_mrna"):
                v["partition"] = run.partition(c["species"])
                v["metabolism"] = self._metabolism_split(run, c["species"])
                v["rrna_partial"] = self._tu_rrna(run, c["species"])
            if v is not None:
                species.append(v)
            else:
                missing.append({"species": c["species"], "why": molecule_ids.why_missing(run, c["species"])})
        wu = run.writer_unique()
        for v in species:
            for w in v["writers"]:
                if w["writer"] in wu:
                    w["unique"] = wu[w["writer"]]
        out = {"run": run.summary(),
               "matches_index": run.meta["sim_data_sha256"] == self.index.meta.get("sim_data_sha256"),
               "species": [s for s in species if s is not None],
               "missing": missing}              # the compartments it is in that the run has no count for, and why
        if not out["species"]:
            out["not_recorded"] = _not_recorded(run, e)
        return out, 200


    def _models_list(self) -> dict:
        """This Explorer's model and the models it can be compared with (``--compare-with``)."""
        def one(key, m):
            code = m.code()
            return {"key": key, "name": checkout_mod.model_name(code["checkout"]), "checkout": code.get("name"),
                    "branch": code.get("branch"), "build": m.cache.name,
                    "organism": _organism_of(m) or {}}
        return {"model": one("this", self.models.default),
                "compare": [one(k, m) for k, m in self.models.compared.items()]}

    _matches: dict = {}                      # compared model's key -> (matches, this name, other name)

    def _matched(self, key):
        """This model's molecules, reactions and processes paired with another's (``matching.match``):
        built once per compared model, when both models' views are ready; None until then, or for no
        such model."""
        other = self.models.compared.get(key)
        if other is None:
            return None
        if key not in self._matches:
            a = self.models.default
            if a.catalog().get("unavailable") or other.catalog().get("unavailable"):
                return None                   # a catalog still building: matched once it is ready
            db = lambda m: ((_identity_of(m).get("database") or {}) if isinstance(_identity_of(m).get("database"), dict)
                            else {"name": _identity_of(m).get("database")}).get("name")
            same = a.family == other.family or bool(db(a) and db(a) == db(other))
            self._matches[key] = (matching_mod.match(matching_mod.Side(a.index, a.regulation(), a.catalog(), same),
                                                     matching_mod.Side(other.index, other.regulation(), other.catalog(), same)),
                                  checkout_mod.model_name(), checkout_mod.model_name(other.code()["checkout"]))
        return self._matches[key]

    _action_pairs: dict = {}                  # (compared key, this run, its run) -> process pairs by what they did

    def _matched_for(self, key, qs):
        """The matching with the compared model (``_matched``), its processes paired by what they did when a run
        of each model is named (``?run=`` this model's, ``?vsrun=`` the other's: matching.match_processes_by_action),
        then by name for the rest."""
        got = self._matched(key)
        if got is None:
            return None
        ra, rb = (_as_written(self.runs.get(qs.get(k, ""))) for k in ("run", "vsrun"))
        if not (ra is not None and rb is not None and hasattr(ra, "offsets") and hasattr(rb, "offsets")):
            return got
        k = (key, ra.name, rb.name)
        if k not in self._action_pairs:
            matched = got[0]
            rename = {}
            for kind in ("proteins", "metabolites", "complexes", "tus"):
                rename.update({a: v["id"] for a, v in matched[kind]["pairs"].items()})
            try:
                pairs = matching_mod.match_processes_by_action(matching_mod.process_profile(ra, rename.get),
                                                               matching_mod.process_profile(rb, lambda x: x))
            except Exception:                 # noqa: BLE001 -- a run that cannot be read: the name pairs stand
                traceback.print_exc()
                pairs = {}
            self._action_pairs[k] = pairs
        pairs = self._action_pairs[k]
        if not pairs:
            return got
        matched = dict(got[0])
        old = matched["processes"]
        other = self.models.compared[key]
        label = lambda p: ((other.catalog().get("processes") or {}).get(p) or {}).get("label") or p
        byact = {f"process:{a}": {"id": f"process:{v['id']}", "name": label(v["id"]),
                                  "basis": f"{matching_mod.BASIS['action']} ({v['shared']} shared, overlap {v['score']:.2f})"}
                 for a, v in pairs.items()}
        taken = {v["id"] for v in byact.values()}
        new_pairs = dict(byact)
        for a, v in old["pairs"].items():                # by role (many to one) or name, where what they did paired neither
            if a not in new_pairs and (v.get("how") == "role" or v["id"] not in taken):
                new_pairs[a] = v
                taken.update(v.get("peers") or [v["id"]])
        ids_b = [x["id"] for x in old["only_b"]] + [v["id"] for v in old["pairs"].values()]
        matched["processes"] = dict(old, pairs=new_pairs,
                                    only_a=[x for x in list(old["pairs"]) + old["only_a"] if x not in new_pairs],
                                    only_b=[{"id": y, "name": label(y.split(":", 1)[1])} for y in dict.fromkeys(ids_b) if y not in taken])
        return matched, got[1], got[2]

    def _counterpart_id(self, key, eid, prefix=""):
        """An id of this model (a molecule, a reaction; a process path with ``prefix`` "process:") in the compared
        model ``key``: its matched counterpart's; its own when it is not this model's (already the other's); none
        ("") when this model's has no single counterpart."""
        got = self._matched(key)
        for v in (got[0] if got else {}).values():
            if prefix + eid in v["pairs"]:
                return v["pairs"][prefix + eid]["id"][len(prefix):]
        idx = self.models.default.index
        mine = bool(prefix) or eid in idx.entries or eid in (getattr(idx, "reactions", None) or {})
        return "" if mine else eid

    def _vs_entity(self, qs):
        """A molecule's counterpart in the model in Compare with (``?id=&with=<key>``): the pair and what it
        rests on, or that there is none, or more than one candidate."""
        key = qs.get("with", "")
        if key not in self.models.compared:
            return {"error": f"no model {key!r} to compare with"}, 404
        got = self._matched_for(key, qs)
        if got is None:
            return {"pending": True}, 200          # a catalog still building: asked again
        matched, this_name, other_name = got
        eid = qs.get("id", "")
        for kind, v in matched.items():
            if eid in v["pairs"]:
                return {"kind": kind, "pair": v["pairs"][eid], "other": other_name}, 200
            if eid in v["ambiguous_a"]:
                return {"kind": kind, "pair": None, "ambiguous": True, "other": other_name}, 200
        return {"pair": None, "other": other_name}, 200

    def _compare(self, qs):
        """This Explorer's model beside another (``?with=<key>`` from /api/models): what each is, whose code
        and which build, what the Explorer can show for each, their sizes and their processes."""
        key = qs.get("with", "")
        other = self.models.compared.get(key)
        if other is None:
            return {"error": f"no model {key!r} to compare with",
                    "compare": list(self.models.compared)}, 404
        try:
            a = compare_mod.describe(self.models.default, "this", checkout_mod.model_name(), _supports(),
                                     organism=_organism_of(self.models.default))
            b = compare_mod.describe(other, key, checkout_mod.model_name(other.code()["checkout"]),
                                     _supports(other.family), organism=_organism_of(other))
        except Exception as e:                # noqa: BLE001 -- a model whose views cannot be built says why
            traceback.print_exc()
            return {"error": f"could not describe the models: {type(e).__name__}: {e}"}, 500
        out = compare_mod.overview(a, b)
        got = self._matched(key)
        if got is not None:
            out["matched"] = matching_mod.summary(got[0])
        return out, 200

    _facts_cache: dict = {}

    def _model_facts(self, run) -> dict:
        """What the run's model is made of, read once per model: the two replichore lengths (where
        the terminus is), the order of the lists listeners write, and how many of each entity it
        has (what a list's length means). From the model-facts view, built by the model's code."""
        cache = str(Path(self._model_of(run).cache).resolve())
        if cache not in self._facts_cache:
            m = self._model_of(run)
            f = m.facts()
            facts: dict = {"replichores": f.get("replichores"), "genome": f.get("genome"),
                           "protein_parts": f.get("protein_parts"), "sizes": dict(f.get("sizes") or {})}
            if "ids" in f:
                facts["ids"], facts["trna_aa"] = f["ids"], f.get("trna_aa")
            sz = facts["sizes"]
            try:
                n = len(m.regulation().get("attenuated") or [])
                if n:
                    sz["attenuated transcription unit"] = n
            except Exception:                    # noqa: BLE001
                pass
            try:                                 # the kinetic reactions metabolism uses (one fewer than the model's list)
                kin = (m.catalog().get("flags") or {}).get("kinetic_reactions") or []
                if kin:
                    sz["kinetically constrained reaction"] = len(kin)
            except Exception:                    # noqa: BLE001
                pass
            self._facts_cache[cache] = facts
        return self._facts_cache[cache]

    def _replichores(self, run) -> "list | None":
        return self._model_facts(run)["replichores"]

    _list_cache: dict = {}

    def _describe_lists(self, run, meas) -> None:
        """Say, for each list field, what one value of it is (measurements.describe_list), from the
        run's own output: its length (sampled) against the model's entities."""
        cols = [f["column"] for a in meas.get("areas") or [] for L in a["listeners"] for f in L["fields"]
                if f.get("array") and f.get("recorded")]
        if not cols:
            return
        cached = self._list_cache.get(run.name)
        if cached is None:
            nonzero: set = set()
            try:
                cached = (run_view.vector_lengths(run, cols, nonzero=nonzero), nonzero)
            except Exception:                    # noqa: BLE001 -- unread: left as they were
                cached = ({}, None)
            self._list_cache[run.name] = cached
        lengths, nonzero = cached
        facts = self._model_facts(run)
        sizes = facts["sizes"]
        # "drawn on each tRNA's page": tRNAs have no table of their own, so the pages themselves, in the
        # listener's order (amino acids and NTPs link to their Metabolites tab instead)
        ids = facts.get("ids") or {}
        b = lambda x: x.rsplit("[", 1)[0]                                    # noqa: E731
        short = lambda x: self.index.entries.get(b(x), {}).get("short") or b(x)  # noqa: E731
        pages = {"each tRNA's page": [{"id": b(x), "name": f"{short(x)} ({b(x).removesuffix('-tRNA')})"}
                                      for x in ids.get("tRNA", [])]}
        for kind in ("importer", "exporter"):        # growth_limits' aa_importers/aa_exporters: each one's count
            pages[f"each amino acid {kind}'s page"] = [{"id": b(x), "name": short(x)}
                                                       for x in ids.get(f"amino acid {kind}", [])]
        for kind in ("unprocessed RNA", "mature RNA", "RNA maturation enzyme"):   # rna_maturation_listener
            pages[f"each {kind}'s page"] = [{"id": b(x), "name": short(x)} for x in ids.get(kind, [])]
        for a in meas.get("areas") or []:
            for L in a["listeners"]:
                for f in L["fields"]:
                    if f.get("array") and f.get("recorded"):
                        f["per"] = measurements_mod.describe_list(f["column"], lengths.get(f["column"]), sizes)
                        tab = {"each amino acid's page": "amino_acids", "each NTP's page": "nucleotides",
                               "each homeostatic metabolite's page": "homeostatic"}.get(f["per"].get("drawn"))
                        if tab:                     # their Metabolites tab lists them, each linking to its page
                            f["per"]["drawn_href"] = f"#browse=metabolites&sub={tab}"
                        elif pages.get(f["per"].get("drawn")):
                            f["per"]["drawn_pages"] = pages[f["per"]["drawn"]]
                        n = lengths.get(f["column"])
                        if nonzero is not None and n and n[1] > 0 and f["column"] not in nonzero:
                            f["per"]["all_zero"] = True       # values every tick, all of them 0

    def _tf_bound(self, qs):
        """Copies of each transcription factor bound to promoters after each tick, from the run's
        verified ledger (regulation.ExpressionSeries.bound_per_tick: what tf-unbinding releases the
        next tick; the "bound transcription factors" data check). Correct for any recording, also
        those made before #904, when the n_actual_bound listener was a running total."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        if not hasattr(run, "writer_delta") or not getattr(run, "writers", None) or self.regulation is None:
            return {"none": True, "note": "this run has no recorder ledger to count bound transcription factors from"}, 200
        reg = self.regulation()
        try:
            series = self._expr_cache.get(run.name)
            if series is None:
                series = self._expr_cache[run.name] = regulation_mod.ExpressionSeries(run, reg)
        except Exception as e:                   # noqa: BLE001 -- said, not a 500
            return {"none": True, "note": f"run output unreadable ({type(e).__name__})"}, 200
        t = [float(x) for x in run.times]
        step = 1                                 # every recorded tick (AGENTS.md: draw all of them)
        tfs = []
        for j, tf in enumerate(reg["tfs"]):
            if not tf.get("species"):
                continue
            v = series.bound_per_tick(j)
            if v is None or not len(v):
                continue
            full = (self.index.entries.get(str(tf.get("id")).split("[")[0]) or {}).get("name") or tf.get("id")
            gene = str(tf.get("gene") or "")
            tfs.append({"index": j, "id": tf.get("id"), "gene": gene, "full": full,
                        # named as biologists do, by its gene (Lrp, IhfA, Crp); its full name on hover
                        "name": (gene[:1].upper() + gene[1:]) if gene else full,
                        "mean": float(v.mean()), "max": int(v.max()),
                        "series": [int(x) for x in v[::step]]})
        tfs.sort(key=lambda x: -x["mean"])
        return {"run": run.name, "t": t[::step], "tfs": tfs}, 200

    # ---- a lineage's generations end to end (run=lineage:<dir>), for the panels drawn from one
    # generation's per-tick lists (forks, the RNAP map): only a lineage that kept them per tick
    # (full history) has them; each generation's time restarts at 0, so each is offset by the
    # generations before it
    LINEAGE_KEY = LINEAGE_KEY
    _lin_cache: dict = {}
    LIN_NB = 600                                  # time slices of a lineage's RNAP map
    LIN_POINTS = None                             # every recorded tick on every line (AGENTS.md)

    def _lineage_runs(self, key):
        """(info, [(generation, run)]) for run=lineage:<dir>, in generation order; None if unknown."""
        info = lineage_info(key[len(self.LINEAGE_KEY):], self.runs)
        if "error" in info or not info.get("gens"):
            return None
        out = []
        for g in sorted(x["gen"] for x in info["gens"]):
            r = self.runs.open_recorded(f"recorded:{info['run_name']}:{g}") if hasattr(self.runs, "open_recorded") else None
            if r is not None:
                out.append((g, r))
        return info, out

    def _lineage_forks(self, key):
        hit = self._lin_cache.get(("forks", key))
        if hit is not None:
            return hit, 200
        got = self._lineage_runs(key)
        if not got or not got[1]:
            return {"none": True, "note": "lineage generations unreadable"}, 200
        info, runs = got
        T, C, D, gens, off, rp = [], [], [], [], 0.0, None
        shown = recorded = 0                      # ticks drawn of those recorded: the panel says when fewer
        for g, r in runs:
            d, _ = self._forks_of(r)
            if d.get("none"):                     # one generation without them: none across the lineage
                return {"none": True, "note": f"replication fork positions not recorded in generation {g}"}, 200
            rp = rp or d["replichores"]
            ticks = sorted(set(d["t"]))
            step = 1 if not self.LIN_POINTS else max(1, -(-len(ticks) * len(runs) // self.LIN_POINTS))
            keep = set(ticks[::step])
            shown, recorded = shown + len(keep), recorded + len(ticks)
            for t, c, dm in zip(d["t"], d["c"], d["d"]):
                if t in keep:
                    T.append(off + t); C.append(c); D.append(dm)
            gens.append({"gen": g, "t0": off, "t1": off + d["tmax"]})
            off += d["tmax"]
        out = {"run": key, "lineage": info.get("label") or info["run_name"], "t": T, "c": C, "d": D, "replichores": rp,
               "tmax": off, "generations": gens, "divisions": [x["t1"] for x in gens[:-1]],
               "ticks": {"shown": shown, "recorded": recorded}}
        self._lin_cache[("forks", key)] = out
        return out, 200

    def _lineage_rnap(self, key):
        import numpy as np
        hit = self._lin_cache.get(("rnap", key))
        if hit is not None:
            return hit, 200
        got = self._lineage_runs(key)
        if not got or not got[1]:
            return {"none": True, "note": "lineage generations unreadable"}, 200
        info, runs = got
        parts = []
        for g, r in runs:
            h = self._rnap_cache.get(r.name)
            if h is None:
                h = self._rnap_cache[r.name] = self._rnap_build(r)
            if h.get("none"):
                return {"none": True, "note": f"generation {g}: {h.get('note', 'not recorded')}"}, 200
            parts.append((g, h))
        ny = parts[0][1]["ny"]
        total = sum(h["tmax"] for _, h in parts) or 1.0
        NB = self.LIN_NB
        acc, accs, wsum = np.zeros((NB, ny)), np.zeros((NB, ny)), np.zeros(NB)
        mask = np.zeros((NB, ny), np.int64)
        has_stable = all(h.get("stable") is not None for _, h in parts)
        has_rib = all(h.get("ribosomes") for _, h in parts)
        T, N, NS, rib, col, gens = [], [], [], {"total": [], "mean": [], "share": []}, {"headon": [], "codirectional": []}, []
        has_col = all(h.get("collisions") for _, h in parts)
        off, shown = 0.0, 0
        recorded = sum(len(h["t"]) for _, h in parts)
        # the means are over every recorded tick (the series below keep only some); null ticks left out
        mean_of = lambda key: (lambda v: sum(v) / len(v) if v else None)(
            [x for _, h in parts for x in (h.get(key) or []) if x is not None])
        for g, h in parts:
            nb, w = h["nb"], h["tmax"] / h["nb"]
            # each slice of the generation goes to the lineage slice its middle falls in, weighted by
            # its length: the lineage slice is then the mean RNAPs per tick over the time it covers
            j = np.minimum(NB - 1, ((off + (np.arange(nb) + 0.5) * w) / total * NB).astype(int))
            # a generation's slice with no recorded tick (null) adds no weight, so it is not read as 0
            grid = lambda v: np.array([np.nan if x is None else x for x in v], float).reshape(nb, ny)  # noqa: E731
            a = grid(h["all"])
            has = ~np.isnan(a[:, 0])
            wv = np.where(has, w, 0.0)
            np.add.at(acc, j, np.where(np.isnan(a), 0.0, a) * wv[:, None])
            if has_stable:
                s_ = grid(h["stable"])
                np.add.at(accs, j, np.where(np.isnan(s_), 0.0, s_) * wv[:, None])
            np.add.at(wsum, j, wv)
            np.bitwise_or.at(mask, j, np.asarray(h["domains"], np.int64).reshape(nb, ny))
            step = 1 if not self.LIN_POINTS else max(1, -(-len(h["t"]) * len(parts) // self.LIN_POINTS))
            T += [off + t for t in h["t"][::step]]
            shown += len(h["t"][::step])
            N += h["n"][::step]
            if has_stable:
                NS += h["n_stable"][::step]
            if has_rib:
                for k in rib:
                    rib[k] += h["ribosomes"][k][::step]
            if has_col:
                for k in col:
                    col[k] += [[off + t, c] for t, c in h["collisions"][k]]
            gens.append({"gen": g, "t0": off, "t1": off + h["tmax"]})
            off += h["tmax"]
        # a lineage slice no generation's slice fell in has no data: null, never 0 RNAPs
        empty = wsum <= 0
        ws = np.where(empty, 1.0, wsum)[:, None]
        allm = acc / ws
        cells = lambda m: [None if e else int(x) for x, e in zip(np.rint(m.ravel()), np.repeat(empty, ny))]
        out = {"run": key, "lineage": info.get("label") or info["run_name"], "tmax": total, "nb": NB, "ny": ny,
               "replichores": parts[0][1]["replichores"], "all": cells(allm),
               "stable": cells(accs / ws) if has_stable else None,
               "domains": [int(x) for x in mask.ravel()], "max_cell": round(float(allm.max(initial=0)) / 100, 3),
               "t": T, "n": N, "n_stable": NS if has_stable else None,
               "generations": gens, "divisions": [x["t1"] for x in gens[:-1]],
               "ticks": {"shown": shown, "recorded": recorded},
               "n_mean": mean_of("n"), "n_stable_mean": mean_of("n_stable") if has_stable else None}
        if has_col:
            out["collisions"] = col
        if has_rib:
            out["ribosomes"] = rib
            # over every recorded tick (the series above keep only some); null ticks are left out
            vals = {k: [x for _, h in parts for x in h["ribosomes"][k] if x is not None] for k in ("total", "share")}
            out["ribosomes_mean"] = {k: (sum(v) / len(v) if v else None) for k, v in vals.items()}
        self._lin_cache[("rnap", key)] = out
        return out, 200

    def _forks(self, qs):
        if qs.get("run", "").startswith(LINEAGE_KEY):
            return self._lineage_forks(qs["run"])
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        return Handler._forks_of(self, run)

    def _forks_of(self, run):
        """Every replication fork's position after each tick, from the run's own output
        (replication_data: fork_coordinates, bp from oriC, + clockwise; fork_domains)."""
        cols = ["global_time", "listeners__replication_data__fork_coordinates",
                "listeners__replication_data__fork_domains"]
        try:
            t = run_view.history_table(run, cols)
        except Exception as e:                   # noqa: BLE001 -- no output to read: said
            return {"none": True, "note": f"run output unreadable ({type(e).__name__})"}, 200
        if any(c not in t.column_names for c in cols):
            return {"none": True, "note": "replication fork positions not recorded in this run"}, 200
        last = float(run.times[-1]) if len(getattr(run, "times", [])) else None
        T, C, D = [], [], []
        for tt, cs, ds in zip(t["global_time"].to_pylist(), t[cols[1]].to_pylist(), t[cols[2]].to_pylist()):
            if last is not None and tt > last:   # after the last verified tick: not shown, as elsewhere
                continue
            for c, d in zip(cs or [], ds or []):
                T.append(float(tt))
                C.append(int(c))
                D.append(int(d))
        return {"run": run.name, "t": T, "c": C, "d": D, "replichores": self._replichores(run),
                "tmax": last if last is not None else (max(T) if T else 0.0)}, 200

    _tfpos_cache: dict = {}

    TFPOS_BINS = 300

    def _tf_positions(self, qs):
        """Where each transcription factor is bound on the chromosome over the run, from the
        listener's bound-TF lists (rna_synth_prob: bound_TF_indexes, bound_TF_coordinates,
        bound_TF_domains; bound_TF_TUs where recorded, to name the unit), written at the end of
        each tick. The run is cut into TFPOS_BINS time slices; for each TF and each promoter it was
        bound to (its coordinate, and unit where recorded), per slice: the mean number of its copies
        bound, and which chromosome domains they were on. Which copies are bound changes tick to
        tick (tf-unbinding releases every TF, tf-binding rebinds at random), so a slice's mean, not
        an interval per copy, is what is drawn. ?tf=<index> picks the TF; without it, the TFs that
        were bound."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        hit = self._tfpos_cache.get(run.name)
        if hit is None:
            P = "listeners__rna_synth_prob__"
            cols = ["global_time", P + "bound_TF_indexes", P + "bound_TF_coordinates", P + "bound_TF_domains"]
            try:
                t = run_view.history_table(run, cols + [P + "bound_TF_TUs"])
            except Exception:                    # noqa: BLE001 -- maybe only the TU column is missing
                try:
                    t = run_view.history_table(run, cols)
                except Exception as e:           # noqa: BLE001 -- no output to read: said
                    return {"none": True, "note": f"run output unreadable ({type(e).__name__})"}, 200
            if any(c not in t.column_names for c in cols):
                return {"none": True, "note": "transcription factor binding sites not recorded in this run"}, 200
            has_tu = P + "bound_TF_TUs" in t.column_names
            last = float(run.times[-1]) if len(getattr(run, "times", [])) else None
            T = [float(x) for x in t["global_time"].to_pylist()]
            keep = [k for k, tt in enumerate(T) if last is None or tt <= last]
            nb = self.TFPOS_BINS
            tmax = T[keep[-1]] if keep else 0.0
            slice_of = lambda tt: min(nb - 1, int(tt / tmax * nb)) if tmax else 0   # noqa: E731
            ticks_in = [0] * nb
            acc: dict = {}                       # (tf, coord, unit) -> {slice: [copies, domain mask]}
            I, C, D = (t[c].to_pylist() for c in cols[1:])
            U = t[P + "bound_TF_TUs"].to_pylist() if has_tu else None
            for k in keep:
                if not I[k]:                     # nothing listed (t=0, before the listener ran)
                    continue
                b = slice_of(T[k])
                ticks_in[b] += 1
                us = U[k] if U is not None and U[k] else [None] * len(I[k])
                for tf, co, dm, u in zip(I[k], C[k], D[k], us):
                    cell = acc.setdefault((tf, co, u), {}).setdefault(b, [0, 0])
                    cell[0] += 1
                    cell[1] |= 1 << min(int(dm), 30)
            rows: dict = {}
            for (tf, co, u), sl in acc.items():
                rows.setdefault(tf, []).append(
                    [co, u, [[b, round(v[0] / ticks_in[b], 3), v[1]] for b, v in sorted(sl.items()) if ticks_in[b]]])
            hit = self._tfpos_cache[run.name] = {"rows": rows, "has_tu": has_tu, "tmax": tmax, "nb": nb}
        reg = self.regulation() if self.regulation is not None else None
        tus = reg["tus"] if reg else []

        def name(j):
            tf = reg["tfs"][j] if reg else {}
            gene = str(tf.get("gene") or "")
            return (gene[:1].upper() + gene[1:]) if gene else str(tf.get("id", j))
        if "tf" not in qs:
            tfs = [{"index": j, "name": name(j), "promoters": len(r)} for j, r in hit["rows"].items()]
            tfs.sort(key=lambda x: -x["promoters"])
            return {"run": run.name, "tfs": tfs, "has_tu": hit["has_tu"]}, 200
        j = int(qs["tf"])
        unit = lambda u: None if u is None or not tus else tus[u]["id"]   # noqa: E731
        return {"run": run.name, "tf": j, "name": name(j), "has_tu": hit["has_tu"], "tmax": hit["tmax"],
                "nb": hit["nb"], "replichores": self._replichores(run),
                "rows": [[co, unit(u), sl] for co, u, sl in hit["rows"].get(j, [])]}, 200

    _rnap_cache: dict = {}

    RNAP_BINS = (300, 200)                       # time slices, chromosome slices

    def _rnap_positions(self, qs):
        """Where the active RNA polymerases are on the chromosome over the run, and how many
        ribosomes ride their unfinished transcripts, from rnap_data's per-RNAP lists (one entry per
        active RNAP, written at the end of each tick): active_rnap_coordinates, _domain_indexes,
        _unique_indexes, _n_bound_ribosomes, and _on_stable_RNA_indexes (the unique indexes of the
        RNAPs making rRNA or tRNA).

        The map: the run cut into RNAP_BINS time x chromosome slices; per cell, the mean number of
        active RNAPs in that stretch of chromosome per tick, x 100 (all, and those making stable
        RNA), and which domains they were on (a bitmask). The ribosome series, every tick: active RNAPs, the mean number
        of ribosomes on an RNAP's unfinished mRNA, the share with at least one, and their total.
        The collisions: where a replication fork knocked an RNAP off (head-on and co-directional
        collision coordinates, chromosome_structure), as [time, coordinate].
        run=lineage:<dir>: every generation of the lineage end to end (_lineage_rnap)."""
        if qs.get("run", "").startswith(LINEAGE_KEY):
            return self._lineage_rnap(qs["run"])
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        hit = self._rnap_cache.get(run.name)
        if hit is None:
            hit = self._rnap_cache[run.name] = self._rnap_build(run)
        return ({"run": run.name, **hit} if not hit.get("none") else hit), 200

    _growth_cache: dict = {}
    GROWTH_BINS = 300

    _ribo_cache: dict = {}
    RIBO_COLS = {"started": "listeners__ribosome_data__did_initialize",
                 "finished": "listeners__ribosome_data__did_terminate",
                 "removed": "listeners__rnap_data__n_removed_ribosomes",
                 "rate": "listeners__ribosome_data__effective_elongation_rate",
                 "rate_max": "listeners__ribosome_data__process_elongation_rate",
                 "elongations": "listeners__ribosome_data__actual_elongations",
                 "last_tick_aa": "listeners__ribosome_data__termination_loss",
                 "hist": "listeners__ribosome_data__actual_elongation_hist",
                 "hist_continuing": "listeners__ribosome_data__elongations_non_terminating_hist"}

    def _ribosomes(self, qs):
        """The active ribosomes' turnover and elongation over the run, from ribosome_data (and
        rnap_data's ribosomes removed with their mRNA): ribosomes started, finished and removed per
        tick, the elongation rate achieved and allowed (bin means, GROWTH_BINS bins), run totals; the
        run's mean count of ribosomes by amino acids added in a tick, all and those not finishing;
        and how many ribosomes each full-length mRNA carried (every unit's, added up)."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        hit = self._ribo_cache.get(run.name)
        if hit is None:
            hit = self._ribo_cache[run.name] = self._ribosomes_read(run)
        units = run_view.declared(run).get("column_units") or {}
        return ({"run": run.name, "units": {k: units.get(c, "") for k, c in self.RIBO_COLS.items()}, **hit}
                if not hit.get("none") else hit), 200

    def _baseline_run(self, qs):
        """The closest run of the baseline model to compare how the open run came out: recorded from
        the baseline model's cache, with no perturbations; the same seed first, then one that divided,
        then the longest. {"run": name or None, "same_seed": bool}."""
        run = self._run(qs)
        base = Path(self.models.default.cache).resolve()
        seed = run.meta.get("seed") if run is not None else None
        cands = []
        for r in list(self.runs.values()):
            c = r.meta.get("cache_dir")
            if (run is not None and r.name == run.name) or not c or Path(c).resolve() != base or self._perturbations(r):
                continue
            cands.append(r)
        cands.sort(key=lambda r: (r.meta.get("seed") != seed, not r.meta.get("divided"),
                                  -float(r.meta.get("simulated_s") or 0), r.name))
        best = cands[0] if cands else None
        return {"run": best.name if best else None,
                "same_seed": bool(best) and best.meta.get("seed") == seed}, 200

    def _behaviour_counts(self, qs):
        """How many molecules of each category came out differently from the compared run or variant
        (?cmp= or ?vsl=): the counts the front page's cards show. {"none": True} without a comparison."""
        got = self._behaviour(qs) if (qs.get("cmp") or qs.get("vsl")) else None
        if got is None:
            return {"none": True}, 200
        ents = [e for e, m in got[0].items() if m["differs"] and not str(e).startswith("gene:")]
        reg = self.regulation()
        tus = {differences_mod.entity_of(t["id"]) for t in reg.get("tus") or []}
        mons, tfs = set(reg.get("monomers") or {}), {str(t.get("id")) for t in reg.get("tfs") or []}
        kind_of = lambda e: (self.index.entries.get(e) or {}).get("kind")        # noqa: E731
        return {"ref": got[1], "methods": got[3]["methods"], "tested": got[3]["tested"], "proteins": sum(e in mons for e in ents), "tus": sum(e in tus for e in ents),
                "tfs": sum(e in tfs for e in ents),
                "complexes": sum("complex" in str(kind_of(e) or "") for e in ents),
                "metabolites": sum(kind_of(e) in catalog_mod.METABOLITE_KINDS for e in ents)}, 200

    _pools_cache: dict = {}

    def _unique_pools(self, qs):
        """How many of a unique molecule are in each pool at the first and last recorded tick, for
        a molecule the model sorts into pools (its model facts' ``unique_pools``: DnaA boxes by where
        they sit, in v2ecoli); {"none": True} when the model has no pools for it or the run did not
        record them."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        uid = str(qs.get("id") or "").split(":", 1)[-1]
        key = (run.name, uid)
        if key not in self._pools_cache:
            spec = (self._model_of(run).facts().get("unique_pools") or {}).get(uid)
            out = {"none": True}
            # a run that did not keep the pools' column (a distilled run keeps some) has no pools to show
            if spec and spec["column"] in (baseline_mod.run_columns(run) or ()):
                try:
                    from viva_wholecell_explorer.run_view import history_table
                    col = spec["column"]
                    t = history_table(run, ["global_time", col])
                    rows = [(tm, x) for tm, x in zip(np.asarray(t["global_time"], float), t[col].to_pylist()) if x]
                    if rows:
                        n = len(spec["pools"])
                        first, last = rows[0], rows[-1]
                        count = lambda x: np.bincount(np.asarray(x, int), minlength=n)[:n].tolist()  # noqa: E731
                        out = {"pools": spec["pools"], "t0": first[0], "t1": last[0],
                               "first": count(first[1]), "last": count(last[1]),
                               **{k: spec.get(k) for k in ("title", "source", "note_labelled", "note_unlabelled")}}
                        # a note true only of runs that recorded nothing in some columns (in v2ecoli: no
                        # DnaA binding): left out when this run recorded something there
                        unless = spec.get("note_labelled_unless")
                        if out.get("note_labelled") and unless and self._recorded_nonzero(run, unless):
                            out["note_labelled"] = None
                except Exception as e:            # noqa: BLE001 -- said, not hidden
                    out = {"none": True, "error": f"{type(e).__name__}: {e}"}
            self._pools_cache[key] = out
        hit = self._pools_cache[key]
        return ({"run": run.name, **hit} if not hit.get("none") else hit), 200

    def _recorded_nonzero(self, run, pattern: str) -> bool:
        """Whether the run recorded any non-zero value in a column matching ``pattern``."""
        import re
        cols = sorted(c for c in (baseline_mod.run_columns(run) or ()) if re.search(pattern, c))
        if not cols:
            return False
        from viva_wholecell_explorer.run_view import history_table
        t = history_table(run, cols)
        for c in cols:
            for x in t[c].to_pylist():
                vals = x if isinstance(x, (list, tuple)) else [x]
                if any(v not in (None, 0, 0.0, False) for v in vals):
                    return True
        return False

    _homeo_cache: dict = {}
    HOMEO_COLS = {"target": "listeners__fba_results__target_concentrations",
                  "objective": "listeners__fba_results__homeostatic_objective_values",
                  "shadow": "listeners__fba_results__shadow_prices",
                  "count": "listeners__enzyme_kinetics__metabolite_counts_final",
                  "c2m": "listeners__enzyme_kinetics__counts_to_molar"}

    def _homeostatic(self, qs):
        """One of the molecules metabolism holds at a target concentration: its target (mM), its
        concentration after metabolism (metabolite_counts_final × counts_to_molar, mM), its term in
        the FBA objective, and its shadow price, as run means; and on how many ticks the objective
        term was above zero (off target). {"none": True} for any other molecule."""
        import numpy as np
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        try:
            flags = (self._model_of(run).catalog() or {}).get("flags") or {}
        except Exception:                        # noqa: BLE001 -- no model: nothing to say
            flags = {}
        mols, homeo = flags.get("metabolism_molecules") or [], flags.get("homeostatic_molecules") or []
        sid = qs.get("id", "")
        sid = sid if "[" in sid else sid + "[c]"
        if sid not in homeo or sid not in mols:
            return {"none": True}, 200
        hit = self._homeo_cache.get(run.name)
        if hit is None:
            try:
                have = set(run_view.history_schema(run).names)
                cols = ["global_time"] + [c for c in self.HOMEO_COLS.values() if c in have]
                t = run_view.history_table(run, cols)
            except Exception:                    # noqa: BLE001 -- not recorded
                return {"none": True}, 200
            keep = {float(x) for x in run.times}
            rows = [k for k, x in enumerate(t["global_time"].to_pylist()) if float(x) in keep]
            hit = {}
            for name, c in self.HOMEO_COLS.items():
                if c not in t.column_names:
                    continue
                vals = t[c].to_pylist()
                if name == "c2m":
                    hit[name] = np.array([np.nan if vals[k] is None else float(vals[k]) for k in rows])
                    continue
                n = max((len(v) for v in vals if isinstance(v, list)), default=0)
                a = np.full((len(rows), n), np.nan)
                for r, k in enumerate(rows):
                    v = vals[k]
                    if isinstance(v, list) and len(v) == n:
                        a[r] = [np.nan if x is None else x for x in v]
                hit[name] = a
            self._homeo_cache[run.name] = hit
        i, j = homeo.index(sid), mols.index(sid)

        def col(name, k):
            a = hit.get(name)
            return a[:, k] if a is not None and a.ndim == 2 and k < a.shape[1] else None
        target, obj, shadow, count = col("target", i), col("objective", i), col("shadow", j), col("count", j)
        out = {"species": sid, "ticks": int(len(run.times))}
        mean = lambda v: float(np.nanmean(v)) if v is not None and np.isfinite(v).any() else None  # noqa: E731
        out["target_mean"], out["objective_mean"], out["shadow_mean"] = mean(target), mean(obj), mean(shadow)
        if count is not None and "c2m" in hit:
            out["conc_mean"] = mean(count * hit["c2m"])
        if obj is not None:
            ok = np.isfinite(obj)
            out["off_target_ticks"], out["of_ticks"] = int((obj[ok] > 0).sum()), int(ok.sum())
        # where the model's target comes from (provenance.metabolite_targets), for its source panel
        try:
            targets = ((self._model_of(run).regulation() or {}).get("sources") or {}).get("metabolite_targets") or []
            out["source"] = next((t for t in targets if t.get("species") == sid), None)
        except Exception:                        # noqa: BLE001 -- no record: the panel shows no source
            out["source"] = None
        return out, 200

    def _ribosomes_read(self, run) -> dict:
        import numpy as np
        try:
            have = set(run_view.history_schema(run).names)
            cols = ["global_time"] + [c for c in self.RIBO_COLS.values() if c in have]
            t = run_view.history_table(run, cols)
        except Exception as e:                   # noqa: BLE001 -- no output to read: said
            return {"none": True, "note": f"run output unreadable ({type(e).__name__})"}
        if self.RIBO_COLS["started"] not in cols:
            return {"none": True, "note": "listener ribosome_data not recorded in this run"}
        T = t["global_time"].to_numpy().astype(float)
        keep = {float(x) for x in run.times}
        # the verified ticks; the t=0 row holds the first tick's values (its totals then match the
        # ledger's: ribosomes created by initiation, removed by elongation and chromosome structure)
        rows = [k for k, x in enumerate(T) if float(x) in keep]
        T = T[rows]

        def mag(x):
            return x.get("magnitude") if isinstance(x, dict) else x
        F = {}
        for key, c in self.RIBO_COLS.items():
            if c not in t.column_names:
                continue
            vals = t[c].to_pylist()
            vals = [vals[k] for k in rows]
            if key.startswith("hist"):
                w = max((len(x) for x in vals if isinstance(x, list)), default=0)
                F[key] = np.array([x for x in vals if isinstance(x, list) and len(x) == w], float)
            else:
                F[key] = np.array([np.nan if mag(x) is None else float(mag(x)) for x in vals])
        nb = min(self.GROWTH_BINS, len(T))
        edges = np.linspace(0, len(T), nb + 1).astype(int)

        def binned(v):
            out = []
            for a, z in zip(edges[:-1], edges[1:]):
                w = v[a:z]
                w = w[np.isfinite(w)]
                out.append(float(w.mean()) if len(w) else None)
            return out
        out = {"time": [float(T[a]) for a in edges[:-1]], "t_end": float(T[-1]) if len(T) else 0.0,
               "ticks": len(T), "series": {}, "totals": {}, "means": {}}
        out["raw_time"] = [float(x) for x in T]       # every verified tick: the raw trace under the bins
        out["raw"] = {}
        for key in ("started", "finished", "removed", "rate", "rate_max", "elongations", "last_tick_aa"):
            if key in F and np.isfinite(F[key]).any():
                out["series"][key] = binned(F[key])
                out["raw"][key] = [None if not np.isfinite(x) else float(x) for x in F[key]]
                out["means"][key] = float(np.nanmean(F[key]))
                if key in ("started", "finished", "removed", "elongations"):
                    out["totals"][key] = int(np.nansum(F[key]))
        if "hist" in F and len(F["hist"]):
            out["hist"] = F["hist"].mean(0).tolist()
            if "hist_continuing" in F and F["hist_continuing"].shape == F["hist"].shape:
                out["hist_continuing"] = F["hist_continuing"].mean(0).tolist()
        series = self._series_of(run)
        d = run.dir / "expression" / "polysome_hist.npy"
        if series is not None and d.exists():
            h = np.load(d).sum(0)
            top = int(np.nonzero(h)[0].max()) if h.any() else 0
            out["polysomes"] = {"hist": h[:top + 1].tolist(), "capped": bool(top == series.POLYSOME_MAX)}
        return out

    def _growth(self, qs):
        """growth_limits for one amino acid, tRNA, NTP or ppGpp: its entries of the listener's
        per-amino-acid / per-tRNA / per-NTP lists, as bin means over the run (each bin a few
        ticks). Nothing is derived but the bin means, sums over the run, and supply's parts."""
        import numpy as np
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        eid = qs.get("id", "")
        facts = self._model_facts(run)
        ids = facts.get("ids") or {}
        base = lambda x: x.rsplit("[", 1)[0]                     # noqa: E731
        aa = [base(x) for x in ids.get("amino acid", [])]
        trna = [base(x) for x in ids.get("tRNA", [])]
        ntp = [base(x) for x in ids.get("NTP", [])]
        b = base(eid)
        if b.startswith("charged-") and b[len("charged-"):] in trna:
            b = b[len("charged-"):]
        if b in aa:
            kind, i = "amino acid", aa.index(b)
        elif b in trna:
            kind, i = "tRNA", trna.index(b)
        elif b in ntp:
            kind, i = "NTP", ntp.index(b)
        elif ids.get("ppGpp") and b == base(ids["ppGpp"]):
            kind, i = "ppGpp", None
        else:
            return {"none": True}, 200
        g = self._growth_cache.get(run.name)
        if g is None:
            g = self._growth_cache[run.name] = self._growth_read(run)
        if g.get("none"):
            return g, 200
        T, F = g["time"], g["fields"]
        nb = min(self.GROWTH_BINS, len(T))
        edges = np.linspace(0, len(T), nb + 1).astype(int)

        def binned(v):
            out = []
            for a, z in zip(edges[:-1], edges[1:]):
                w = v[a:z]
                w = w[np.isfinite(w)]
                out.append(float(w.mean()) if len(w) else None)
            return out

        def col(name, j=None):
            v = F.get(name)
            if v is None:
                return None
            return v if j is None else (v[:, j] if v.ndim == 2 and j < v.shape[1] else None)

        raw: dict = {}

        def series(name, j=None):
            v = col(name, j)
            if v is None or not np.isfinite(v).any():
                return None
            raw[name] = [None if not np.isfinite(x) else float(x) for x in v]     # every tick
            return binned(v)

        def stats(name, j=None):
            v = col(name, j)
            if v is None or not np.isfinite(v).any():
                return None
            w = v[np.isfinite(v)]
            return {"mean": float(w.mean()), "min": float(w.min()), "max": float(w.max()),
                    "total": float(w.sum())}
        named = lambda x: {"id": base(x), "name": self.index.entries.get(base(x), {}).get("short") or base(x)}  # noqa: E731
        tb = [float(T[a]) for a in edges[:-1]]
        out = {"run": run.name, "kind": kind, "time": tb, "t_end": float(T[-1]),
               "ticks_per_bin": round(len(T) / nb, 1)}
        if kind == "amino acid":
            out["series"] = {k: series(k, i) for k in (
                "aa_synthesis", "aa_import", "aa_export", "aa_supply", "trna_charged", "aas_used",
                "aa_conc", "charged_trna_conc", "uncharged_trna_conc", "fraction_trna_charged_aa")}
            out["stats"] = {k: stats(k, i) for k in (
                "aa_synthesis", "aa_import", "aa_export", "aa_supply", "trna_charged", "aas_used",
                "aa_count_diff", "aa_request_size", "aa_allocated", "aa_pool_size", "aa_conc",
                "charged_trna_conc", "uncharged_trna_conc", "fraction_trna_charged_aa", "synthetase_conc",
                "fraction_aa_to_elongate", "aa_supply_fraction_fwd", "aa_supply_fraction_rev",
                "aa_supply_enzymes_fwd", "aa_supply_enzymes_rev", "aa_in_media", "rela_syn", "spot_deg_inhibited",
                "aa_counts", "aa_count_in_sequence", "translation_supply", "target_aa_conc")}
            out["trnas"] = [named(ids["tRNA"][j]) for j, a in enumerate(facts.get("trna_aa") or []) if a == i]
        elif kind == "tRNA":
            out["aa"] = named(ids["amino acid"][facts["trna_aa"][i]]) if facts.get("trna_aa") else None
            out["series"] = {"fraction_trna_charged": series("fraction_trna_charged", i),
                             "net_charged": series("net_charged", i)}
            out["stats"] = {"fraction_trna_charged": stats("fraction_trna_charged", i),
                            "net_charged": stats("net_charged", i)}
        elif kind == "NTP":
            out["series"] = {k: series(k, i) for k in ("ntp_pool_size", "ntp_request_size", "ntp_used")}
            out["stats"] = {k: stats(k, i) for k in ("ntp_pool_size", "ntp_request_size", "ntp_used")}
        else:
            rs = col("rela_syn")
            out["series"] = {"spot_syn": series("spot_syn"), "spot_deg": series("spot_deg")}
            out["stats"] = {"spot_syn": stats("spot_syn"), "spot_deg": stats("spot_deg")}
            if rs is not None and rs.ndim == 2:
                tot = np.nansum(rs, axis=0)
                order = [int(j) for j in np.argsort(-tot) if tot[j] > 0]
                out["rela"] = [{"aa": named(ids["amino acid"][j]), "series": binned(rs[:, j]),
                                "share": float(tot[j] / tot.sum())} for j in order]
                out["series"]["rela_total"] = binned(np.nansum(rs, axis=1))
                raw["rela_total"] = [float(x) for x in np.nansum(rs, axis=1)]
        out["raw"], out["raw_time"] = raw, [float(x) for x in T]
        return out, 200

    def _growth_read(self, run) -> dict:
        import numpy as np
        P = "listeners__growth_limits__"
        names = ("aa_synthesis", "aa_import", "aa_export", "aa_supply", "trna_charged", "aas_used",
                 "aa_count_diff", "aa_request_size", "aa_allocated", "aa_pool_size", "aa_conc",
                 "charged_trna_conc", "uncharged_trna_conc", "fraction_trna_charged", "synthetase_conc",
                 "fraction_aa_to_elongate", "aa_supply_fraction_fwd", "aa_supply_fraction_rev",
                 "aa_supply_enzymes_fwd", "aa_supply_enzymes_rev", "aa_in_media", "rela_syn",
                 "spot_deg_inhibited", "net_charged", "ntp_pool_size", "ntp_request_size", "ntp_used",
                 "spot_syn", "spot_deg")
        # the amino acid lists other listeners write, in the same order (molecule_groups.amino_acids:
        # polypeptide elongation's amino_acids and metabolism's aa_names)
        other = {"listeners__ribosome_data__aa_count_in_sequence": "aa_count_in_sequence",
                 "listeners__ribosome_data__aa_counts": "aa_counts",
                 "listeners__ribosome_data__translation_supply": "translation_supply",
                 "listeners__enzyme_kinetics__target_aa_conc": "target_aa_conc"}
        try:
            have = set(run_view.history_schema(run).names)
            cols = ["global_time"] + [P + n for n in names if P + n in have]
            if len(cols) > 1:
                cols += [c for c in other if c in have]
            t = run_view.history_table(run, cols)
        except Exception as e:                   # noqa: BLE001 -- no output to read: said
            return {"none": True, "note": f"run output unreadable ({type(e).__name__})"}
        if len(cols) == 1:
            return {"none": True, "note": "listener growth_limits not recorded in this run"}
        T = t["global_time"].to_numpy().astype(float)
        last = float(run.times[-1]) if len(getattr(run, "times", [])) else None
        keep = np.flatnonzero(T <= last) if last is not None else np.arange(len(T))
        T = T[keep]
        F = {}
        for c in cols[1:]:
            allv = t[c].to_pylist()
            vals = [allv[int(k)] for k in keep]
            if any(isinstance(x, list) for x in vals):
                w = max((len(x) for x in vals if isinstance(x, list)), default=0)
                a = np.full((len(vals), w), np.nan)
                for r, x in enumerate(vals):
                    if isinstance(x, list) and len(x) == w:
                        a[r] = [np.nan if q is None else q for q in x]
            else:
                a = np.array([np.nan if x is None else float(x) for x in vals])
            F[other.get(c) or c[len(P):]] = a
        # the listener writes each amino acid's charged fraction once per tRNA that carries it
        # (fraction_charged @ aa_from_trna): read it back per amino acid from any of its tRNAs
        fr = F.get("fraction_trna_charged")
        trna_aa = self._model_facts(run).get("trna_aa")
        if fr is not None and fr.ndim == 2 and trna_aa and fr.shape[1] == len(trna_aa):
            n_aa = max(trna_aa) + 1
            per = np.full((fr.shape[0], n_aa), np.nan)
            for j, a in enumerate(trna_aa):
                if np.isnan(per[:, a]).all():
                    per[:, a] = fr[:, j]
            F["fraction_trna_charged_aa"] = per
        return {"time": T, "fields": F}

    def _rnap_build(self, run) -> dict:
        import numpy as np
        import pyarrow.compute as pc
        P = "listeners__rnap_data__active_rnap_"
        names = ("coordinates", "domain_indexes", "unique_indexes", "n_bound_ribosomes", "on_stable_RNA_indexes")
        cols = ["global_time"] + [P + n for n in names]
        try:
            t = run_view.history_table(run, cols)
        except Exception as e:                   # noqa: BLE001 -- no output to read: said
            return {"none": True, "note": f"run output unreadable ({type(e).__name__})"}
        if any(c not in t.column_names for c in cols[:4]):
            return {"none": True, "note": "active RNA polymerase positions not recorded in this run"}
        last = float(run.times[-1]) if len(getattr(run, "times", [])) else None
        T = t["global_time"].to_numpy().astype(float)
        keep = np.flatnonzero(T <= last) if last is not None else np.arange(len(T))
        t = t.take(keep)
        T = T[keep]
        n = pc.list_value_length(t[P + "coordinates"]).fill_null(0).to_numpy().astype(int)
        tick = np.repeat(np.arange(len(T)), n)
        flat = lambda c: pc.list_flatten(t[P + c]).to_numpy()          # noqa: E731
        co, dm, uq = flat("coordinates").astype(np.int64), flat("domain_indexes").astype(int), flat("unique_indexes")
        if not (len(co) == len(dm) == len(uq) == n.sum()):
            return {"none": True, "note": "RNA polymerase listener arrays have inconsistent lengths within a time step"}
        has_rib = P + "n_bound_ribosomes" in t.column_names
        rib = flat("n_bound_ribosomes").astype(int) if has_rib else None
        if rib is not None and len(rib) != len(co):
            rib = None
        stable = np.zeros(len(co), bool)
        has_stable = P + "on_stable_RNA_indexes" in t.column_names
        if has_stable:
            S = t[P + "on_stable_RNA_indexes"].to_pylist()
            start = np.concatenate([[0], np.cumsum(n)])
            for k in range(len(T)):
                if S[k]:
                    a, b = start[k], start[k + 1]
                    stable[a:b] = np.isin(uq[a:b], S[k])
        rp = self._replichores(run) or [float(max(co.max(initial=1), 1)), float(max(-co.min(initial=-1), 1))]
        nb, ny = self.RNAP_BINS
        listed = n > 0                            # t=0: nothing listed before the listener ran
        tmax = float(T[listed][-1]) if listed.any() else 0.0
        sb = np.minimum(nb - 1, (T / tmax * nb).astype(int)) if tmax else np.zeros(len(T), int)
        ticks_in = np.bincount(sb[listed], minlength=nb)
        yb = np.clip(((co + rp[1]) / (rp[0] + rp[1]) * ny).astype(int), 0, ny - 1)
        cell = sb[tick] * ny + yb
        per = np.maximum(ticks_in, 1).repeat(ny)
        allm = np.bincount(cell, minlength=nb * ny) / per
        stm = np.bincount(cell[stable], minlength=nb * ny) / per
        mask = np.zeros(nb * ny, np.int64)
        for d in np.unique(dm):
            mask[np.unique(cell[dm == d])] |= 1 << int(min(d, 30))
        # a slice with no listed tick has no data: null, never 0 RNAPs
        empty = np.repeat(ticks_in == 0, ny)
        cells = lambda m: [None if e else int(x) for x, e in zip(np.rint(m * 100), empty)]   # noqa: E731
        out = {"tmax": tmax, "nb": nb, "ny": ny, "replichores": [float(rp[0]), float(rp[1])],
               # per cell, mean active RNAPs per tick x 100, as whole numbers (keeps the reply small)
               "all": cells(allm),
               "stable": cells(stm) if has_stable else None,
               "domains": [int(x) for x in mask], "max_cell": round(float(allm.max(initial=0)), 3),
               "t": [float(x) for x in T[listed]], "n": [int(x) for x in n[listed]],
               "n_stable": [int(x) for x in np.bincount(tick[stable], minlength=len(T))[listed]] if has_stable else None}
        # where a replication fork knocked an RNAP off this tick (chromosome_structure): [t, coordinate]
        R = "listeners__rnap_data__"
        try:
            ct = run_view.history_table(run, ["global_time", R + "headon_collision_coordinates",
                                              R + "codirectional_collision_coordinates"])
        except Exception:                        # noqa: BLE001 -- not recorded: no marks
            ct = None
        if ct is not None and R + "headon_collision_coordinates" in ct.column_names:
            out["collisions"] = {}
            CT = ct["global_time"].to_pylist()
            for kind in ("headon", "codirectional"):
                L = ct[R + f"{kind}_collision_coordinates"].to_pylist()
                out["collisions"][kind] = [[float(tt), int(c)] for tt, cs in zip(CT, L)
                                           if (last is None or tt <= last) for c in (cs or [])]
        if rib is not None:
            tot = np.bincount(tick, weights=rib, minlength=len(T))
            one = np.bincount(tick, weights=(rib > 0), minlength=len(T))
            nn = np.maximum(n, 1)
            out["ribosomes"] = {"total": [int(x) for x in tot[listed]],
                                "mean": [round(float(x), 4) for x in (tot / nn)[listed]],
                                "share": [round(float(x), 4) for x in (one / nn)[listed]]}
        return out

    _checks_cache: dict = {}

    def _checks(self, qs):
        """Whether the open run's data still means what the pages assume (datachecks.py),
        computed once per run."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        hit = self._checks_cache.get(run.name)
        if hit is None:
            fluxes = None
            if MetabolismFluxes.available(run) and hasattr(run, "writer_delta"):
                fluxes = self._flux_cache.get(run.name)
                if fluxes is None:
                    try:
                        fluxes = self._flux_cache[run.name] = MetabolismFluxes(run)
                    except Exception:            # noqa: BLE001 -- the flux checks report "not testable"
                        fluxes = None
            reg = None
            if self.regulation is not None:
                try:
                    reg = self.regulation()
                except Exception:                # noqa: BLE001
                    reg = None
            hit = self._checks_cache[run.name] = datachecks_mod.run_checks(run, {"fluxes": fluxes, "regulation": reg})
        return {"run": run.name, "checks": hit}, 200

    def _same_layout(self, run) -> bool:
        """The run's records stored by position (per gene, per unit, per protein, per factor) can be read with
        this Explorer's model build: the run was recorded with this very build, or with one of the same layout
        (its meta keeps the layout: same ids in the same places). A rebuild writes a different file even from the
        same inputs, so the file alone cannot say; values the model gives beside them are the build's own, which
        the run bar's "model rebuilt since" says."""
        its = run.meta.get("sim_data_sha256")
        if its and its == self.index.meta.get("sim_data_sha256"):
            return True
        lay = run.meta.get("layout")
        return bool(lay) and lay == _model_layout(self)

    def _series_of(self, run):
        """The run's per-entity series (ExpressionSeries), when its records can be read with this
        Explorer's model build (_same_layout); None otherwise."""
        if self.regulation is None:
            return None
        if not (self._same_layout(run) and regulation_mod.ExpressionSeries.available(run)):
            return None
        series = self._expr_cache.get(run.name)
        if series is None:
            series = self._expr_cache[run.name] = regulation_mod.ExpressionSeries(run, self.regulation())
        return series

    def _tu_structure(self, qs):
        """A transcription unit as the model places it, for its schematic: where it starts, how
        long, which way; its genes (place, length, kind, what each makes: a protein, or a mature
        RNA, which has the gene's id); the other units over any of the same genes; the TFs with a
        fitted effect on its promoter (no binding sites: the model has none); its ppGpp response."""
        reg = self.regulation() if self.regulation else None
        if reg is None:
            return {"none": True}, 200
        b = qs.get("id", "").rsplit("[", 1)[0]
        u = reg["tu_index"].get(b)
        if u is None:
            return {"none": True}, 200
        roles = self._rna_roles()
        geo = roles.get("cistrons") or {}
        genes_ = self._genes()
        name = lambda x: self.index.entries.get(x, {}).get("short") or self.index.entries.get(x, {}).get("name") or x  # noqa: E731
        made_by = {}
        for mid, m in reg["monomers"].items():
            made_by.setdefault(m["cistron"], []).append(mid)
        span = lambda start, length, fwd: (start, start + length) if fwd else (start - length, start)   # noqa: E731
        t = reg["tus"][u]
        lo, hi = span(t["coordinate"], t["length"], t["forward"])
        genes, mine = [], set(t["cistrons"])
        for ci in t["cistrons"]:
            cc = reg["cistrons"][ci]
            g = geo.get(cc["id"]) or cc.get("geometry")
            if g is None:
                continue
            a, z = span(g["start"], g["length"], g["forward"])
            gi = genes_.get(cc["gene_id"]) or {}
            if g["kind"] == "mRNA":
                makes = [{"id": m, "name": name(m)} for m in made_by.get(ci, [])]
            elif cc["id"] in roles.get("mature", ()) or b == cc["id"]:
                makes = [{"id": cc["id"], "name": name(cc["id"])}]
            else:
                makes = []
            genes.append({"id": cc["id"], "gene_id": cc["gene_id"], "symbol": gi.get("symbol") or cc["gene_id"],
                          "from": a, "to": z, "length": g["length"], "kind": g["kind"],
                          "ribosomal_protein": g["ribosomal_protein"], "makes": makes})
        others = []
        for v in sorted({v for ci in mine for v in reg["cistrons"][ci]["tus"]} - {u}):
            o = reg["tus"][v]
            oa, oz = span(o["coordinate"], o["length"], o["forward"])
            oid = o["id"].rsplit("[", 1)[0]
            others.append({"id": oid, "name": name(oid), "from": oa, "to": oz, "forward": o["forward"],
                           "shared": [geo_sym for geo_sym in (next((x["symbol"] for x in genes if x["id"] == reg["cistrons"][ci]["id"]), None)
                                                              for ci in o["cistrons"] if ci in mine) if geo_sym]})
        tfs = [{"id": reg["tfs"][x["tf"]]["id"], "name": name(reg["tfs"][x["tf"]]["id"]), "gene": reg["tfs"][x["tf"]]["gene"],
                "fold": x["fold_bound"]} for x in t["tfs"]]
        role = roles["tu"].get(b) or self._tu_from_flags(b) or {}
        return {"id": b, "name": name(b), "from": lo, "to": hi, "start": t["coordinate"], "forward": t["forward"],
                "length": t["length"], "type": role.get("type"), "unprocessed": role.get("unprocessed"),
                "replichores": reg.get("replichores") or self.model.facts().get("replichores")
                               or (self._model_facts_default().get("replichores") if self.model is self.models.default else None),
                "genes": genes, "others": others, "tfs": tfs, "ppgpp_fold": t.get("ppgpp_fold")}, 200

    def _model_facts_default(self) -> dict:
        try:
            run = next(iter(self.runs.values())) if hasattr(self.runs, "values") else None
            return self._model_facts(run) if run is not None else {}
        except Exception:                        # noqa: BLE001 -- the replichore lengths are context only
            return {}

    def _made_so_far(self, qs):
        """A transcription unit's running total of finished transcripts, every tick."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        series = self._series_of(run)
        reg = self.regulation() if self.regulation else None
        u = (reg or {}).get("tu_index", {}).get(qs.get("id", "").rsplit("[", 1)[0])
        if u is None:
            u = (reg or {}).get("tu_index", {}).get(qs.get("id", "").rsplit("[", 1)[0] + "[c]")
        got = series.made_so_far(u) if series is not None and u is not None else None
        return (got if got else {"none": True}), 200

    def _tu_ticks(self, qs):
        """A transcription unit's starts, finishes and fork cut-offs, every tick (the raw trace
        under the per-minute bins)."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        series = self._series_of(run)
        reg = self.regulation() if self.regulation else None
        idx = (reg or {}).get("tu_index", {})
        base = qs.get("id", "").rsplit("[", 1)[0]
        u = idx.get(base, idx.get(base + "[c]"))
        got = series.tu_ticks(u) if series is not None and u is not None else None
        return (got if got else {"none": True}), 200

    def _tu_rrna(self, run, sp) -> "dict | None":
        """An rRNA unit's transcripts still being made over the run (rna_counts'
        partial_rRNA_counts). A finished rRNA leaves the unique RNAs at once and becomes the unit's
        bulk count, which RNA maturation then processes, so the bulk count stays at a few; this
        is what is being made. None for any other molecule, or when the run did not record it."""
        if self.regulation is None or not str(sp).startswith("TU"):
            return None
        reg = self.regulation()
        u = next((t for t in reg["tus"] if t["id"] == sp), None)
        if u is None or u.get("rrna_pos", -1) < 0:
            return None
        try:
            series = self._series_of(run)
            return series.rrna("rrna_tu", u["rrna_pos"]) if series is not None else None
        except Exception:                      # noqa: BLE001 -- the page shows the bulk count only
            return None

    def _tu_mrna(self, run, sp) -> "dict | None":
        """An mRNA transcription unit's transcripts over the run, from the RNA-counts listener.
        A finished mRNA stays an individual (unique) RNA molecule -- only rRNA and tRNA become
        bulk counts -- so the unit's bulk id is zero throughout; this is the count that changes.
        None for any other molecule, or when the run did not record it."""
        if self.regulation is None or not str(sp).startswith("TU"):
            return None
        reg = self.regulation()
        u = next((t for t in reg["tus"] if t["id"] == sp), None)
        if u is None or not u["is_mRNA"] or u["mrna_pos"] < 0:
            return None
        if not (self._same_layout(run) and regulation_mod.ExpressionSeries.available(run)):
            return None
        try:
            series = self._expr_cache.get(run.name)
            if series is None:
                series = self._expr_cache[run.name] = regulation_mod.ExpressionSeries(run, reg)
            m = series.tu_mrna(u["mrna_pos"])
        except Exception:                      # noqa: BLE001 -- fall back to the bulk count
            return None
        if not m or not m["count"]:
            return None
        c = m["count"]
        return {"species": sp, "tu_mrna": True, "time": m["time"], "count": c, "full": m["full"],
                "partial": m.get("partial"),
                "initial": c[0], "final": c[-1], "net": c[-1] - c[0], "writers": [], "bins": None,
                "mean": sum(c) / len(c), "present_frac": sum(1 for x in c if x) / len(c),
                "partition": [], "metabolism": None}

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
        repo = self.model.code()["checkout"]
        out.update(process_face.type_of(p, repo))
        out["ports"] = face = process_face.ports(p)
        stores = {x["store"] for x in [*face["inputs"], *face["outputs"]] if x["store"] and not x["store"].startswith("{")}
        out["users"] = {s: process_face.users(cat["processes"], path, s) for s in sorted(stores)}
        out["config"] = process_face.config(p.get("settings") or {}, self._feeds(path))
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
            out["reports"] = self._reports_of(run, p)
        return out, 200

    _reports_cache: dict = {}

    def _reports_of(self, run, p: dict) -> list:
        """What process ``p`` reports about itself in ``run``: the listener fields it declares it
        writes (its catalog entry), summed and averaged over the run's verified ticks."""
        names = p.get("writes_listeners") or []
        if run is None or not names:
            return []
        key = (run.name, p["path"])
        if key not in self._reports_cache:
            from viva_wholecell_explorer.run_view import process_reports
            fields = p.get("writes_fields") or {}
            try:
                self._reports_cache[key] = process_reports(run, {n: fields.get(n) for n in names})
            except Exception:                              # noqa: BLE001 -- an unreadable history: say nothing
                return []
        return self._reports_cache[key]

    def _process_reports(self, qs):
        """/api/process-reports?run=..&paths=a,b: what each of these processes reports about itself
        in the run (the molecule page's line under each process that changed it)."""
        run = self._run(qs)
        if run is None:
            return self._no_run(qs)
        if self.catalog is None:
            return {"reports": {}}, 200
        cat = self.catalog()
        if cat.get("unavailable"):
            return {"reports": {}}, 200
        out = {}
        for path in [x for x in (qs.get("paths") or "").split(",") if x]:
            p = cat["processes"].get(path)
            r = self._reports_of(run, p) if p else []
            if r:
                out[path] = r
        return {"reports": out}, 200

    _flux_cache: dict = {}
    _rate_cache: dict = {}
    _cx_cache: dict = {}

    def _complexation_events(self, run) -> "dict | None":
        """Each complexation reaction's events over the run's verified ticks
        (complexation_listener.complexation_events, in the model's reaction order):
        {"by_id": {reaction: total}, "minutes"}; None when the run did not record them."""
        if run is None:
            return None
        if run.name not in self._cx_cache:
            out = None
            try:
                import numpy as np
                from viva_wholecell_explorer.run_view import history_table
                ids = (self._model_facts(run).get("ids") or {}).get("complexation reaction") or []
                col = "listeners__complexation_listener__complexation_events"
                t = history_table(run, ["global_time", col])
                keep = np.isin(np.asarray(t["global_time"]), run.times)
                rows = [x for x, k in zip(t[col].to_pylist(), keep) if k and x]
                if rows and ids and len(rows[0]) == len(ids):
                    tot = np.asarray(rows, dtype=np.int64).sum(axis=0)
                    out = {"by_id": {r: int(v) for r, v in zip(ids, tot)}, "minutes": len(rows) / 60.0}
            except Exception:
                out = None
            self._cx_cache[run.name] = out
        return self._cx_cache[run.name]

    _own_cache: dict = {}

    def _own_rates(self, run, out) -> "RecordedRates | None":
        """The run's reaction fluxes in its recorder's own unit, when that is how it kept them (and not as an FBA
        listener's, which ``_rates_for`` reads)."""
        if run is None or run.meta.get("sim_data_sha256") != self.index.meta.get("sim_data_sha256"):
            return None
        if MetabolismFluxes.available(run) or not ReactionFluxes.available(run):
            return None
        got = self._own_cache.get(run.name)
        if got is None:
            try:
                got = self._own_cache[run.name] = RecordedRates(run)
            except Exception as exc:                       # noqa: BLE001 -- there, but unreadable: said
                out.update(run=run.name, rate_error=run_view.said(exc), rate_not_recorded=run_view.is_missing(exc))
        return got

    def _rates_for(self, qs, out):
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        run = self._run(qs)
        if run is None or run.meta.get("sim_data_sha256") != self.index.meta.get("sim_data_sha256"):
            return None, run
        if not MetabolismFluxes.available(run):
            if ReactionFluxes.available(run):             # kept in the run's own unit, not as reactions per second
                out["run"] = run.name
                return None, run
            out.update(run=run.name, rate_error="reaction fluxes not recorded in this run", rate_not_recorded=True)
            return None, run
        rates = self._rate_cache.get(run.name)
        if rates is None:
            try:
                rates = self._rate_cache[run.name] = ReactionRates(run, flags.get("kinetic_reactions"))
            except Exception as exc:
                out.update(run=run.name, rate_error=run_view.said(exc), rate_not_recorded=run_view.is_missing(exc))
                return None, run
        out["run"] = run.name
        return rates, run

    _eq_cache: dict = {}

    def _equilibrium_rates(self, run) -> "dict | None":
        """Each equilibrium reaction's net change over the run's verified ticks, from
        equilibrium_listener.reaction_rates. That list has one value per product molecule (the
        molecule's change by equilibrium per second), so it is a reaction's own rate only when no
        other reaction makes or uses that product: {reaction: {"net", "product", "minutes"} or
        {"product", "shared_with"}}; None when the run did not record it."""
        if run is None:
            return None
        if run.name not in self._eq_cache:
            out = None
            try:
                import numpy as np
                from viva_wholecell_explorer.run_view import history_table
                eq = self._model_of(run).facts().get("equilibrium") or {}
                col = "listeners__equilibrium_listener__reaction_rates"
                t = history_table(run, ["global_time", col])
                tt = np.asarray(t["global_time"], float)
                keep = np.isin(tt, run.times)
                R = np.asarray([x for x, k in zip(t[col].to_pylist(), keep) if k], dtype=float)
                if eq and R.ndim == 2 and R.shape[1] == eq["n_listener"]:
                    dt = np.diff(np.append(tt[keep], tt[keep][-1] + 1.0))   # rate x tick length = change
                    net = (R * dt[:, None]).sum(axis=0)
                    out = {}
                    for rid, e in eq["reactions"].items():
                        out[rid] = ({"product": e["product"], "shared_with": e["shared_with"]} if e["shared_with"] else
                                    {"product": e["product"], "net": int(round(net[e["listener_index"]])),
                                     "minutes": len(R) / 60.0})
            except Exception:
                out = None
            self._eq_cache[run.name] = out
        return self._eq_cache[run.name]

    def _enrich(self, r, rates, run=None):
        """Sources, rate constants, kinetics and run rate for one reaction."""
        from viva_wholecell_explorer.provenance import definition_of
        srcs = (self.regulation() if self.regulation else {}).get("sources") or {}
        rsrc = srcs.get("reactions") or {}
        kind = {"complexation": "complexation", "equilibrium": "equilibrium",
                "metabolic": "metabolic"}.get(r.get("type"))
        if kind:
            d = definition_of(rsrc, kind, r["id"], r.get("base"))
            if d:
                r["definition"] = d
        if r.get("type") == "complexation" and (srcs.get("stoichiometry") or {}).get(r["id"]):
            r["stoichiometry_source"] = srcs["stoichiometry"][r["id"]]
        if r.get("type") == "complexation" and rsrc.get("complexation"):
            r["complexation"] = dict(rsrc["complexation"])
            ev = self._complexation_events(run)
            if ev is not None and r["id"] in ev["by_id"]:
                r["complexation"]["events"] = ev["by_id"][r["id"]]
                r["complexation"]["minutes"] = ev["minutes"]
        if r.get("type") == "equilibrium":
            e = (self._equilibrium_rates(run) or {}).get(r["id"])
            if e:
                base = e["product"].rsplit("[", 1)[0]
                r["equilibrium_run"] = {**e, "name": self.index.entries.get(base, {}).get("short") or base}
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
            hit = self._catalog_cache[key] = self._with_lacking(kind, catalog_mod.overlay_recorded(base, rec, kind))
        return hit

    def _with_lacking(self, kind, built, rate_error=None):
        """The list, saying which of its run columns this run did not record (summary ``lacks``), or that its reaction
        fluxes are there but could not be read (``rate_error``)."""
        cols, rows, filters, summary = built
        fluxes = not rate_error and any(r.get("type") == "metabolic" for r in self.index.reactions.values())
        summary = dict(summary, lacks=[] if summary.get("no_binding") else catalog_mod.lacking(kind, rows, fluxes))
        summary["lacks_changes"] = bool(summary["lacks"]) and kind in catalog_mod.FROM_CHANGES
        if rate_error and kind in ("metabolites", "reactions"):
            summary["rate_error"] = rate_error
        return cols, rows, filters, summary

    def _catalog_rows(self, kind, qs, model_only=False):
        """(columns, rows, filters, summary) for one category, model and run."""
        out: dict = {}
        rates, run = (None, None) if model_only else self._rates_for(qs, out)
        run_ok = run is not None and run.meta.get("sim_data_sha256") == self.index.meta.get("sim_data_sha256")
        if model_only:
            run_ok = False
        own = self._own_rates(run, out) if run_ok and rates is None and kind in ("metabolites", "reactions") else None
        key = (id(self.index), run.name if run_ok else None, kind)
        hit = self._catalog_cache.get(key)
        if hit is not None:
            return hit, (run.name if run_ok else None)
        if kind == "metabolites":
            mf = None
            if rates is not None:
                mf = self._flux_cache.get(run.name) or MetabolismFluxes(run)
                self._flux_cache[run.name] = mf
            built = catalog_mod.metabolites(self.index, run if run_ok else None, mf, rates, own,
                                            lambda: (run_view.model_facts(run).get("metabolism") or {}).get("reaction_stoich") or {})
        elif kind == "proteins":
            series = None
            reg = self.regulation()
            if run_ok and regulation_mod.ExpressionSeries.available(run):
                series = self._expr_cache.get(run.name) or regulation_mod.ExpressionSeries(run, reg)
                self._expr_cache[run.name] = series
            built = catalog_mod.proteins(self.index, reg, run if run_ok else None, series)
        elif kind == "reactions":
            built = catalog_mod.reactions(self.index, self.regulation(), rates, own)
        elif kind == "complexes":
            built = catalog_mod.complexes(self.index, self.regulation(), run if run_ok else None,
                                          free_subunits=self._supports()["parca"])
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
            built = catalog_mod.tfs(self.index, reg, series, not run_ok or regulation_mod.binds_promoters(run))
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
            if sub in ("scalars", "growth_rate"):         # the model's own numbers: where each goes, and a page of its own
                cols, rows, filters, summary = built
                graph, goes = self._param_graph(), {}
                for r in rows:
                    r["href_hash"] = f"#param={sub}:{r['id']}"
                    if graph is not None:
                        f = goes.get(r["name"]) or goes.setdefault(r["name"], self._param_goes(sub, r))   # once a quantity
                        r["used"] = [{"label": p["label"], "path": p["path"], "setting": (p["settings"] or [None])[0],
                                      "via": bool(p["via"]), "when": p["when"] or (
                            list(p["setting_when"].values()) if len(p["setting_when"]) == len(p["settings"]) else [])} for p in f["processes"]]
                        r["used_text"] = ", ".join(p["label"] for p in f["processes"]) or f["says"]
                        r["unused"] = f["unused"]
                if graph is not None:
                    cols = [*cols[:-1], catalog_mod.col("used_text", "Used by", "used", help="processes that read this "
                            "parameter, directly or via a ParCa-derived value (static analysis of the model's code)"), cols[-1]]
                    filters = [*filters, {"key": "unused", "label": "unused (no read found in the model's code)"}]
                built = cols, rows, filters, summary
            elif sub == "settings":                       # each setting, from the parameters traced to it (its Config row)
                cols, rows, filters, summary = built
                if self._param_graph() is not None:
                    by_path: dict = {}
                    for r in rows:
                        path = (r.get("href_id") or "").removeprefix("process:")
                        if path not in by_path:
                            by_path[path] = {c["setting"]: c["from"] for c in process_face.config({}, self._feeds(path))}
                        r["from"] = by_path[path].get(r["name"]) or []
                        r["from_text"] = ", ".join(x["name"] for x in r["from"])
                    cols = [*cols, catalog_mod.col("from_text", "Source parameters", "from", help="parameters traced to this "
                            "setting, directly or via ParCa-derived values (static analysis of the model's code)")]
                    filters = [*filters, {"key": "traced", "label": "derived from a parameter"}]
                built = cols, rows, filters, summary
            elif sub == "mass_fractions":                 # each fraction, from the column of the file its builder names
                cols, rows, filters, summary = built
                graph = self._param_graph()
                if graph is not None and any((r.get("src_rec") or {}).get("starts") for r in rows):
                    procs = (self.catalog() or {}).get("processes") or {}
                    for r in rows:
                        starts = (r.get("src_rec") or {}).get("starts") or []
                        got = param_flow.in_cell(graph, param_flow.flow(graph, starts), procs)["processes"] if starts else []
                        r["used"] = [{"label": p["label"], "path": p["path"], "setting": (p["settings"] or [None])[0],
                                      "via": bool(p["via"]), "when": p["when"]} for p in got]
                        r["used_text"] = ", ".join(p["label"] for p in got) or ("" if starts else "column not read by the model (see its source)")
                    cols = [*cols[:-1], catalog_mod.col("used_text", "Used by", "used", help="processes that read a "
                            "ParCa value derived from it (static analysis of the model's code)"), cols[-1]]
                built = cols, rows, filters, summary
            self._catalog_cache[key] = built
            return built, None
        else:
            return None, None
        if run_ok:
            built = self._with_lacking(kind, built, None if out.get("rate_not_recorded") else out.get("rate_error"))
        self._catalog_cache[key] = built
        return built, (run.name if run_ok else None)

    _param_graphs: dict = {}

    def _param_graph(self) -> "dict | None":
        """Every read of the model's parameters in its checkout's code (param_flow), read once; None for a model whose
        code it cannot read that way (another family's)."""
        if not self._supports()["parca"]:
            return None
        key = str(checkout_mod.default())
        if key not in self._param_graphs:
            try:
                self._param_graphs[key] = param_flow.code_graph()
            except Exception:                 # noqa: BLE001 -- code laid out otherwise: the lists say nothing of it
                traceback.print_exc()
                self._param_graphs[key] = None
        return self._param_graphs[key]

    def _param_goes(self, sub: str, r: dict) -> dict:
        """Where one of the model's own numbers goes (``param_flow.flow``, in this cell), with ``says``: in a few
        words, when no process of the cell was found, what was."""
        graph = self._param_graph()
        name = r["name"]
        starts = param_flow.starts_of(graph, r.get("table") or "", name)
        got = param_flow.in_cell(graph, param_flow.flow(graph, starts), (self.catalog() or {}).get("processes") or {})
        named = [] if got["processes"] or got["read_by"] or got["elsewhere"] else \
            param_flow.named_in(name.lstrip("_"), checkout_mod.default() / checkout_mod.package_of(checkout_mod.default()))
        read = got["read_by"] or got["makes"]
        from viva_wholecell_explorer.provenance import V2ECOLI_BLOB
        for w in [*got["read_by"], *(h for x in got["processes"] for h in x.get("hops") or [])]:
            path, _, line = (w.get("code") or "").partition(":")
            w["url"] = V2ECOLI_BLOB.format(path=path, line=line) if path else None
        return dict(got, named_in=named, unused=not (got["processes"] or read or got["elsewhere"] or named),
                    says="ParCa only" if read else "a process this cell does not run" if got["elsewhere"]
                    else "not traced" if named else "nothing")

    _feeds_cache: dict = {}

    def _feeds(self, path: str) -> list:
        """The parameters that reach process ``path``'s config (param_flow, the other way round): the model's own numbers,
        one entry a quantity, and the lists of parameters whose values it is handed as a whole."""
        graph = self._param_graph()
        if graph is None:
            return []
        key = (id(self.index), id(graph))
        if key not in self._feeds_cache:
            procs, every = (self.catalog() or {}).get("processes") or {}, []
            for sub in ("scalars", "growth_rate"):
                seen = set()
                for r in self._catalog_rows("parameters", {"sub": sub})[0][1]:
                    if r["name"] not in seen:
                        seen.add(r["name"])
                        every += [{"name": r["name"], "hash": f"#param={sub}:{r['id']}", **x} for x in self._param_goes(sub, r)["processes"]]
            labels = {k: lab for k, lab, _ in catalog_mod.PARAM_SUBS}
            for sub, values in param_flow.list_values(checkout_mod.family_of(checkout_mod.default())).items():
                got = param_flow.in_cell(graph, param_flow.flow(graph, values), procs)["processes"]
                every += [{"name": labels[sub], "hash": f"#browse=parameters&sub={sub}", "list": True, **x} for x in got if not x["via"]]
            self._feeds_cache[key] = every
        return [x for x in self._feeds_cache[key] if process_face.same_process(x["path"], path)]

    def _parameter(self, qs):
        """/api/parameter?id=<list>:<row id>: one of the model's own numbers, and where it goes."""
        sub, _, rid = qs.get("id", "").partition(":")
        rows = self._catalog_rows("parameters", {"sub": sub})[0][1] if sub in ("scalars", "growth_rate") else []
        r = next((x for x in rows if x["id"] == rid), None)
        if r is None:
            return {"error": "unknown parameter"}, 404
        out = {k: v for k, v in r.items() if k not in ("used", "used_text")}
        if sub == "growth_rate":                  # the same quantity at the table's other doubling times
            out["course"] = [{"id": x["id"], "doubling": x["doubling"], "value": x["value"]} for x in rows if x["name"] == r["name"]]
        if self._param_graph() is not None:
            out["flow"] = self._param_goes(sub, r)
        return dict(out, sub=sub, list=dict((k, lab) for k, lab, _ in catalog_mod.PARAM_SUBS)[sub]), 200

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
            rec = self._rec_cache[run.name] = run_view.recorded_entities(run, self.models.for_run(run).index)
        return run, rec

    def _param_pairs(self, key, matched, qs) -> "dict | None":
        """One parameter list (``?sub=``) of this model paired with the same list of the compared model ``key``.
        A parameter's id names what it is of, in parts (a protein; a unit and a TF; a process and a setting):
        each part that is a matched molecule, reaction or process becomes its counterpart, and the parameter
        pairs with the other model's parameter of that id. None when the other model has no such list."""
        mine = self.model
        try:
            self._use(self.models.compared[key])
            theirs, _ = self._catalog_rows("parameters", {"sub": qs.get("sub", "")})
        except Exception:                     # noqa: BLE001 -- a list the other model cannot build: not compared
            traceback.print_exc()
            return None
        finally:
            self._use(mine)
        if theirs is None or not theirs[1]:
            return None
        other = {r["id"]: r for r in theirs[1]}
        to = {}
        for kind, v in matched.items():
            for a, pr in v["pairs"].items():
                to[a] = (pr["id"], kind)
        rows, _ = self._catalog_rows("parameters", qs)
        pairs, hit = {}, set()
        for r in (rows[1] if rows else []):
            parts, kinds, page = [], [], None
            for x in str(r.get("id", "")).split("::"):
                y, k = to.get(x) or to.get(f"process:{x}") or (None, None)
                if y is None:
                    parts.append(x)
                    continue
                kinds.append(k)
                parts.append(y[len("process:"):] if y.startswith("process:") and not x.startswith("process:") else y)
                page = page or y
            oid = "::".join(parts)
            if oid in other:
                o = other[oid]
                what = " and ".join(dict.fromkeys(_ONE_OF.get(k, k) for k in kinds))
                pairs[r["id"]] = {"id": oid, "name": str(o.get("name") or oid), "value": o.get("value"),
                                  "basis": f"the same parameter of the matched {what}" if kinds else "the same parameter",
                                  "peers": [page] if page else []}
                hit.add(oid)
        only_b = [{"id": i, "name": str(o.get("name") or i)} for i, o in other.items() if i not in hit]
        return {"pairs": pairs, "ambiguous_a": [], "only_b": only_b}

    def _other_rows(self, kind, qs):
        """(built, run name) of the compared model's own list (``kind``), from its run (``?vsrun=``) when one is
        picked: the same columns and rows its own Explorer shows. (None, None) when it cannot be built."""
        mine = self.model
        try:
            self._use(self.models.compared[qs["vsmodel"]])
            oq = {k: v for k, v in qs.items() if k not in ("run", "cmp", "vsl", "ref", "vsmodel", "vsrun")}
            if qs.get("vsrun"):
                oq["run"] = qs["vsrun"]
            return self._catalog_rows(kind, oq)
        except Exception:                     # noqa: BLE001 -- not built: nothing of it is shown
            traceback.print_exc()
            return None, None
        finally:
            self._use(mine)

    def _vs_run_columns(self, kind, qs, built, run_name):
        """This list's run columns with the compared model's run's beside them (``catalog.overlay_model_run``),
        after ``overlay_model``. When none pair, ``vs_run_wanted`` in the summary says why, for the page to tell:
        ``other`` (no run of the other model picked), ``this`` (no run of this one open), ``this_none`` or
        ``other_none`` (that model's run records none of this list's figures), or ``other_unit`` (in another unit).
        ``vs_units`` names the other run's columns left out for their unit, also when others pair."""
        if kind not in matching_mod.KINDS:
            return built
        mine = any(c.get("run") and c.get("kind") in catalog_mod.PAIRED_KINDS for c in built[0])
        say = lambda why, **k: built[:3] + (dict(built[3], vs_run_wanted=why, **k),)  # noqa: E731
        if not qs.get("vsrun"):
            return say("other") if run_name and mine else built
        theirs, their_run = self._other_rows(kind, qs)
        if theirs is None or their_run is None:
            return built
        if not run_name:
            return say("this", vs_run=their_run)
        if not mine:
            return say("this_none", vs_run=their_run)
        got = catalog_mod.overlay_model_run(built, theirs, built[3].get("vs_other") or qs["vsmodel"], their_run)
        units = catalog_mod.in_another_unit(built[0], theirs[0])
        if got is not built:
            return got[:3] + (dict(got[3], vs_units=units),) if units else got
        return say("other_unit", vs_run=their_run, vs_units=units) if units else say("other_none", vs_run=their_run)

    _vol_cache: dict = {}

    def _run_volume(self, run_name) -> "dict | None":
        """A run's recorded cell volume, for figures per µm³: ``{"start", "end", "mean", "unit"}`` over its verified
        window, from the quantity its model's whole-cell spec names ``volume`` (read as the whole-cell page reads
        it). None when the run is not found, recorded no volume, or gives it in a unit other than fL (= µm³)."""
        if not run_name:
            return None
        if run_name in self._vol_cache:
            return self._vol_cache[run_name]
        got = None
        try:
            run = self._run({"run": run_name})
            model = self._model_of(run) if run is not None else None
            spec = units_mod.whole_cell(getattr(model, "family", None), units_mod.repo_of(model)) if run is not None else None
            if spec is not None and run_view.CellSeries.available(run):
                cs = self._cell_cache.get(run.name)
                if cs is None:
                    cs = self._cell_cache[run.name] = run_view.CellSeries(run, spec)
                v = cs.series.get("volume")
                v = v[np.isfinite(v)] if v is not None else None
                if v is not None and len(v) and float(v.min()) > 0 and cs.units.get("volume") in ("fL", "µm³"):
                    got = {"start": float(v[0]), "end": float(v[-1]), "mean": float(v.mean()), "unit": "µm³"}
        except Exception:                     # noqa: BLE001 -- no volume: the figures stay per cell
            traceback.print_exc()
        self._vol_cache[run_name] = got
        return got

    def _per_volume(self, qs, built, run_name):
        """The list per µm³ of cell when asked (``?per=um3``): each run's figures by its own run's volume
        (``catalog.per_volume``); ``per_volume_missing`` names a run that recorded none."""
        if qs.get("per") != "um3":
            return built
        other = built[3].get("vs_run")
        own_v, other_v = self._run_volume(run_name), self._run_volume(other) if other and built[3].get("vs_paired") else None
        out = catalog_mod.per_volume(built, own_v, other_v)
        missing = [n for n, v in ((run_name, own_v), (other if built[3].get("vs_paired") else None, other_v)) if n and v is None]
        return out[:3] + (dict(out[3], per_volume_asked=True, per_volume_missing=missing),)

    def _other_only_table(self, kind, qs, vs_other) -> "dict | None":
        """The compared model's own list (``kind``), from its run (``?vsrun=``), for what only it has: the same
        columns and rows its own Explorer shows, filtered and sorted as this list is. None when it cannot be built."""
        ids = {x["id"] for x in vs_other["items"]}
        if not ids:
            return None
        built, run_name = self._other_rows(kind, qs)          # the names alone still show
        if built is None:
            return None
        cols, rows = built[0], [r for r in built[1] if r.get("id") in ids]
        fl = [f for f in qs.get("f", "").split(",") if f and not f.startswith("vs_")]
        total, page_rows = catalog_mod.query(rows, qs.get("q", ""), fl, qs.get("sort") or None,
                                             qs.get("dir", "desc") != "asc", 0, 500)
        return {"columns": cols, "rows": page_rows, "total": total, "run": run_name}

    def _catalog(self, qs):
        kind = qs.get("kind", "")
        param_counts = None
        if kind == "parameters" and not self._supports()["parca"]:
            # a model outside the ParCa lineage lists only the subcategories it has values for, and
            # opens on the first of them (ParCa's tables -- scalars, the growth-rate table ... -- are empty)
            param_counts = catalog_mod.param_counts(self.regulation(), self.catalog(), self.index)
            if not qs.get("sub"):
                first = next((k for k, _, _ in catalog_mod.PARAM_SUBS if param_counts.get(k)), None)
                if first:
                    qs = dict(qs, sub=first)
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
        # how the run was set up differently from the reference (the baseline model, or ?ref=<run>):
        # in Parameters only, when asked (?ref=) -- the model's parameters and inputs, and the run's
        # perturbations. The molecule categories show how the run came out (Compare with), not this
        differ_by_sub: dict = {}
        param_sub = qs.get("sub") or "scalars"
        if qs.get("ref") and kind == "parameters":
            diff, code = self._differences(qs)
            if code == 200:
                # how many entries differ in each subcategory, so the list can say where to look;
                # opened without a subcategory, the page starts at the first one that differs
                m = diff.get("model") or {}
                for x in (m.get("inputs") or []) + (m.get("refit") or []):
                    differ_by_sub[x.get("sub")] = differ_by_sub.get(x.get("sub"), 0) + 1
                # a perturbation sets a unit's basal synthesis probability: it is that parameter
                if diff.get("perturbations"):
                    differ_by_sub["basal_prob"] = differ_by_sub.get("basal_prob", 0) + len(diff["perturbations"])
                for sub, nm in (m.get("params_only") or {}).items():
                    differ_by_sub[sub] = differ_by_sub.get(sub, 0) + len(nm.get("new") or []) + len(nm.get("missing") or [])
                if not qs.get("sub"):
                    param_sub = next((k for k, _, _ in catalog_mod.PARAM_SUBS if differ_by_sub.get(k)), param_sub)
                    if param_sub != "scalars":
                        built, run_name = self._catalog_rows(kind, dict(qs, sub=param_sub))
                built = catalog_mod.overlay_setup(built, diff, kind, param_sub)
        # which molecules came out differently from the run in Compare with (?cmp=<run>)
        if (qs.get("cmp") or qs.get("vsl")) and kind in ("proteins", "complexes", "tus", "tfs", "metabolites"):
            got = self._behaviour(qs)
            if got is not None:
                ents, label, n_compared, how = got
                built = catalog_mod.overlay_behaviour(built, ents, label, n_compared)
                built = built[:3] + (dict(built[3], behav_mode=how["mode"], behav_n_mine=how["n_mine"],
                                          behav_n_ref=how["n_ref"], behav_methods=how["methods"],
                                          behav_tested=how["tested"], behav_key=how.get("key"),
                                          behav_warning=how.get("warning")),)
        # a saved comparison of variants (?comparison=<name>): a fold change and q column per contrast
        if qs.get("comparison") and kind in ("proteins", "complexes", "tus", "tfs", "metabolites"):
            try:
                res = comparison_routes.results(self, comparison_routes.store().get(qs["comparison"]))
                built = catalog_mod.overlay_comparison(built, res, self.index)
            except (FileNotFoundError, ValueError) as e:
                built = built[:3] + (dict(built[3], cmpg_error=f"comparison {qs['comparison']!r}: "
                                                               f"{'not saved' if isinstance(e, FileNotFoundError) else e}"),)
        # which of these the model in Compare with has too (?vsmodel=<key>): matched, with what the match rests on
        vs_other = None
        if qs.get("vsmodel") and kind in matching_mod.KINDS:
            got = self._matched_for(qs["vsmodel"], qs)
            if got is not None:
                matched, this_name, other_name = got
                built = catalog_mod.overlay_model(built, matched[kind], this_name, other_name)
                built = self._vs_run_columns(kind, qs, built, run_name)   # beside each run column, the other run's
                vs_other = {"name": other_name, "n": len(matched[kind]["only_b"]),
                            "items": matched[kind]["only_b"][:500]}
        elif qs.get("vsmodel") and kind == "parameters":
            got = self._matched_for(qs["vsmodel"], qs)
            pm = self._param_pairs(qs["vsmodel"], got[0], dict(qs, sub=param_sub)) if got is not None else None
            if pm is not None:
                this_name, other_name = got[1], got[2]
                built = catalog_mod.overlay_model(built, pm, this_name, other_name)
                built = catalog_mod.overlay_model_value(built, other_name)
                vs_other = {"name": other_name, "n": len(pm["only_b"]), "items": pm["only_b"][:500]}
                qs = dict(qs, sub=param_sub)          # the other model's own rows: the same list
        built = self._per_volume(qs, built, run_name)     # per µm³ of cell, when asked
        met_subs = None
        if kind == "metabolites":
            built, met_subs = self._met_sub(built, qs, run_name)
        cols, rows, filters, summary = built
        rows, nm = self._new_missing(kind, qs, rows)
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
               "run": run_name, "new_missing": nm}
        if run_name and any(c["key"] == "start" for c in cols):      # ids with no count because the run lists them twice
            out["summary"] = dict(summary, repeated_ids=sorted(getattr(self._run(qs), "repeated_ids", None) or {}))
        if vs_other is not None:
            vs_other["table"] = self._other_only_table(kind, qs, vs_other)
            out["vs_only_other"] = vs_other
        if met_subs is not None:
            out["sub"], out["subs"] = met_subs
        if kind == "parameters":
            counts = catalog_mod.param_counts(self.regulation(), self.catalog(), self.index)
            out["sub"] = param_sub
            values = param_flow.list_values(checkout_mod.family_of(checkout_mod.default())).get(param_sub)
            graph = self._param_graph() if values else None
            if graph is not None:                 # a list's values go to the same places: said once, above it
                got = param_flow.in_cell(graph, param_flow.flow(graph, values),
                                         (self.catalog() or {}).get("processes") or {})
                out["used"] = [{**{k: p[k] for k in ("label", "path", "via", "when")}, "setting": (p["settings"] or [None])[0]}
                           for p in got["processes"] if not p["via"]]
            out["subs"] = [{"key": k, "label": lab, "help": h, "count": counts.get(k, 0), "differ": differ_by_sub.get(k, 0)}
                           for k, lab, h in catalog_mod.PARAM_SUBS
                           if param_counts is None or counts.get(k) or k == param_sub]
            # comparing with another model: how many of each it has, so a list only this model has says so
            if qs.get("vsmodel") in self.models.compared:
                theirs = self._param_counts_of(qs["vsmodel"])
                if theirs is not None:
                    for x in out["subs"]:
                        x["vs_count"] = theirs.get(x["key"], 0)
                    out["vs_names"] = [self._model_name(), checkout_mod.model_name(
                        self.models.compared[qs["vsmodel"]].code()["checkout"])]
        return out, 200

    def _param_counts_of(self, key) -> "dict | None":
        """How many parameters of each list the compared model ``key`` has (as its own Parameters page counts)."""
        mine = self.model
        try:
            self._use(self.models.compared[key])
            return catalog_mod.param_counts(self.regulation(), self.catalog(), self.index)
        except Exception:                     # noqa: BLE001 -- not known: nothing is marked
            traceback.print_exc()
            return None
        finally:
            self._use(mine)

    # Metabolites, by the groups the model itself defines (sim_data): one table, one tab per group
    MET_SUBS = [("all", "All", "Every small molecule in the model"),
                ("amino_acids", "Amino acids", "molecule_groups.amino_acids: the 21 amino acids used in translation"),
                ("nucleotides", "Nucleotides", "molecule_groups: NTPs, dNTPs and NMPs"),
                ("polyamines", "Polyamines", "molecule_groups.polyamines"),
                ("lipids", "Lipids", "molecule_groups.lipids"),
                ("homeostatic", "Homeostatic targets", "Metabolites with a homeostatic target concentration in metabolism (conc_dict)"),
                ("exchanged", "Exchange metabolites", "Can be taken up from or secreted to the medium (external_state)")]
    _met_groups_cache: dict = {}
    _rna_roles_cache: dict = {}

    def _rna_roles(self) -> dict:
        """What each transcription unit makes, from the model (sim_data): its type from rna_data's
        flags (is_mRNA / is_tRNA / is_rRNA / is_miscRNA, is_unprocessed), and for an unprocessed
        unit the mature RNAs RNA maturation makes from it (rna_maturation_stoich_matrix:
        mature RNAs x unprocessed units). Keyed by id without compartment."""
        cache = str(Path(self.model.cache).resolve())
        if cache not in self._rna_roles_cache:
            roles = self.model.facts().get("rna_roles")
            out = (dict(roles, mature=set(roles.get("mature") or ())) if roles else      # without it: no roles shown
                   {"tu": {}, "made_from": {}, "cistrons": {}, "mature": set()})
            self._rna_roles_cache[cache] = out
        return self._rna_roles_cache[cache]

    def _tu_from_flags(self, b: str) -> "dict | None":
        """A transcription unit's type from its own flags in the regulation view (is_mRNA / is_rRNA / is_tRNA),
        for a model whose facts say nothing more: no processing, nothing it is cut into."""
        reg = self.regulation() if self.regulation else None
        u = (reg or {}).get("tu_index", {}).get(b)
        if u is None:
            return None
        t = reg["tus"][u]
        ty = "mRNA" if t.get("is_mRNA") else "rRNA" if t.get("is_rRNA") else "tRNA" if t.get("is_tRNA") else "RNA"
        return {"type": ty, "unprocessed": False, "makes": []}

    def _rna_role(self, eid: str) -> dict:
        """For a molecule page: {"tu": {type, unprocessed, makes:[{id,name}]}} when the id is a
        transcription unit, {"made_from": [{id,name}]} when it is a mature RNA."""
        roles = self._rna_roles()
        b = eid.rsplit("[", 1)[0]
        named = lambda x: {"id": x, "name": self.index.entries.get(x, {}).get("short") or x}   # noqa: E731
        out = {}
        t = roles["tu"].get(b) or self._tu_from_flags(b)
        if t:
            out["tu"] = dict(t, makes=[named(x) for x in t["makes"]])
        if b in roles["made_from"]:
            out["made_from"] = [named(x) for x in roles["made_from"][b]]
        return out

    def _met_groups(self) -> dict:
        cache = str(Path(self.models.default.cache).resolve())
        if cache not in self._met_groups_cache:          # without the model's groups: "All" only
            g = self.models.default.facts().get("metabolite_groups") or {}
            self._met_groups_cache[cache] = {k: set(v) for k, v in g.items()}
        return self._met_groups_cache[cache]

    def _met_sub(self, built, qs, run_name):
        """The metabolites table narrowed to one of the model's groups (?sub=), with, for amino
        acids and nucleotides in a run, the growth-limits means per tick. Returns (built, (sub, subs))."""
        cols, rows, filters, summary = built
        groups = self._met_groups()
        sub = qs.get("sub") or "all"
        if sub != "all" and sub not in groups:
            sub = "all"
        subs = [{"key": k, "label": lab, "help": h,
                 "count": len(rows) if k == "all" else sum(1 for r in rows if r["id"] in groups.get(k, ()))}
                for k, lab, h in self.MET_SUBS if k == "all" or groups.get(k)]
        if sub == "all":
            return built, (sub, subs)
        rows = [r for r in rows if r["id"] in groups[sub]]
        import numpy as np
        run = None
        if run_name:
            try:
                run = self._run({"run": run_name})
            except Exception:                    # noqa: BLE001 -- no run: model columns only
                run = None
        if run is not None and sub in ("amino_acids", "nucleotides"):
            facts = self._model_facts(run)
            ids = facts.get("ids") or {}
            g = self._growth_cache.get(run.name)
            if g is None:
                g = self._growth_cache[run.name] = self._growth_read(run)
            F = g.get("fields") or {}
            mean = lambda k, j: (float(np.nanmean(F[k][:, j]))                   # noqa: E731
                                 if k in F and F[k].ndim == 2 and j < F[k].shape[1] else None)
            order = [str(x).rsplit("[", 1)[0] for x in ids.get("amino acid" if sub == "amino_acids" else "NTP", [])]
            if sub == "amino_acids":
                extra = [("aa_synthesis", "Estimated synthesis (molecules/time step)", "num", "growth_limits.aa_synthesis: translation's estimate from its synthesis enzymes' counts and saturation, used for tRNA charging and metabolism's target; the molecules are made by metabolism's reactions (the FBA columns). Mean per time step"),
                         ("trna_charged", "tRNA aminoacylation (molecules/time step)", "num", "growth_limits.trna_charged, mean over time steps"),
                         ("aas_used", "Consumed in translation (molecules/time step)", "num", "growth_limits.aas_used, mean over time steps"),
                         ("fraction_trna_charged_aa", "Fraction of tRNA charged", "pct", "aminoacylated fraction of its tRNA (growth_limits.fraction_trna_charged), mean over time steps")]
            else:
                extra = [("ntp_request_size", "Requested, transcript elongation (molecules/time step)", "num", "growth_limits.ntp_request_size, mean over time steps"),
                         ("ntp_used", "Consumed, transcript elongation (molecules/time step)", "num", "growth_limits.ntp_used, mean over time steps")]
            new_rows = []
            for r in rows:
                r = dict(r)
                if r["id"] in order:
                    j = order.index(r["id"])
                    for k, *_ in extra:
                        r["g_" + k] = mean(k, j)
                new_rows.append(r)
            rows = new_rows
            cols = cols + [catalog_mod.col("g_" + k, lab, kind, True, h) for k, lab, kind, h in extra]
        return (cols, rows, filters, dict(summary, total=len(rows))), (sub, subs)

    _nm_rows: dict = {}

    _code_cmp: dict = {}

    def _code_diff(self, run, ref_run=None) -> dict:
        """The run's listeners and processes against a reference, each described by its own code:
        another run (what that run's output shows), else what the baseline model's code writes
        (baseline.py, a short recording). {"status": ready|being made|not made, "listeners",
        "processes", "compared_with": what the reference is, in words}."""
        if ref_run is not None:
            key = (run.name, "run:" + ref_run.name)
            hit = self._code_cmp.get(key)
            if hit is None:
                hit = self._code_cmp[key] = dict(baseline_mod.compare_runs(run, ref_run), status="ready",
                                                 source={"kind": "run", "label": ref_run.name}, ref_label=ref_run.name,
                                                 compared_with=f"what {ref_run.name} recorded")
            return hit
        if not self._supports()["parca"]:
            # the baseline is what v2ecoli's own code records (baseline.py): there is none for another model
            return {"status": "unavailable", "reason": "no baseline recording for this model"}
        mb = self.models.default
        ref = baseline_mod.load(mb.cache, mb.index_dir)
        if ref is None:
            baseline_mod.warm(mb.cache, mb.index_dir)
            return {"status": baseline_mod.status(mb.cache, mb.index_dir)}
        # keyed by the reference too: it is remade when the baseline's code changes, and a
        # comparison against the old one must not be served after that
        key = (run.name, baseline_mod.reference_id(mb.cache, mb.index_dir))
        hit = self._code_cmp.get(key)
        if hit is None:
            src = ref.get("source") or {}
            label = "the baseline model" + (f" ({src['label']}{', ' + src['when'] if src.get('when') else ''})"
                                            if src.get("label") else "")
            secs = ref.get("seconds")
            hit = self._code_cmp[key] = dict(baseline_mod.compare(run, ref), status="ready",
                                             reference_seconds=secs, source=src, ref_label=label,
                                             compared_with=(f"a {secs:g} s recording of {label}"
                                                            if secs else f"what {label} writes"))
        return hit

    def _measure_new_missing(self, run, meas) -> "dict | None":
        """Tag each measurement the run wrote that the baseline's code does not (``nm: "new"``),
        and add, under its listener, each the baseline writes that the run did not
        (``nm: "missing"``). Counts, or None when nothing differs or the reference is not ready."""
        cd = self._code_diff(run)
        lc = (cd.get("listeners") or {})
        new, missing = set(lc.get("new") or []), set(lc.get("missing") or [])
        # a field the model's code declares but the baseline never writes (unique_molecule_counts
        # on a main without #904): not missing from this run -- nobody records it. Said so.
        mb = self.models.default
        ref = baseline_mod.load(mb.cache, mb.index_dir) if cd.get("status") == "ready" else None
        if ref is not None:
            written = set(ref.get("listener_columns") or [])
            # what this checkout's own code writes, when it is not main: a field it writes and main
            # does not is new in this checkout, not one nothing writes
            here, pending = None, False
            if baseline_mod.checkout_source() is not None:
                here_ref = baseline_mod.load(mb.cache, mb.index_dir, baseline_mod.checkout_source())
                if here_ref is None:              # being made (~20 s): say nothing rather than guess
                    baseline_mod.warm(mb.cache, mb.index_dir, checkout=True)
                    pending = True
                else:
                    here = set(here_ref.get("listener_columns") or [])
            has = lambda cols, c: c in cols or any(w.startswith(c + "__") for w in cols)  # noqa: E731
            for a in meas.get("areas") or []:
                for L in a.get("listeners") or []:
                    for f in L.get("fields") or []:
                        c = str(f.get("column"))
                        if not f.get("recorded") and not has(written, c) and not pending:
                            f["nm"] = "checkout" if here is not None and has(here, c) else "unwritten"
        if not new and not missing:
            return None
        placed = set()
        everything = new | missing
        for a in meas.get("areas") or []:
            for L in a.get("listeners") or []:
                # a declared field that is really a group of columns (unique_molecule_counts: one
                # entry in the model's list, one column per molecule type in the output) gives
                # way to its columns
                L["fields"] = [f for f in L.get("fields") or []
                               if not any(c.startswith(str(f.get("column")) + "__") for c in everything)]
                for f in L["fields"]:
                    if f.get("column") in new:
                        f["nm"] = "new"
                    elif f.get("column") in missing:
                        f["nm"] = "missing"
                    placed.add(f.get("column"))
        # each missing field under its listener, in the area it belongs to (a listener split across
        # areas by measurements.FIELD_AREAS gets each in its own); a section the run has none of yet
        # is made for it
        areas = {a["area"]: a for a in meas.get("areas") or []}
        for c in sorted(missing - placed):
            lname = c.split("__")[1] if c.count("__") >= 2 else None
            if not lname:
                continue
            home = measurements_mod.field_area(lname, c, measurements_mod.area_of(lname))
            a = areas.get(home)
            if a is None:
                a = areas[home] = {"area": home, "desc": "", "listeners": []}
                meas.setdefault("areas", []).append(a)
            L = next((x for x in a["listeners"] if x.get("name") == lname), None)
            if L is None:
                L = {"name": lname, "label": lname.replace("_", " "), "area": home, "writers": [], "fields": []}
                a["listeners"].append(L)
            L["fields"].append({"column": c, "label": c.split("__", 2)[-1].replace("__", " ").replace("_", " "),
                                "unit": "", "array": False, "recorded": False, "nm": "missing"})
            placed.add(c)
        for a in meas.get("areas") or []:
            # a section left with no fields (a group entry that gave way to its columns) is dropped
            a["listeners"] = [L for L in a.get("listeners") or [] if L.get("fields")]
            for L in a.get("listeners") or []:
                L["n_fields"] = len(L["fields"])
                L["n_recorded"] = sum(bool(f.get("recorded")) for f in L["fields"])
            a["n_fields"] = sum(x.get("n_fields", 0) for x in a.get("listeners") or [])
            a["n_recorded"] = sum(x.get("n_recorded", 0) for x in a.get("listeners") or [])
        return {"new": len(new), "missing": len(missing), "ref_label": cd.get("ref_label") or "the baseline model",
                "kept": lc.get("kept")}

    def _new_missing(self, kind, qs, rows) -> tuple:
        """What in this category is new in the open run's model, or missing from it, compared with
        the baseline model. Rows new to it are tagged (``nm: "new"``); with ``?nm=1`` the table is just
        those, plus main's rows this model lacks (``nm: "missing"``). Returns (rows, counts or None)."""
        if self._run(qs) is None:
            return rows, None
        diff, code = self._differences(dict(qs, ref="main"))
        if code != 200:
            return rows, None
        m = diff.get("model") or {}
        if kind == "parameters":
            got = (m.get("params_only") or {}).get(qs.get("sub") or "scalars") or {}
        elif kind == "processes":
            # processes come from the run's code: what its ledger shows against the baseline's
            cdp = self._code_diff(self._run(qs))
            pc = cdp.get("processes") or {}
            name_of = lambda r: str(r.get("id", "")).rsplit("/", 1)[-1]  # noqa: E731
            gone = set(pc.get("missing") or [])
            got = {"new": [{"id": n, "name": n} for n in pc.get("new") or []],
                   "missing": [{"id": r.get("id"), "name": r.get("name")} for r in rows if name_of(r) in gone]}
            if not got["new"] and not got["missing"]:
                return rows, None
            miss_ids = {x["id"] for x in got["missing"]}
            tagged = [dict(r, nm="missing") if r.get("id") in miss_ids else r for r in rows]
            extra = [{"id": x["id"], "name": x["name"], "nm": "new", "nolink": True} for x in got["new"]]
            show = qs.get("nm") == "1"
            rows = ([r for r in tagged if r.get("nm")] + extra) if show else tagged + extra
            return rows, {"new": len(extra), "missing": len(miss_ids), "showing": show,
                          "ref_label": cdp.get("ref_label") or "the baseline model"}
        else:
            got = (m.get("categories") or {}).get(kind) or {}
        new_ids = {x["id"] for x in got.get("new") or []}
        missing = got.get("missing") or []
        if not new_ids and not missing:
            return rows, None
        rows = [dict(r, nm="new") if r.get("id") in new_ids else r for r in rows]
        if qs.get("nm") == "1":
            ref_rows = self._reference_rows(kind, qs.get("sub") or "scalars")
            gone = {x["id"] for x in missing}
            rows = [r for r in rows if r.get("nm") == "new"] + \
                   [dict(r, nm="missing") for r in ref_rows if r.get("id") in gone]
        return rows, {"new": len(new_ids), "missing": len(missing), "ref_label": diff.get("ref_label") or "the baseline model",
                      "showing": qs.get("nm") == "1"}

    def _reference_rows(self, kind, sub) -> list:
        """A category's rows in the baseline model (no run), to list what the open run's model lacks."""
        mb = self.models.default
        key = (str(mb.cache), kind, sub if kind == "parameters" else None)
        hit = self._nm_rows.get(key)
        if hit is None:
            if kind == "parameters":
                hit = catalog_mod.parameters(mb.index, mb.regulation(), {"processes": {}}, sub)[1]
            else:
                hit = differences_mod.category_rows(kind, mb.index, mb.regulation(), catalog_mod)
            self._nm_rows[key] = hit
        return hit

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
        # comparing with another model: its counterpart, and its run's figures beside this run's, as on the page
        if qs.get("vsmodel") and kind in matching_mod.KINDS:
            got = self._matched_for(qs["vsmodel"], qs)
            if got is not None:
                built = catalog_mod.overlay_model(built, got[0][kind], got[1], got[2])
                built = self._vs_run_columns(kind, qs, built, out.get("run"))
        built = self._per_volume(qs, built, out.get("run"))
        if qs.get("comparison") and kind in ("proteins", "complexes", "tus", "tfs", "metabolites"):
            try:                                   # a saved comparison's columns, as on the page
                built = catalog_mod.overlay_comparison(
                    built, comparison_routes.results(self, comparison_routes.store().get(qs["comparison"])), self.index, export=True)
            except (FileNotFoundError, ValueError):
                pass                               # the page said why; the table is exported without them
        if kind == "metabolites":
            built = self._met_sub(built, qs, out.get("run"))[0]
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

    _medium_cache: dict = {}

    def _medium_flag(self, run, cache: Path) -> "dict | None":
        """anomalies.medium_flag for a run: the media it recorded against the conditions its own
        model fitted. Kept per run (a recorded run's output does not change; forget_run_caches drops
        it). None when either side is not recorded, or the run's output cannot be read now (its own
        pages then say why)."""
        if run.name in self._medium_cache:
            return self._medium_cache[run.name]
        col = "listeners__fba_results__media_id"
        try:
            t = run_view.history_table(run, ["global_time", col])
            media = sorted({str(m) for m in t[col].to_pylist() if m}) if col in t.column_names else []
            m = self.models.default if cache == self.models.default.cache else self.models.for_cache(cache)
            conds = ((m.regulation() or {}).get("media") or {}).get("conditions") or {}
        except lineages_mod.ChangedOutput:
            return None                         # refused on the run's own pages; asked again next time
        except Exception:                       # noqa: BLE001 -- an unreadable run is not flagged
            media, conds = [], {}
        flag = anomalies.medium_flag(media, conds, cache.name)
        self._medium_cache[run.name] = flag
        return flag

    _exch_cache: dict = {}

    def _record_offer(self) -> dict:
        """What "Record a run" offers for this Explorer's model: the recording options its builder declares (each
        with what it adds and costs; not how it is turned on) and, where the model takes a medium, its cache's saved
        media with the cache's own first. Nothing for a model that declares none."""
        from viva_wholecell_explorer import ledger
        family = checkout_mod.family_of(checkout_mod.default())
        decl = ledger.record_options(family)
        opts = [{k: o.get(k) for k in ("key", "label", "adds", "size", "heavy")} for o in decl["options"]]
        media, own = [], None
        if decl["media"]:
            try:
                md = self.regulation().get("media") or {}
                media = sorted((md.get("media") or {}).keys())
                own = ((md.get("conditions") or {}).get(md.get("condition")) or {}).get("nutrients")
            except Exception:                    # noqa: BLE001 -- the model's media not readable: none offered
                media = []
        if own in media:
            media = [own] + [m for m in media if m != own]
        # the model's conditions, where it declares how to build a condition's cache: each with its medium and doubling
        # time, the cache's own first, and whether its cache is built yet (the Explorer builds it when asked)
        conds, own_c = [], None
        if decl.get("conditions"):
            try:
                md = self.regulation().get("media") or {}
                own_c = md.get("condition")
                for name, c in (md.get("conditions") or {}).items():
                    built = name == own_c or checkout_mod.has_build(replay_jobs.condition_cache(replay_jobs.REPO, name))
                    conds.append({"name": name, "media": c.get("nutrients"), "doubling_min": c.get("doubling_min"),
                                  "own": name == own_c, "built": bool(built)})
            except Exception:                    # noqa: BLE001 -- the model's conditions not readable: none offered
                conds = []
            conds.sort(key=lambda c: not c["own"])
        return {"options": opts, "media": media, "own_media": own if own in media else None, "conditions": conds}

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
                    out["exchange_error"], out["not_recorded"] = run_view.said(exc), run_view.is_missing(exc)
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
                imp = self._import_limits(run)
                for r in rows:
                    if r["species"] in imp.get("by_id", {}):
                        r["import"] = imp["by_id"][r["species"]]
                out["import_changed"] = imp.get("changed")
                rows.sort(key=lambda r: -abs(r["mean"]))
                out["exchange"] = rows
        recipe = (md.get("media") or {}).get(media_id) or {}
        out["medium"] = media_id
        out["media_ids"] = sorted((md.get("media") or {}).keys())
        out["composition"] = sorted(
            ({"id": k, "name": name(k), "mM": v, "unlimited": v is None} for k, v in recipe.items()),
            key=lambda r: (not r["unlimited"] and not r["mM"], r["name"].lower()))
        return out, 200

    _import_cache: dict = {}

    def _import_limits(self, run) -> dict:
        """Each exchange molecule's import limit in the run, from fba_results (in the model's native
        exchange order): "unlimited", a limit in mmol/gDW/h, or "none" (not importable). Taken at
        the run's last tick; "changed" says whether any differed across the run (a medium shift)."""
        hit = self._import_cache.get(run.name)
        if hit is not None:
            return hit
        F = "listeners__fba_results__"
        cols = [F + "unconstrained_molecules", F + "constrained_molecules", F + "uptake_constraints"]
        ids = (self._model_facts(run).get("ids") or {}).get("exchange (native)") or []
        hit = {}
        try:
            t = run_view.history_table(run, ["global_time", *cols])
            keep = {float(x) for x in run.times}
            rows = [k for k, x in enumerate(t["global_time"].to_pylist()) if float(x) in keep]
            vals = {c: t[c].to_pylist() for c in cols}
            good = [k for k in rows if all(isinstance(vals[c][k], list) and len(vals[c][k]) == len(ids) for c in cols)]
        except Exception:                        # noqa: BLE001 -- not recorded: nothing said
            good = []
        if ids and good:
            def at(k):
                u, c, lim = (vals[col][k] for col in cols)
                return {sid: ("unlimited" if u[i] else round(float(lim[i]), 6) if c[i] else "none")
                        for i, sid in enumerate(ids)}
            last = at(good[-1])
            hit = {"by_id": last, "changed": any(at(k) != last for k in good[:: max(1, len(good) // 50)])}
        self._import_cache[run.name] = hit
        return hit

    def _reactions(self, eid, qs):
        rxns = self.index.reactions_of(eid)
        out = {"id": eid, "reactions": rxns}
        rates, run = self._rates_for(qs, out)
        run = run or self._run(qs)
        for r in rxns:
            self._enrich(r, rates, run)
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
        self._enrich(r, rates, run or self._run(qs))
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
            out["stats"] = run_view.rate_stats(series)
        own = self._own_rates(run, out) if rates is None and r.get("type") == "metabolic" else None
        kept = own.series(rid) if own is not None else None
        if kept:                                       # in the run's own unit: no reactions per second to compare molecules or enzymes with
            out["series"] = dict(kept, reversible=bool(r.get("reversible")))
            out["stats"] = own.stats(rid)
        if run is not None:
            out["participants"] = self._reaction_participants(run, r, series)
            out["enzymes"] = self._reaction_enzymes(run, r, series)
        return out, 200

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
                       "coeff": p.get("coeff", 1), "compartment": p["compartment"], "has_page": p.get("has_page", True)}
                if c is not None and len(c):
                    row.update(first=float(c[0]), last=float(c[-1]), spark=[regulation_mod.whole(float(x)) for x in c])
                if series and mf is not None:
                    sp = mf.split(p["species"], top=100000)
                    if sp:
                        me = next((x for x in sp["reactions"] if x["reaction"] == r["id"]), None)
                        lost = max((x.get("missing", 0) for x in sp["reactions"]), default=0)
                        tot_made, tot_used = (None if lost else sum(x[k] for x in sp["reactions"]) for k in ("made", "used"))
                        if me:
                            row["made_here"], row["used_here"] = me["made"], me["used"]
                            row["fba_made"], row["fba_used"] = tot_made, tot_used
                            row["n_fba_reactions"] = sp["n_reactions"]
                            if lost:                                 # no share of a total that is not whole
                                row["fba_missing"] = lost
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
                   "first": float(cnt[0]), "last": float(cnt[-1]), "mean": float(cnt.mean()), "spark": [regulation_mod.whole(float(x)) for x in cnt]}
            if kcat and series and len(r["catalysts"]) == 1:
                cap = kcat * cnt[: len(series["rate"])]
                with np.errstate(divide="ignore", invalid="ignore"):
                    used = np.abs(np.asarray(series["rate"])) / cap
                ok = np.isfinite(used)
                ok[: series.get("idle", 0)] = False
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

    def _any_series(self, run) -> "tuple[object, str | None]":
        """A run's per-entity series, and what went wrong reading them. For a model whose runs do not record the
        expression listeners (outside the ParCa lineage): what its verified counts say (mRNA and protein copies),
        from any replayed run of it."""
        if run is None or self.regulation is None or not self._same_layout(run):
            return None, None
        listened = regulation_mod.ExpressionSeries.available(run)
        if not listened and (self._supports()["parca"] or not hasattr(run, "offsets")):
            return None, None
        series = self._expr_cache.get(run.name)
        if series is None:
            try:
                series = self._expr_cache[run.name] = regulation_mod.ExpressionSeries(
                    run, self.regulation(), counts_only=not listened)
            except Exception as exc:           # noqa: BLE001 -- said on the page
                return None, run_view.said(exc)
        return series, None

    def _expression(self, qs):
        if self.regulation is None:
            return {"error": "no regulation table"}, 404
        eid = qs.get("id", "")
        e = self.index.entries.get(eid)
        if e is None:
            return {"error": "unknown identifier"}, 404
        reg = self.regulation()
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        run = self._run(qs)
        series, failed = self._any_series(run)
        if failed:
            flags = dict(flags, series_error=failed)
        symbol = (e.get("gene") or {}).get("symbol")
        v = regulation_mod.expression_view(reg, eid, symbol, series=series,
                                           autoreg_wired=bool(flags.get("autoreg_wired")))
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
            c["units"] = [{"id": u.rsplit("[", 1)[0], "name": name(u.rsplit("[", 1)[0])} for u in c.get("units") or []]
        for x in v.get("proteins") or []:
            x["name"] = name(x["id"])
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
        # where this model's protein copies can be, besides free: what the caption says they include
        v["copies_include"] = [w for w, have in (("complexes", any(len(x) > 1 for x in reg["membership"].values())),
                                                 ("active machinery", bool(reg.get("machinery"))),
                                                 ("promoter-bound TFs", bool(reg.get("tf_parts")))) if have]
        v["run"] = run.summary() if series is not None else None
        v["not_unpacked"] = reg.get("not_unpacked", [])
        return v, 200

    def _metabolism_split(self, run, species_id):
        if not MetabolismFluxes.available(run):
            return {"error": "reaction fluxes not recorded in this run"} if run.meta.get("parquet_dir") else None
        mf = self._flux_cache.get(run.name)
        if mf is None:
            try:
                mf = self._flux_cache[run.name] = MetabolismFluxes(run)
            except Exception as exc:          # parquet missing/odd: say so, don't 500
                return {"error": run_view.said(exc) if run_view.is_missing(exc) else f"reaction fluxes unreadable ({run_view.said(exc)})"}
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


class Server(ThreadingHTTPServer):
    # connections that may wait to be accepted: a page opens many at once, and with Python's default (5) the
    # system resets the rest, so a panel's request fails and the page shows less than the run has
    request_queue_size = 128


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
    # loaded here, on the main thread: pyarrow (25, its mimalloc) crashes the whole process when it is first loaded in a
    # thread that ends, as a request's does, and is used again
    try:
        import pyarrow.parquet  # noqa: F401
    except ImportError:
        pass                                             # a model's environment without it
    return Server((host, port), partial(Handler, models=models, runs=runs, jobs=jobs))


def _fast_yaml() -> bool:
    """Parse YAML with libyaml (PyYAML's C parser) in this process, when it is installed.

    At start-up the Explorer reads every study.yaml of the workbench's workspaces in the
    background (the workbench's own listing code, which calls ``yaml.safe_load``). With the
    pure-Python parser that is ~20 s for a workspace of a few hundred runs, and while that
    thread holds the interpreter every request's small file reads wait their turn: the first
    page sat blank for 20 s. The C parser gives the same result in a fraction of the time.
    Only ``safe_load`` is changed, and only in the Explorer's own process."""
    try:
        import yaml
    except ImportError:
        return False
    if not getattr(yaml, "__with_libyaml__", False) or getattr(yaml.safe_load, "_v2e_fast", False):
        return False

    def safe_load(stream):
        return yaml.load(stream, Loader=yaml.CSafeLoader)
    safe_load._v2e_fast = True
    yaml.safe_load = safe_load
    return True


def _quiet_warnings() -> None:
    """Silence, once for the Explorer's process, the warnings of two things it calls all the time:
    the workbench's run listing and the cache check's advisory "environment drifted" note. Set
    here rather than with warnings.catch_warnings() around each call, which changes the filters
    of the whole process and, from a background thread, swallowed other threads' warnings."""
    import warnings
    warnings.filterwarnings("ignore", module=r"vivarium_workbench(\.|$)")
    warnings.filterwarnings("ignore", message=r"Cache at .* fit-path environment drifted")


_MODEL_SOURCE: dict = {}


def _organism(flat_dir) -> dict | None:
    """The strain the model is built from, as its genome file names it: the first line of the
    sequence ParCa reads (">U00096.3 Escherichia coli str. K-12 substr. MG1655, complete genome").
    None when the file is not there or has no header, so the page shows no strain rather than a guess."""
    if not flat_dir:
        return None
    path = Path(flat_dir) / "sequence.fasta"
    try:
        with open(path, encoding="utf-8") as fh:
            head = fh.readline().strip()
    except OSError:
        return None
    m = re.match(r">(\S+)\s+(.+?)(?:,\s*complete genome)?$", head)
    if not m:
        return None
    acc, name = m.groups()
    s = re.search(r"str\.\s+(.+?)\s+substr\.\s+(\S+)", name)
    return {"accession": acc, "name": name, "genus_species": " ".join(name.split()[:2]),
            "strain": f"{s.group(1)} {s.group(2)}" if s else None, "file": str(path)}


def _organism_of(model) -> "dict | None":
    """A model's organism as its pages show it: its own identity, with the strain its genome file names
    (``_organism``) where it has one -- the E. coli models' ParCa genome; else the identity's own strain."""
    org = dict((_identity_of(model).get("organism") or {}))
    try:
        genome = _organism(model.index.meta.get("flat_dir"))
    except Exception:                         # noqa: BLE001 -- no genome file read: the identity's alone
        genome = None
    if genome and genome.get("strain"):
        org.update(strain=genome["strain"], strain_source=f"its genome file (GenBank {genome['accession']})")
        org.setdefault("name", genome.get("genus_species"))
    return org or None


def _part_kinds(catalog) -> "dict | None":
    """kind -> how many of the model's parts are of it (process, step, listener ...); None while its catalog
    is not ready."""
    try:
        cat = catalog() if callable(catalog) else catalog
    except Exception:                         # noqa: BLE001 -- not known yet
        return None
    procs = (cat or {}).get("processes") or {}
    if not procs or (cat or {}).get("unavailable"):
        return None
    out: dict = {}
    for p in procs.values():
        out[p.get("kind") or "process"] = out.get(p.get("kind") or "process", 0) + 1
    return out


def _not_recorded(run, e: dict) -> str:
    """Why a run has nothing for a molecule: a gene the model keeps under a key it shares with others (the
    recording says which), a name not in the model, or something outside what the recording covers (it
    says what it covers, meta "covers")."""
    meta = run.meta
    gene = (e.get("gene") or {}).get("id")
    for key, genes in (meta.get("unmatched_gene_keys") or {}).items():
        if gene and gene in genes:
            others = ", ".join(g for g in genes if g != gene)
            return (f"The model keeps this gene's amount under the key {key}, which it shares with {others}: "
                    f"recorded under {key}, not as this gene's own.")
    if not e.get("in_model"):
        return "Not in the model."
    twice = [c["species"] for c in e.get("compartments", []) if c["species"] in (getattr(run, "repeated_ids", None) or {})]
    if twice:
        return f"{'; '.join(s + ' is ' + molecule_ids.why_missing(run, s) for s in twice)}."
    if meta.get("covers"):
        return f"Not recorded in this run, which records {meta['covers']}."
    return "Not among the species this run recorded."


def _recorder_module() -> "str | None":
    """The module that records a run of the model this Explorer reads (for the page's command hint)."""
    try:
        family = checkout_mod.family_of(checkout_mod.default())
    except checkout_mod.NoCheckout:
        return None
    return replay_jobs.RECORDERS.get(family or "v2ecoli")


_DEFAULT_FAMILY = object()


_MODEL_LAYOUTS: dict = {}


def _model_layout(m) -> "str | None":
    """A model's build layout (regulation.layout_of), once per build (``m``: a model, or a request handler, each with
    its ``index`` and ``regulation``); None when it has no regulation table to say it."""
    key = m.index.meta.get("sim_data_sha256") or id(m.index)     # a build is its file: one layout each
    if key not in _MODEL_LAYOUTS:
        try:
            reg = m.regulation() if m.regulation is not None else None
        except Exception:                      # noqa: BLE001 -- no table: no layout, so nothing is read by it
            reg = None
        _MODEL_LAYOUTS[key] = regulation_mod.layout_of(reg) if reg else None
    return _MODEL_LAYOUTS[key]


def _supports(family=_DEFAULT_FAMILY) -> dict:
    """What the page can offer for a model of ``family`` (default: the model this Explorer reads): runs
    (the family has a recorder), and the pages that read a ParCa build -- the model pipeline, media and
    conditions, ParCa's parameter tables -- which only the ParCa lineage (v2ecoli, vEcoli) has. The page
    hides what is not supported."""
    from viva_wholecell_explorer_builders import PARCA_LINEAGE, whole_cell
    if family is _DEFAULT_FAMILY:
        try:
            family = checkout_mod.family_of(checkout_mod.default())
        except checkout_mod.NoCheckout:
            family = None
    parca = family in PARCA_LINEAGE
    # the whole-cell page reads the E. coli models' own listeners (mass, replication, ppGpp ...), and a
    # replay re-runs a generation with their runners: both only for the ParCa lineage so far
    import importlib.util
    own_pipeline = bool(family) and family not in PARCA_LINEAGE and importlib.util.find_spec(
        f"viva_wholecell_explorer_builders.{family}.model_pipeline") is not None
    wc = whole_cell(family)
    return {"runs": replay_jobs.can_record(family), "pipeline": parca or own_pipeline, "media": parca, "parca": parca,
            "cell": wc is not None, "replays": parca,
            # the Genome page: a model that declares its chromosome's origin places its genes from it
            "genome": bool(((wc or {}).get("chromosome") or {}).get("origin")),
            # the Metabolism page: its maps where the model declares maps of its metabolism (and runs can be opened);
            # its network of all reactions for every model (its name index lists them; a run adds the fluxes)
            "metabolism": bool(wc and wc.get("metabolism_map")) and replay_jobs.can_record(family),
            "network": True}


def _identity_of(model) -> dict:
    """The page's part of a model's identity view: organism, logo, linked database, examples."""
    try:
        got = model.identity() if model is not None and hasattr(model, "identity") else {}
    except Exception:  # noqa: BLE001 -- the page goes without
        got = {}
    return {k: got.get(k) for k in ("organism", "logo_svg", "cell_icon", "database", "examples")}


def _model_source(cache_dir) -> dict:
    """Which ParCa the model comes from -- shipped fixture or fresh run -- and, for a fresh one,
    whether main's ParCa inputs changed since (viva_wholecell_explorer.parca_source). Rechecked each minute."""
    from viva_wholecell_explorer import parca_source
    key = str(cache_dir)
    hit = _MODEL_SOURCE.get(key)
    if hit is None or time.time() - hit[0] > 60:
        try:
            hit = _MODEL_SOURCE[key] = (time.time(), parca_source.describe(cache_dir))
        except Exception as e:          # noqa: BLE001 -- said, not hidden
            hit = _MODEL_SOURCE[key] = (time.time(), {"kind": "other", "label": "", "detail": str(e)})
    return hit[1]


def no_cache_message(cache) -> str:
    """What to do when the model cache is not built (a fresh clone has none: out/ is not in git)."""
    py = ".venv/bin/python" if Path(".venv/bin/python").exists() else "python"
    return (f"No model cache at {cache} (no simData.cPickle there).\n"
            "Build it first, from the model checkout (a few seconds; it writes out/cache):\n"
            f"    {py} scripts/build_cache.py\n"
            "then start the Explorer again, or pass --cache a folder that has one. "
            "A recorded run is not needed to open it.")


#: set when the server starts: {"fingerprint", "commit", "pid"} (see replays.code_fingerprint)
STARTED: dict = {}


def main(argv=None):
    p = argparse.ArgumentParser(description="viva-wholecell-explorer: the Whole-Cell Explorer, for a whole-cell model and its runs")
    p.add_argument("--model-repo", default=None,
                   help="the model: its checkout, whose code and files describe it, or package:<name> for a "
                        "model installed in this environment (package:<name>@<python> for another's); "
                        "default: the checkout the cache lies in, else the current folder's")
    p.add_argument("--cache", default=None,
                   help="ParCa cache dir (simData.cPickle + initial_state.json); default: out/cache, "
                        "where scripts/build_cache.py writes one")
    p.add_argument("--index-dir", default="out/browser", help="where the built name index is kept")
    p.add_argument("--flat-dir", default=None, help="the model's flat data files (default: installed package)")
    p.add_argument("--host", default="127.0.0.1",
                   help="the address to listen on; anything but this computer's own lets other computers use it, with no sign-in")
    p.add_argument("--allow-host", action="append", default=[], metavar="NAME",
                   help="another host name requests may be addressed to (repeatable): the name this computer is "
                        "reached by when --host is not its own address")
    p.add_argument("--port", type=int, default=8334)
    p.add_argument("--open", action="store_true", help="open a browser tab")
    p.add_argument("--runs-dir", default="out/browser/runs",
                   help="folder of recorded ledger runs (python -m viva_wholecell_explorer.ledger)")
    p.add_argument("--run", action="append", default=[], help="an extra recorded run dir (repeatable)")
    p.add_argument("--compare-with", action="append", nargs="+", default=[], metavar=("CHECKOUT", "BUILD"),
                   help="another model to compare with (repeatable): its checkout -- any model, or another "
                        "branch of this one -- or package:<name>[@<python>] for an installed one, and its build; "
                        "the build defaults to where the model keeps it, as its builders declare")
    p.add_argument("--workspace", action="append", default=[],
                   help="a workspace whose studies' runs (runs.db, study.yaml) to list; repeatable "
                        "(this checkout's, and those of lineages opened by path, are added anyway)")
    p.add_argument("--lineages-dir", action="append", default=None,
                   help="folder of multigen lineages for the Run menu (default: out; repeatable)")
    a = p.parse_args(argv)
    from viva_wholecell_explorer import checkout
    repo = (a.model_repo or checkout.env_repo() or (a.cache and checkout.find(a.cache))
            or checkout.find(Path.cwd()))
    if repo and str(repo).startswith("package:"):        # a model installed in an environment
        try:
            repo = checkout.resolve(repo, under=a.index_dir)
        except checkout.NoCheckout as e:
            sys.exit(str(e))
    if not repo:
        sys.exit(f"No model checkout: pass --model-repo <a {checkout.PACKAGE} checkout>, set "
                 f"{checkout.ENV}, or start the Explorer inside one.")
    try:
        print(f"Model code: {checkout.set_default(repo)}", flush=True)
    except checkout.NoCheckout as e:
        sys.exit(str(e))
    STARTED.update(fingerprint=replay_jobs.code_fingerprint(),
                   commit=(replay_jobs._git("rev-parse", "HEAD") or "").strip() or None, pid=os.getpid())
    if a.cache is None and checkout.is_installed(checkout.default()) and checkout.default_build(checkout.default()):
        a.cache = str(checkout.default_build(checkout.default()))      # an installed model: where its package keeps it
    if a.cache is None:                   # the baseline model: build_cache.py's default cache
        from viva_wholecell_explorer import parca_source
        a.cache = str(parca_source.DEFAULT_CACHE)
        print(f"Model: {parca_source.describe(a.cache).get('label') or a.cache} ({a.cache})", flush=True)
    if not checkout.has_build(a.cache):
        sys.exit(no_cache_message(a.cache))
    _fast_yaml()                         # before anything reads a study.yaml
    from viva_wholecell_explorer import parquet_guard
    parquet_guard.install()              # one parquet read at a time: concurrent reads crash pyarrow 25
    _quiet_warnings()

    default = Model(a.cache, index_dir=a.index_dir, flat_dir=a.flat_dir)
    index = default.index
    default.warm()
    models = Models(default)
    for spec in a.compare_with:
        if len(spec) > 2:
            sys.exit(f"--compare-with takes a checkout and, optionally, its build: got {' '.join(spec)}")
        try:
            other = checkout.resolve(Path(spec[0]).expanduser() if not spec[0].startswith("package:") else spec[0],
                                     under=a.index_dir)
        except checkout.NoCheckout as e:
            sys.exit(f"--compare-with: {e}")
        if not checkout.is_checkout(other):
            sys.exit(f"--compare-with: {other} is not a checkout of a model the Explorer reads")
        build = Path(spec[1]).expanduser() if len(spec) > 1 else checkout.default_build(other)
        if build is None or not checkout.has_build(build, path=other):
            sys.exit(f"--compare-with: no model build {'at ' + str(build) if build else 'given'} for {other}; "
                     f"pass its build after the checkout")
        print(f"Compare with: {models.add_compared(other, build)} ({other}, {build})", flush=True)
    install_store_reader(models)
    builders.INDEX_DIR = Path(a.index_dir).resolve()   # every view this Explorer builds is kept in its index folder
    # a run's model facts, from its model as every page has it: its cache's model when that is on
    # this machine, else the Explorer's own (as Handler._model_of)
    run_view_mod.MODEL_FACTS = lambda run: models.for_run(run).facts()
    from viva_wholecell_explorer.housekeeping import tidy_in_background
    tidy_in_background(a.index_dir)       # derived copies of runs that are gone; never blocks start-up
    if _supports()["parca"]:                 # the baseline is v2ecoli's code recording a cell
        baseline_mod.warm(a.cache, a.index_dir)  # what local main's code writes (~20 s, own process)
        baseline_mod.warm(a.cache, a.index_dir, checkout=True)  # and this checkout's, when it is not main
    runs = RunRegistry(dirs=[a.runs_dir], extra=a.run, models=models)
    if a.lineages_dir:
        LINEAGE_ROOTS[:] = [Path(d) for d in a.lineages_dir]
    _load_seen_lineages(Path(a.index_dir) / "seen_lineages.json")
    from viva_wholecell_explorer import integrity
    integrity.ROOT = Path(a.index_dir) / "fingerprints"   # what each run's output was when first read
    ask_routes.REFS = ask.Refs(Path(a.index_dir) / "ask" / "refs.json")   # cited answers, checkable later
    WORKSPACES[:] = [Path(w) for w in a.workspace]
    # saved comparisons of variants: in the workspace served, else beside the Explorer's own index
    comparison_routes.FOLDER = (WORKSPACES[0] / ".explorer" / "comparisons" if WORKSPACES
                                else Path(a.index_dir) / "comparisons")
    wb_runs.warm(known_workspaces())      # the workbench's run list takes a while for a big workspace
    jobs = replay_jobs.ReplayJobs(a.runs_dir, on_done=runs.refresh)
    # the cache checks take a second or two each; do them before the first page asks
    threading.Thread(target=lambda: [replay_jobs.cache_check(r.meta.get("cache_dir")) for r in list(runs.values())],
                     daemon=True).start()
    mcp.EXTRA_HOSTS.update(x for x in [*a.allow_host, a.host] if x and x not in ("0.0.0.0", "::"))
    if a.host not in mcp.LOCAL_HOSTS:
        print(f"note: listening on {a.host}: other computers that can reach it can use this Explorer, with no sign-in "
              "(read its runs, start recordings and replays). Requests must be addressed to "
              f"{', '.join(sorted(mcp.LOCAL_HOSTS | mcp.EXTRA_HOSTS))}; add the name others use with --allow-host.", flush=True)
    srv = make_server(host=a.host, port=a.port, runs=runs, models=models, jobs=jobs)
    url = f"http://{a.host}:{a.port}/"
    print(f"Whole-Cell Explorer ({checkout_mod.model_name()}): {url}  ({index.meta['n_entries']:,} entries, "
          f"sim_data {index.meta['sim_data_sha256'][:12]}; {len(runs)} recorded run(s))")
    if a.open:
        threading.Timer(0.5, webbrowser.open, (url,)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
