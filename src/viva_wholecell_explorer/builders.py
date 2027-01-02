"""Run a builder inside a model's checkout and keep what it wrote.

Everything the Explorer knows about a model -- its processes, names, regulation, where values come
from -- is built by the model's own code: ``viva_wholecell_explorer_builders`` is run with the checkout's own
Python, with only that checkout and a copy of the builders on the path, and writes one view file.
The viewer reads the file; it never imports the model.

A view is kept per (view, model build, builders, model code), so each is built once:

* the model build is ``simData.cPickle``'s hash;
* the builders are this package's copy of ``viva_wholecell_explorer_builders`` (hashed);
* the model code is the checkout's model package, hashed file by file (a dirty checkout too).

The checkout's environment is used as it is: never synced or installed into (an install can undo a
checkout's patched packages). One build at a time: a build loads the whole model (1-2 GB).
"""
from __future__ import annotations

import contextlib
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import threading
import time
from pathlib import Path

from viva_wholecell_explorer import checkout as checkout_mod

BUILD_TIMEOUT_S = 1800
#: where views are kept when a caller names no folder: the Explorer's index folder, which the server
#: sets (--index-dir); never "out/browser" under whatever folder the Explorer was started from
INDEX_DIR = "out/browser"


def index_dir(given=None) -> Path:
    """The Explorer's index folder, absolute: a builder runs inside the model checkout, where a
    relative folder would name that checkout's own out/browser (and the Explorer would never find
    what it wrote)."""
    return Path(given if given is not None else INDEX_DIR).resolve()
_JOBS_LOCK = threading.Lock()
_ONE_AT_A_TIME = threading.Lock()
_JOBS: dict = {}                # view path -> {"state": "building" | "failed", "message", "log"}
_HASHES: dict = {}              # (what, key) -> (time, digest): code hashes, kept 30 s


class BuildFailed(RuntimeError):
    def __init__(self, message, log=None, stale=False):
        super().__init__(message)
        self.log, self.stale = log, stale


def _views() -> dict:
    from viva_wholecell_explorer_builders import VIEWS        # plain data: imports no model code
    return VIEWS


def code_only(view) -> bool:
    """A view of the model's code alone (the files ParCa reads): the same for every model build."""
    from viva_wholecell_explorer_builders import CODE_ONLY
    return view in CODE_ONLY


def _source_dir() -> Path:
    return Path(importlib.util.find_spec("viva_wholecell_explorer_builders").origin).parent


def _hash_files(root: Path, *patterns) -> str:
    h = hashlib.sha256()
    for f in sorted({f for p in patterns or ("*.py",) for f in root.rglob(p)}):
        if "__pycache__" in f.parts:
            continue
        h.update(str(f.relative_to(root)).encode())
        h.update(f.read_bytes())
    return h.hexdigest()


def _memo(what, key, fn):
    now = time.monotonic()
    hit = _HASHES.get((what, key))
    if hit and now - hit[0] < 30:
        return hit[1]
    v = fn()
    _HASHES[(what, key)] = (now, v)
    return v


def builders_hash() -> str:
    """The builders' code and the data files they read beside it (ids retired from the database, map layouts ...)."""
    return _memo("builders", "", lambda: _hash_files(_source_dir(), "*.py", "*.json"))


def model_code_hash(repo) -> str:
    repo = Path(repo).resolve()
    return _memo("code", str(repo), lambda: _hash_files(repo / checkout_mod.package_of(repo)))


def _file_sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _build_hash(cache, repo) -> str:
    """The model build's identity: its build file's hash, or the hash of every file that makes it up."""
    files = checkout_mod.build_files(cache, repo)
    if len(files) == 1:
        return _file_sha256(files[0])[:16]
    h = hashlib.sha256()
    for f in files:
        h.update(f.name.encode() + b"\0" + _file_sha256(f).encode())
    return h.hexdigest()[:16]


def _opts_key(opts) -> str:
    return hashlib.sha256(json.dumps(sorted((opts or {}).items())).encode()).hexdigest()[:6] if opts else ""


def _settings_key(settings) -> str:
    return ("s" + hashlib.sha256(json.dumps(sorted((settings or {}).items())).encode()).hexdigest()[:6]
            if settings else "")


def view_path(view, cache, repo, index_dir, opts=None, settings=None) -> Path:
    schema = _views()[view][1]
    build = "code" if code_only(view) else _build_hash(cache, repo)
    key = (build + "_" + builders_hash()[:8] + "_" +
           model_code_hash(repo)[:8] + _opts_key(opts) + _settings_key(settings))
    return Path(index_dir).resolve() / "views" / f"{view}_{key}_v{schema}.json"


def staged(index_dir) -> Path:
    """A copy of the builders, alone in its folder, to put on the checkout's path (the Explorer's
    own site-packages must not be: the checkout's packages are the ones a build uses)."""
    dest = Path(index_dir).resolve() / "builders" / builders_hash()[:12]
    if not (dest / "viva_wholecell_explorer_builders" / "__init__.py").exists():
        tmp = dest.with_name(dest.name + f".tmp{os.getpid()}")
        shutil.rmtree(tmp, ignore_errors=True)
        shutil.copytree(_source_dir(), tmp / "viva_wholecell_explorer_builders",
                        ignore=shutil.ignore_patterns("__pycache__"))
        try:
            tmp.rename(dest)
        except OSError:                    # another thread staged it first
            shutil.rmtree(tmp, ignore_errors=True)
    return dest


# --- jobs: the Explorer's own code run in a model's environment ------------------------------------

def _explorer_dir() -> Path:
    return Path(importlib.util.find_spec("viva_wholecell_explorer").origin).parent


def explorer_hash() -> str:
    return _memo("explorer", "", lambda: _hash_files(_explorer_dir()) + builders_hash())


def staged_explorer(root) -> Path:
    """A copy of the Explorer (and its builders), alone in its folder, for a job that runs the
    Explorer's own code in a model's environment -- a recording, a replay -- with the model's code
    first on the path. Kept per Explorer version under ``root``."""
    dest = Path(root).resolve() / explorer_hash()[:12]
    if not (dest / "viva_wholecell_explorer" / "__init__.py").exists():
        tmp = dest.with_name(dest.name + f".tmp{os.getpid()}")
        shutil.rmtree(tmp, ignore_errors=True)
        for src in (_explorer_dir(), _source_dir()):
            shutil.copytree(src, tmp / src.name, ignore=shutil.ignore_patterns("__pycache__"))
        try:
            tmp.rename(dest)
        except OSError:
            shutil.rmtree(tmp, ignore_errors=True)
    return dest


def job_env(code_root, stage_root, base=None) -> dict:
    """The environment of a job run with a model's code: that code first on the path, then the
    staged Explorer; never the Explorer's own site-packages, nor a cache-check switch it had."""
    env = {k: v for k, v in (base if base is not None else os.environ).items()
           if k not in ("PYTHONPATH", "VIRTUAL_ENV", "PYTHONHOME")}
    env.update(PYTHONPATH=os.pathsep.join([str(Path(code_root).resolve()), str(staged_explorer(stage_root))]),
               PYTHONUNBUFFERED="1")
    # the Explorer's model checkout, so the job resolves what a run recorded the way the Explorer does
    # (it runs from the run's code folder -- a checkout of its own -- and would otherwise take that one)
    try:
        env[checkout_mod.ENV] = str(checkout_mod.default())
    except checkout_mod.NoCheckout:
        pass
    return env


def checkout_python(repo) -> "Path | None":
    """The Python a model root's code runs with: a checkout's own environment (``.venv``), or, for a model
    installed in an environment (``checkout.installed_root``), that environment's Python."""
    repo = Path(repo)
    mark = checkout_mod.installed_mark(repo)
    if mark is not None:
        py = Path(mark.get("python") or "")
        return py if py.exists() else None
    for p in (repo / ".venv" / "bin" / "python", repo / ".venv" / "Scripts" / "python.exe"):
        if p.exists():
            return p
    return None


def source_ref(repo) -> "str | None":
    """The commit source links point at: the checkout's HEAD when a remote branch holds it. None for an
    installed model (no git of its own: the folder may sit inside another repository, whose commit is not its)."""
    if checkout_mod.is_installed(repo):
        return None
    try:
        head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True,
                              text=True, timeout=30).stdout.strip()
        held = subprocess.run(["git", "-C", str(repo), "branch", "-r", "--contains", head],
                              capture_output=True, text=True, timeout=60).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None
    return head if head and held else None


def command(view, cache, repo, out, index_dir, skip_verify=False, opts=None, settings=None) -> tuple[list, dict]:
    repo = Path(repo).resolve()
    py = checkout_python(repo)
    if py is None:
        raise FileNotFoundError(f"{repo.name} has no .venv to build with" if not checkout_mod.is_installed(repo)
                                else f"the Python {repo.name} was installed for is gone")
    env = {k: v for k, v in os.environ.items()
           if k not in ("PYTHONPATH", "V2ECOLI_SKIP_CACHE_VERIFY", "VIRTUAL_ENV", "PYTHONHOME")}
    env.update(PYTHONPATH=os.pathsep.join([str(repo), str(staged(index_dir))]), PYTHONUNBUFFERED="1")
    if settings is not None:                # a run's model: the settings it ran with, and no others
        from viva_wholecell_explorer.replays import is_model_setting
        for k in [k for k in env if is_model_setting(k)]:
            del env[k]
        env.update({str(k): str(v) for k, v in settings.items()})
    if skip_verify:                         # a run's model shown although its cache is stale
        env["V2ECOLI_SKIP_CACHE_VERIFY"] = "1"
    ref = source_ref(repo)
    cmd = [str(py), "-m", "viva_wholecell_explorer_builders", view,
           "--cache", "-" if code_only(view) else str(Path(cache).resolve()),
           "--repo", str(repo), "--out", str(out)] + (["--ref", ref] if ref else ["--no-links"])
    family = checkout_mod.family_of(repo)
    if family and family != "v2ecoli":          # the builders' default family; others say which they are
        cmd += ["--family", family]
    for k, v in sorted((opts or {}).items()):
        cmd += ["--opt", f"{k}={v}"]
    return cmd, env


_EXC_LINE = re.compile(r"^(?:[A-Za-z_][\w.]*\.)?([A-Za-z_]\w*(?:Error|Exception|Exit))(?::\s*(.*))?$")


def _failure(log: str) -> dict:
    """Why a build failed, in one line: the exception's (without its module path), else the last line."""
    lines = [ln for ln in (log or "").strip().splitlines() if ln.strip()]
    msg = None
    for ln in reversed(lines):
        m = _EXC_LINE.match(ln.strip()) if not ln.startswith(" ") else None
        if m:
            msg = f"{m.group(1)}: {m.group(2)}" if m.group(2) else m.group(1)
            break
    msg = msg or (lines[-1] if lines else "the build stopped")
    return {"state": "failed", "message": msg.strip(), "log": "\n".join(lines[-40:]),
            "stale": "StaleCacheError" in (log or "")}


def _run(cmd, env, repo, path) -> "dict | None":
    """None when it wrote the view, else the failure. One at a time, except the units: read in seconds from the
    code alone, and every page needs them, so they do not wait for a model being built."""
    with contextlib.nullcontext() if cmd[3] == "units" else _ONE_AT_A_TIME:
        try:
            p = subprocess.run(cmd, env=env, cwd=str(repo), capture_output=True, text=True,
                               timeout=BUILD_TIMEOUT_S)
            ok, log = p.returncode == 0 and Path(path).exists(), p.stdout + p.stderr
        except (OSError, subprocess.SubprocessError) as e:
            ok, log = False, f"{type(e).__name__}: {e}"
    return None if ok else _failure(log)


def _read(path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def get(view, cache, repo, index_dir, skip_verify=False, opts=None, settings=None) -> dict:
    """The view, without blocking: ``{"state": "ready", "view"}``; else ``"building"`` (started now
    if it was not) or ``"failed"`` with ``message`` / ``log`` / ``stale``."""
    repo = Path(repo).resolve()
    path = view_path(view, cache, repo, index_dir, opts, settings)
    got = _read(path)
    if got is not None:
        return {"state": "ready", "view": got}
    with _JOBS_LOCK:
        job = _JOBS.get(str(path))
        if job is not None:
            return dict(job)
        try:
            cmd, env = command(view, cache, repo, path, index_dir, skip_verify, opts, settings)
        except FileNotFoundError as e:
            job = _JOBS[str(path)] = {"state": "failed", "message": str(e), "log": None, "stale": False}
            return dict(job)
        _JOBS[str(path)] = {"state": "building", "message": None}

    def go():
        failed = _run(cmd, env, repo, path)
        with _JOBS_LOCK:
            if failed is None:
                _JOBS.pop(str(path), None)
            else:
                _JOBS[str(path)] = failed

    threading.Thread(target=go, daemon=True, name=f"build-{view}-{repo.name}").start()
    return {"state": "building", "message": None}


def build_now(view, cache, repo=None, index_dir=None, skip_verify=False, opts=None, settings=None) -> dict:
    """The view, built now if it is not kept (blocks; raises BuildFailed). Waits for a build of
    the same view already under way rather than starting a second."""
    repo = Path(repo or checkout_mod.default()).resolve()
    index_dir = globals()["index_dir"](index_dir)
    path = view_path(view, cache, repo, index_dir, opts, settings)
    while True:
        got = _read(path)
        if got is not None:
            return got
        with _JOBS_LOCK:
            job = _JOBS.get(str(path))
        if not job or job.get("state") != "building":
            break
        time.sleep(0.5)
    if job and job.get("state") == "failed":
        raise BuildFailed(job["message"], job.get("log"), job.get("stale", False))
    try:
        cmd, env = command(view, cache, repo, path, index_dir, skip_verify, opts, settings)
    except FileNotFoundError as e:
        raise BuildFailed(str(e)) from None
    failed = _run(cmd, env, repo, path)
    if failed is not None:
        raise BuildFailed(failed["message"], failed["log"], failed["stale"])
    return _read(path)
