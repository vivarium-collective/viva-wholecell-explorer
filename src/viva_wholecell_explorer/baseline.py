"""What the baseline model's code actually writes: its listener columns and its processes.

A run's processes and listeners come from the code it was made with, not from its model build
(the cache): a branch can add a listener without changing the cache. The process catalog cannot
say what a run writes either: it builds a cell without an emitter, where some listeners never
fill in (``dnaA_binding``, ``likelihood``) and ``unique_molecule_counts`` stays one empty field.

So the reference is a real recording: a few seconds of the baseline model, recorded as any run
is, from which only the listener columns and process names are kept (the recording is deleted).
A 3 s recording has exactly the 203 listener columns of a 42 min one.

The baseline is the code on the local ``main`` branch -- whatever was last pulled -- not the
checkout the Explorer runs from: on a branch, the branch's own changes must not become the
reference. Main's files are extracted to a temporary folder (``git archive``; the compiled
extensions, untracked, are copied from this checkout) and recorded there with the Explorer's
model build (the cache's fingerprint is not checked: which columns a run writes comes from the
code, not the cache's numbers). Made once per main commit and model build, in the background,
with no network. Without a local main branch it falls back to this checkout, and says so.
"""
from __future__ import annotations

from viva_wholecell_explorer import checkout as checkout_mod
from viva_wholecell_explorer.checkout import lazy

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import threading
from pathlib import Path

REFERENCE_SECONDS = 3
VERSION = 3
_LOCK = threading.Lock()
_BUSY: set = set()
_FAILED: dict = {}           # reference path -> why it could not be made


REPO = lazy()                 # the model's checkout (checkout.py)


def _git(*args, timeout=20) -> bytes:
    """git's output as bytes (it is hashed, or decoded leniently: decoding in the system's encoding
    failed on a non-UTF-8 locale, a "→" in a diff)."""
    try:
        r = subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, timeout=timeout)
    except (OSError, subprocess.SubprocessError, ValueError):
        return b""
    return r.stdout if r.returncode == 0 else b""


def source(prefer_main: bool = True) -> dict:
    """Which code the reference is recorded from: the local main branch's commit, or this
    checkout when there is no local main (or ``prefer_main`` is False). {kind, commit, label, when}."""
    main = _git("rev-parse", "--verify", "--quiet", "refs/heads/main").decode("utf-8", "replace").strip() \
        if prefer_main else ""
    if main:
        # the commit's date, not "9 hours ago": the label is saved with the reference, and a
        # relative time would go stale
        when = _git("log", "-1", "--format=%cd", "--date=format:%-d %b %Y", main).decode("utf-8", "replace").strip()
        return {"kind": "main", "commit": main, "label": f"main at {main[:9]}", "when": when}
    head = _git("rev-parse", "HEAD").decode("utf-8", "replace").strip()
    if not head:                                     # not a git checkout: the installed version
        try:
            from importlib.metadata import version
            head = version("v2ecoli")
        except Exception:                            # noqa: BLE001
            head = "unknown"
    return {"kind": "checkout", "commit": head, "when": "",
            "label": "this checkout (there is no local main branch)"}


def _code_key(src: "dict | None" = None) -> str:
    """The reference's code: main's commit; for a checkout, its commit and uncommitted changes."""
    src = src or source()
    # the page's own files (static/) cannot change what a run records: editing them makes no new reference
    dirty = _git("diff", "HEAD", "--", "v2ecoli", ":!viva_wholecell_explorer/static") if src["kind"] == "checkout" else b""
    return hashlib.sha1(src["kind"].encode() + b"|" + src["commit"].encode() + b"|" + dirty).hexdigest()[:12]


def _path(cache_dir, index_dir, src: "dict | None" = None) -> Path:
    from viva_wholecell_explorer.name_index import file_sha256
    sd = file_sha256(Path(cache_dir) / "simData.cPickle")[:16]
    return Path(index_dir) / f"baseline_output_{sd}_{_code_key(src)}_v{VERSION}.json"


def run_columns(run) -> "set | None":
    """The listener columns a run's own output has; None when that cannot be read."""
    try:
        if hasattr(run, "history_schema"):
            names = run.history_schema().names
        else:
            import pyarrow.parquet as pq
            files = sorted(Path(run.meta["parquet_dir"]).glob("**/*.pq"))
            names = set().union(*[set(pq.read_schema(f).names) for f in files]) if files else set()
    except Exception:                                # noqa: BLE001
        return None
    return {c for c in names if c.startswith("listeners__")}


def run_processes(run) -> "set | None":
    """The processes that changed a run's state, from its recorder ledger; None without one."""
    writers = getattr(run, "writers", None)
    if not writers or not hasattr(run, "writer_delta"):
        return None
    return {w["path"].rsplit("/", 1)[-1] for w in writers}


def compare_runs(run, ref_run) -> dict:
    """One run against another, each described by its own code: the listener columns and processes
    each run's output shows. A side that kept only part of its columns (distilled) cannot say what
    the other lacks: that half is left empty and ``kept`` says "part"."""
    out = {}
    a, b = run_columns(run), run_columns(ref_run)
    if a is not None and b is not None:
        part_a = getattr(run, "kept", None) == "distilled"
        part_b = getattr(ref_run, "kept", None) == "distilled"
        out["listeners"] = {"new": [] if part_b else sorted(a - b), "missing": [] if part_a else sorted(b - a),
                            "kept": "part" if part_a or part_b else "all"}
    pa, pb = run_processes(run), run_processes(ref_run)
    if pa is not None and pb is not None:
        out["processes"] = {"new": sorted(pa - pb), "missing": sorted(pb - pa)}
    return out


_RECORD = """
import sys, v2ecoli
from pathlib import Path
src = Path(sys.argv[3]).resolve()
assert Path(v2ecoli.__file__).resolve().is_relative_to(src), f"recording from {v2ecoli.__file__}, not {src}"
from viva_wholecell_explorer.ledger import record_run
record_run(Path(sys.argv[1]), Path(sys.argv[2]), duration=float(sys.argv[4]), chunk=float(sys.argv[4]),
           parquet=True, log=lambda *_: None)
"""


def _extract_main(commit: str, dest: Path) -> None:
    """Main's files at ``commit`` into ``dest``, with this checkout's compiled extensions (they are
    built in place and not tracked, so an archive has none)."""
    import io
    import tarfile
    data = _git("archive", "--format=tar", commit, timeout=120)
    if not data:
        raise RuntimeError(f"git archive {commit[:9]} gave nothing")
    with tarfile.open(fileobj=io.BytesIO(data)) as tf:
        tf.extractall(dest, filter="data")
    for so in list((REPO / "v2ecoli").rglob("*.so")) + list((REPO / "v2ecoli").rglob("*.pyd")):
        target = dest / so.relative_to(REPO)
        if target.parent.is_dir() and not target.exists():
            shutil.copy2(so, target)


def build(cache_dir, index_dir, src: "dict | None" = None) -> dict:
    """Record the reference and keep what it wrote. Slow (~20 s); use load() or warm()."""
    from viva_wholecell_explorer.run_view import RunLedger
    src = src or source()
    out = _path(cache_dir, index_dir, src)
    work = Path(tempfile.mkdtemp(prefix="baseline_", dir=Path(index_dir)))
    try:
        if src["kind"] == "main":
            code = work / "src"
            code.mkdir()
            _extract_main(src["commit"], code)
        else:
            code = REPO
        from viva_wholecell_explorer import builders
        from viva_wholecell_explorer.replays import model_python
        # recorded in the model's environment: main's (or this checkout's) code first, then a copy
        # of the Explorer's recorder
        env = builders.job_env(code, Path(index_dir) / "jobs", base=dict(os.environ, V2ECOLI_SKIP_CACHE_VERIFY="1"))
        r = subprocess.run([model_python(), "-c", _RECORD, str(Path(cache_dir).resolve()), str(work / "run"),
                            str(code), str(REFERENCE_SECONDS)], cwd=str(code), env=env,
                           capture_output=True, text=True, errors="replace", timeout=900)
        if r.returncode != 0:
            tail = [x for x in (r.stderr or r.stdout).strip().splitlines() if x.strip()][-1:] or ["no output"]
            raise RuntimeError(f"recording {src['label']} failed: {tail[0][:300]}")
        run = RunLedger(work / "run")
        ref = {"version": VERSION, "cache": str(Path(cache_dir).resolve()), "seconds": REFERENCE_SECONDS,
               "source": src, "listener_columns": sorted(run_columns(run) or []),
               "processes": sorted(run_processes(run) or [])}
    finally:
        shutil.rmtree(work, ignore_errors=True)
    fd, tmp = tempfile.mkstemp(dir=out.parent, suffix=".tmp")
    with os.fdopen(fd, "w") as fh:
        json.dump(ref, fh)
    os.replace(tmp, out)
    return ref


def reference_id(cache_dir, index_dir) -> str:
    """Which reference applies now (it changes with the model build and the code)."""
    return _path(cache_dir, index_dir).name


def checkout_source() -> "dict | None":
    """This checkout's code as a second reference, when the baseline is main's and the checkout is
    something else (a branch, or uncommitted changes): what the checkout's own code writes, so a
    field it writes and main does not is told apart from one nothing writes. None when the checkout
    is the baseline already."""
    main, here = source(), source(prefer_main=False)
    if main["kind"] != "main":
        return None
    if here["commit"] == main["commit"] and not _git("diff", "HEAD", "--", "v2ecoli", ":!viva_wholecell_explorer/static"):
        return None
    return dict(here, label="this checkout")


def load(cache_dir, index_dir, src: "dict | None" = None) -> "dict | None":
    """The reference if it has been made; None while it is still being made. ``src``: another
    reference's code (checkout_source()), else the baseline's."""
    p = _path(cache_dir, index_dir, src)
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def status(cache_dir, index_dir) -> str:
    p = str(_path(cache_dir, index_dir))
    return "ready" if load(cache_dir, index_dir) is not None else "being made" if p in _BUSY else \
        f"could not be made: {_FAILED[p]}" if p in _FAILED else "not made"


def warm(cache_dir, index_dir, log=None, checkout: bool = False) -> None:
    """Make the reference in the background if it is not there yet (``checkout``: the second
    reference, from this checkout's code; nothing to make when the checkout is the baseline)."""
    src = checkout_source() if checkout else None
    if checkout and src is None:
        return
    family = checkout_mod.family_of(checkout_mod.default())
    if family != "v2ecoli":                 # the run recorder hooks v2ecoli's processes; other models later
        if log:
            log(f"[explorer] no baseline reference: recording {family or 'this model'}'s runs is not supported yet")
        return
    p = str(_path(cache_dir, index_dir, src))
    with _LOCK:
        if p in _BUSY or p in _FAILED or Path(p).exists():
            return
        _BUSY.add(p)

    def go():
        # in its own process: a simulation in a thread of the Explorer would hold up its pages
        import sys
        try:
            r = subprocess.run([sys.executable, "-c", "import sys; from viva_wholecell_explorer.baseline import build, "
                                "checkout_source; build(sys.argv[1], sys.argv[2], "
                                "checkout_source() if sys.argv[3] == '1' else None)",
                                str(cache_dir), str(index_dir), "1" if checkout else "0"],
                               capture_output=True, text=True, timeout=900,
                               env=dict(os.environ, **{checkout_mod.ENV: str(checkout_mod.default())}))
            if r.returncode != 0:
                tail = [x for x in (r.stderr or r.stdout).strip().splitlines() if x.strip()][-1:] or ["no output"]
                _FAILED[p] = tail[0][:300]
                (log or (lambda m: print(m, flush=True)))(
                    f"[explorer] could not record the baseline reference: {tail[0][:200]}")
        except (OSError, subprocess.SubprocessError) as e:
            (log or (lambda m: print(m, flush=True)))(
                f"[explorer] could not record the baseline reference: {type(e).__name__}: {e}")
        finally:
            _BUSY.discard(p)
    threading.Thread(target=go, daemon=True, name="baseline-reference").start()


def compare(run, ref: dict) -> dict:
    """{"listeners": {new, missing, kept}, "processes": {new, missing}} for one run against the
    reference. A distilled run kept only some columns by choice: nothing of it is "missing"."""
    out = {}
    cols = run_columns(run)
    if cols is not None:
        refc = set(ref.get("listener_columns") or [])
        partial = getattr(run, "kept", None) == "distilled"
        out["listeners"] = {"new": sorted(cols - refc), "missing": [] if partial else sorted(refc - cols),
                            "kept": "part" if partial else "all"}
    procs = run_processes(run)
    if procs is not None and ref.get("processes"):
        refp = set(ref["processes"])
        out["processes"] = {"new": sorted(procs - refp), "missing": sorted(refp - procs)}
    return out
