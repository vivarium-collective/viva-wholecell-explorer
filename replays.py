"""Replay a generation of a multigen lineage from the Explorer page.

``scripts/replay_generation.py`` does the work: it rebuilds the generation from
the previous generation's saved state, records it with the ledger recorder,
and checks it tick by tick against what the original run kept. This module
only starts that script as a child process, one at a time, and reports its
progress from the recorder's ``t=...s`` lines, so the page can start a replay
and open it when it is done instead of handing out a terminal command.

Saved states are dill files; loading them stays in ``scripts/`` (AGENTS.md
bans pickle/dill in the package's save-state paths) -- nothing here opens one.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "replay_generation.py"
LOG_DIR = ".replay_logs"                     # inside the runs dir; not a run (no meta.json)
_T = re.compile(r"\bt=\s*(\d+)s\b")

# model code: what a replay needs to match the original. The Explorer itself
# and the workbench card cannot change a simulation.
MODEL_PATHS = ["v2ecoli", "scripts/run_condition_multigen_parquet.py", "scripts/replay_generation.py",
               "uv.lock", ":(exclude)v2ecoli/browser", ":(exclude)v2ecoli/workbench_viewers.py"]


def _git(*args) -> "str | None":
    try:
        p = subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return p.stdout if p.returncode == 0 else None


def code_check(commit: "str | None") -> dict:
    """Does this checkout's model code match the commit that made the run?

    Compares the commit with the working tree (so uncommitted edits count),
    over MODEL_PATHS only. A difference does not mean the replay will differ
    -- the replay's own check says that -- only that it might."""
    head = (_git("rev-parse", "HEAD") or "").strip() or None
    out = {"run_commit": commit, "explorer_commit": head, "same": None, "changed": []}
    if not commit or head is None:
        return out
    if _git("cat-file", "-e", f"{commit}^{{commit}}") is None:
        out["unknown_commit"] = True
        return out
    names = _git("diff", "--name-only", commit, "--", *MODEL_PATHS)
    if names is None:
        return out
    out["changed"] = [n for n in names.splitlines() if n]
    out["same"] = not out["changed"]
    return out


def resolve_run_path(p, run_dir) -> Path:
    """A path a run's config records. Relative ones were written relative to
    wherever the runner ran -- the run's own workspace, which is not where the
    Explorer runs when the run is in another workspace. So: as given if
    absolute; else the first of the run's folder and its parents (its workspace
    among them), then the current folder, where it exists."""
    p = Path(p)
    if p.is_absolute():
        return p
    run_dir = Path(run_dir).resolve()
    bases = []
    for base in (run_dir, *run_dir.parents):
        bases.append(base)
        # stop at the run's own workspace: above it, out/cache would be someone else's
        if any((base / m).exists() for m in ("workspace.yaml", ".git", "pyproject.toml")):
            break
    for base in (*bases, Path.cwd()):
        if (base / p).exists():
            return base / p
    return p


def resolve_cache(cache_dir: "str | None", lineage=None, out_dir: "str | None" = None) -> "Path | None":
    """Where a lineage's cache is. A relative ``cache_dir`` is relative to the
    checkout the lineage was run from -- not necessarily this one (a lineage in
    another worktree, opened from its workbench, records ``out/<cache>``). Try
    that checkout first (the lineage folder minus its recorded ``out_dir``, then
    each folder above it), then this one; if none has it, return the path in the
    lineage's own checkout, so a "not on disk" message names the right place."""
    if not cache_dir:
        return None
    c = Path(cache_dir)
    if c.is_absolute():
        return c
    roots = []
    if lineage is not None:
        lin = Path(lineage).resolve()
        if out_dir and not Path(out_dir).is_absolute() and lin.as_posix().endswith(Path(out_dir).as_posix()):
            roots.append(Path(lin.as_posix()[: -len(Path(out_dir).as_posix())]))
        roots += list(lin.parents)
    roots.append(REPO)
    for r in roots:
        if (r / c / "simData.cPickle").exists():
            return (r / c).resolve()
    return (roots[0] / c).resolve()


SKIP_VERIFY = "V2ECOLI_SKIP_CACHE_VERIFY"      # core.load_cache_bundle: "for deliberate cross-version work"
_CACHE_CHECKS: dict = {}


def cache_check(cache_dir: "str | None", fresh_only=False) -> dict:
    """Does this checkout's code match what a cache was built from?

    ``verify_cache_version`` decides (the same check the model runs at load);
    when it says stale, ``fingerprint_diff`` says which files were added,
    removed or changed, so the page can label a run made from an older (or
    other) model and say how it differs. Stale is information, not a refusal:
    comparing a model before and after a change is exactly what an old cache
    is for, and a replay's tick-by-tick check against the original says
    whether it reproduced the run. Results are memoized per cache folder and
    its ``cache_version.json`` mtime."""
    if not cache_dir:
        return {"cache": None, "fresh": None}
    p = Path(cache_dir)
    p = (p if p.is_absolute() else REPO / p).resolve()
    marker = p / "cache_version.json"
    key = (str(p), marker.stat().st_mtime if marker.exists() else None)
    if key in _CACHE_CHECKS:
        return _CACHE_CHECKS[key]
    out = {"cache": str(p), "fresh": None}
    if not (p / "simData.cPickle").exists():
        return dict(out, fresh=False, reason="the cache is not on disk", missing=True)
    try:
        from v2ecoli.library.cache_version import (
            StaleCacheError, compute_cache_version, fingerprint_diff, read_cache_version, verify_cache_version)
        # no warnings.catch_warnings() here (process-wide; this runs in request and background
        # threads): the Explorer silences the cache check's advisory once (server._quiet_warnings)
        try:
            verify_cache_version(str(p))
            out["fresh"] = True
        except StaleCacheError as e:
            first = str(e).strip().splitlines()[0]
            reason = first.split(": ", 1)[-1] if ": " in first else first
            out.update(fresh=False, reason=re.sub(r"\s*\(see [^)]*\)", "", reason).rstrip(" ."))
            stored = read_cache_version(str(p))
            if stored is not None:
                current = compute_cache_version(build_params=stored.build_params,
                                                derived_from=stored.derived_from)
                d = fingerprint_diff(stored, current)
                out["differences"] = [
                    {"path": f, "change": "added since" if v.get("stored") is None
                     else "removed since" if v.get("current") is None else "changed"}
                    for f, v in sorted((d.get("files") or {}).items())]
                out["other"] = [k for k in ("context_fold_affecting", "build_params") if d.get(k)] + \
                    (["derived_from"] if d.get("derived_from_changed") else [])
    except Exception as e:                  # cannot tell; say so rather than guess
        out["reason"] = f"{type(e).__name__}: {e}"
    _CACHE_CHECKS[key] = out
    return out


from v2ecoli.browser.anomalies import division_error  # noqa: E402  (shared with the run flags)


class ReplayJobs:
    """At most one replay runs at a time (a replay is a full simulation)."""

    def __init__(self, runs_dir, on_done=None):
        self.runs_dir = Path(runs_dir)
        self.on_done = on_done
        self._lock = threading.Lock()
        self.job: "dict | None" = None

    def out_dir(self, lineage: Path, generation: int) -> Path:
        # the script's own default name, so a replay made by hand is found too
        return self.runs_dir / f"{lineage.name}_g{generation}"

    def start(self, info: dict, generation: int) -> "tuple[dict, int]":
        """``info`` is ``server.lineage_info`` for the lineage."""
        if not SCRIPT.exists():
            return {"error": f"replay script not found at {SCRIPT} (the Explorer is not running from a checkout)"}, 501
        if not info.get("is_lineage"):
            return {"error": "not a multigen run folder"}, 400
        if generation not in info.get("replayable", []):
            return {"error": f"generation {generation} cannot be replayed (no saved state before it)"}, 400
        if any(r.get("generation") == generation for r in info.get("replays", [])):
            return {"error": f"generation {generation} is already replayed"}, 409
        cc = info.get("cache_check") or cache_check(info.get("cache_dir"))
        if cc.get("missing"):
            return {"error": f"this run's cache is not on disk ({cc.get('cache')}), so the cell cannot be "
                             "rebuilt; open the generation from what the run kept instead"}, 409
        lineage = Path(info["path"])
        out = self.out_dir(lineage, generation)
        if out.exists():
            if (out / "meta.json").exists() or out.resolve().parent != self.runs_dir.resolve():
                return {"error": f"{out} already exists; remove it to replay again"}, 409
            import shutil                  # an unfinished replay (stopped, or crashed): start over
            shutil.rmtree(out)
        with self._lock:
            if self.job and self.job["state"] == "running":
                j = self.job
                return {"error": f"a replay is already running: {j['experiment_id']} generation {j['generation']}",
                        "job": self.status()}, 409
            log_dir = self.runs_dir / LOG_DIR
            log_dir.mkdir(parents=True, exist_ok=True)
            log = log_dir / f"{out.name}.log"
            expected = next((g.get("duration_min") for g in info.get("gens", []) if g.get("gen") == generation), None)
            wall = next((g.get("wall_seconds") for g in info.get("gens", []) if g.get("gen") == generation), None)
            fh = open(log, "w")
            cache = cc.get("cache")
            proc = subprocess.Popen(
                [sys.executable, str(SCRIPT), "--run", str(lineage), "--generation", str(generation),
                 "--out", str(out)] + (["--cache-dir", str(cache)] if cache else []),
                cwd=REPO, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, start_new_session=True,
                # unbuffered, or the recorder's t=...s lines reach the log only at exit
                # a stale cache: load it anyway (the model's own switch for
                # cross-version work); the difference is recorded in the replay
                env={**os.environ, "PYTHONUNBUFFERED": "1", **({SKIP_VERIFY: "1"} if cc.get("fresh") is False else {})})
            fh.close()
            self.job = {"state": "running", "lineage": str(lineage), "experiment_id": info.get("experiment_id"),
                        "generation": generation, "name": out.name, "log": str(log), "pid": proc.pid,
                        "started": time.time(), "expected_s": expected * 60 if expected else None,
                        "original_wall_s": wall, "cache_check": cc}
            threading.Thread(target=self._wait, args=(proc, self.job), daemon=True).start()
        return {"job": self.status()}, 202

    def _wait(self, proc, job):
        rc = proc.wait()
        with self._lock:
            job["returncode"] = rc
            job["ended"] = time.time()
            meta_path = Path(self.runs_dir) / job["name"] / "meta.json"
            done = meta_path.exists() and rc == 0
            if done:                       # record what the cache was, next to the replay's own check
                try:
                    from v2ecoli.browser.ledger import _atomic_write_json
                    meta = json.loads(meta_path.read_text())
                    meta.setdefault("replay", {})["cache_check"] = job.get("cache_check")
                    try:
                        err = division_error(Path(job["log"]).read_text(errors="replace"))
                    except OSError:
                        err = None
                    if err:
                        meta["replay"]["division_error"] = err
                    _atomic_write_json(meta_path, meta)
                except (OSError, ValueError):
                    pass
            job["state"] = "done" if done else "failed"
        if self.on_done:
            try:
                self.on_done()
            except Exception:
                pass

    def status(self) -> dict:
        j = self.job
        if j is None:
            return {"state": "idle"}
        out = {k: j[k] for k in ("state", "lineage", "experiment_id", "generation", "name",
                                 "expected_s", "original_wall_s", "returncode") if k in j}
        out["elapsed_s"] = round((j.get("ended") or time.time()) - j["started"], 1)
        try:
            text = Path(j["log"]).read_text(errors="replace")
        except OSError:
            text = ""
        ts = _T.findall(text)
        out["sim_s"] = int(ts[-1]) if ts else 0
        out["division_error"] = division_error(text)
        if j["state"] == "running":
            # the recorder logs t=...s per chunk; after the cell divides the script
            # compares the replay with the original and prints that, then exits
            near_end = out["expected_s"] and out["sim_s"] >= out["expected_s"] - 90
            out["phase"] = ("checking against the original" if near_end
                            else "simulating" if ts else "building the cell")
        if j["state"] == "failed":
            out["log_tail"] = "\n".join(text.strip().splitlines()[-15:])
            out["log"] = j["log"]
        if j["state"] == "done":
            try:
                meta = json.loads((self.runs_dir / j["name"] / "meta.json").read_text())
                out["check"] = (meta.get("replay") or {}).get("check")
            except (OSError, ValueError):
                pass
        return out
