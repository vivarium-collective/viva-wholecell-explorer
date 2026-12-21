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

from viva_wholecell_explorer.checkout import lazy

import json
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

from viva_wholecell_explorer.integrity import check_parquet

REPO = lazy()                 # the model's checkout (checkout.py)
REPLAY_MODULE = "viva_wholecell_explorer.replay_generation"   # run in the model's environment (builders.job_env)


def model_python(repo=None) -> str:
    """The Python of the model checkout (``repo``, default the model checkout): jobs that run the
    model -- a recording, a replay -- run with it, never with the viewer's."""
    from viva_wholecell_explorer import builders
    repo = Path(repo).resolve() if repo else REPO.resolve()
    py = builders.checkout_python(repo)
    if py is None:
        raise FileNotFoundError(f"{repo.name} has no .venv to run the model with")
    return str(py)


def code_for(cache) -> Path:
    """The code a model build is run with: the checkout it lies in when it is current there,
    else the model checkout (as the views are built: Model.code)."""
    try:
        own = own_code_check(Path(cache))
    except CannotTell:                      # its own checkout could not check it: the model checkout's code
        own = None
    return Path(own["checkout"]) if own and own.get("current") else REPO.resolve()
LOG_DIR = ".replay_logs"                     # inside the runs dir; not a run (no meta.json)
_T = re.compile(r"\bt=\s*(\d+)s\b")

# model code: what a replay needs to match the original. The Explorer itself
# and the workbench card cannot change a simulation.
MODEL_PATHS = ["v2ecoli", "scripts/run_condition_multigen_parquet.py", "scripts/replay_generation.py",
               "uv.lock", ":(exclude)viva_wholecell_explorer", ":(exclude)v2ecoli/workbench_viewers.py"]


def _git(*args) -> "str | None":
    try:
        # git writes UTF-8 (a diff of code with an em dash in it); the workbench's worker may run with an
        # ASCII locale, so decode explicitly rather than by locale
        p = subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=20)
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


# --------------------------------------------------------------------------- #
# a replay against its original (scripts/replay_generation.py's check, and the
# Explorer's chart of where they differ)
# --------------------------------------------------------------------------- #

def _scalar_columns(schema):
    import pyarrow as pa
    return {f.name for f in schema if f.name.startswith("listeners__")
            and (pa.types.is_floating(f.type) or pa.types.is_integer(f.type))}


def _read(files, cols):
    """Read just ``cols`` from parquet files whose batch schemas may differ."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    parts = []
    for f in files:
        have = set(pq.read_schema(f).names)
        parts.append(pq.read_table(f, columns=[c for c in cols if c in have]))
    return pa.concat_tables(parts, promote_options="permissive")


def _original_table(run_dir: Path, cfg: dict, generation: int, agent: str, cols=None):
    import numpy as np
    import pyarrow as pa
    import pyarrow.parquet as pq
    hist = check_parquet(run_dir, sorted(Path(run_dir).glob(f"**/history/**/generation={generation}/agent_id={agent}/*.pq")))
    if hist:
        cols = cols or ["global_time"] + sorted(_scalar_columns(pq.read_schema(hist[0])))
        return _read(hist, cols), "full history"
    dist = Path(run_dir) / "distilled.pq"
    if dist.exists():
        t = pq.read_table(check_parquet(run_dir, [dist])[0])
        g = np.asarray(t["generation"].to_numpy())
        a = np.asarray(t["agent_id"].to_pylist(), dtype=object)
        keep = np.flatnonzero((g == generation) & (a == agent))
        return t.take(pa.array(keep)), "distilled.pq"
    return None, None


def replay_vs_original(replay_dir, meta: dict, columns) -> dict:
    """Recorded values of ``columns`` in a replay and in its original, each at its
    own recorded times -- nothing aligned, filled or resampled (browser/AGENTS.md)."""
    import numpy as np
    rp = meta.get("replay") or {}
    gen, src = rp.get("generation"), rp.get("source_run")
    if gen is None or not src:
        return {"error": "not a replay"}
    agent = "0" * int(gen)
    cols = [c for c in columns if isinstance(c, str) and c.startswith("listeners__")]
    orig, kind = _original_table(Path(src), {}, int(gen), agent, ["global_time", *cols] if cols else None)
    files = check_parquet(Path(replay_dir) / "parquet",
                          sorted(Path(replay_dir).glob(f"parquet/**/history/**/generation={gen}/agent_id={agent}/*.pq")))
    if orig is None or not files:
        return {"error": "the original or the replay has no time-series output for this generation"}
    rep = _read(files, ["global_time", *cols])

    def series(tab, c):
        if c not in tab.column_names:
            return None
        tt = tab["global_time"].to_numpy().astype(float)
        o = np.argsort(tt)
        v = tab[c].to_numpy(zero_copy_only=False).astype(float)[o]
        return {"t": tt[o].tolist(), "v": [None if not np.isfinite(x) else float(x) for x in v]}
    return {"against": kind, "columns": [{"column": c, "original": series(orig, c), "replay": series(rep, c)}
                                         for c in cols]}


def code_fingerprint(repo=None) -> "str | None":
    """The code an Explorer serving this model would run now: the model checkout's (``repo``,
    default the model checkout: HEAD plus any uncommitted edits under v2ecoli/ and scripts/) and the
    Explorer's own (its package, hashed). Taken when an Explorer starts and compared later, it tells
    a launcher the Explorer runs older code -- after a pull, a branch switch, an edit, or an upgrade
    of the Explorer."""
    import hashlib
    from viva_wholecell_explorer import builders
    root = Path(repo).resolve() if repo else REPO.resolve()
    head = (_git_at(root, "rev-parse", "HEAD") or "").strip()
    diff = _git_at(root, "diff", "HEAD", "--", "v2ecoli", "scripts")
    if not head or diff is None:
        return None
    return hashlib.sha256((head + "\n" + diff + "\n" + builders.explorer_hash()).encode()).hexdigest()[:16]


# --------------------------------------------------------------------------- #
# exact replays: the run's own code, packages, cache and settings, checked first
# --------------------------------------------------------------------------- #

#: settings the model reads from the environment, as run_provenance.model_env records them: any
#: name the simulation code reads, or with a model prefix; never a secret. A replay sets exactly
#: the run's and drops any other the Explorer's own environment carries -- except infrastructure
#: (where output goes, how the machine runs), which it neither sets nor drops.
# Loaded from this Explorer's own file, not imported: an exact replay imports ``v2ecoli`` from the
# run's code, whose run_provenance may predate these helpers.
def _own_module(rel: str, name: str):
    """The model checkout's file ``rel``, loaded as a module (by path: standard library only). Kept per
    file, and only once it loaded: a checkout without it, or a failed load, leaves nothing behind."""
    import hashlib
    import importlib.util
    path = Path(REPO / rel).resolve()
    key = f"{name}_{hashlib.sha256(str(path).encode()).hexdigest()[:10]}"
    mod = _LOADED.get(key)
    if mod is not None:
        return mod
    # the server answers on many threads: one loads the file, the others wait for it. A module is
    # in sys.modules while it loads (dataclasses look it up), so that is no sign it has loaded
    with _LOAD_LOCK:
        mod = _LOADED.get(key)
        if mod is not None:
            return mod
        spec = importlib.util.spec_from_file_location(key, path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[key] = mod
        try:
            spec.loader.exec_module(mod)
        except BaseException:
            sys.modules.pop(key, None)
            raise
        _LOADED[key] = mod
        return mod


_LOADED: dict = {}                          # fully loaded model-checkout modules, by key
_LOAD_LOCK = threading.RLock()


def _rp():
    """The model checkout's run-provenance rules (standard library only), loaded on first use."""
    return _own_module("v2ecoli/library/run_provenance.py", "_explorer_run_provenance")


def env_names_in(*a, **k):
    return _rp().env_names_in(*a, **k)


def env_names_read(*a, **k):
    return _rp().env_names_read(*a, **k)


def is_infra_env(name) -> bool:
    return _rp().is_infra_env(name)


def is_secret_env(name) -> bool:
    return _rp().is_secret_env(name)
CODE_DIR = ".replay_code"            # inside the runs dir: one worktree per run code (not a run)
STAGE_DIR = ".explorer_code"         # inside the runs dir: the Explorer copy jobs run (builders.staged_explorer)


def is_model_setting(name: str, read=()) -> bool:
    """A simulation setting: read by the simulation code (``read``) or with a model prefix, and
    neither a secret nor infrastructure."""
    return ((name in read or name.startswith(_rp().MODEL_ENV_PREFIXES))
            and not is_secret_env(name) and not is_infra_env(name))


def is_replayable_setting(name: str) -> bool:
    """A recorded setting a replay sets again: anything the run recorded, less infrastructure."""
    return not is_secret_env(name) and not is_infra_env(name)


def run_config_of(lineage) -> dict:
    """The run_config a multigen runner wrote into its *_summary.json ({} if none)."""
    summ = next(Path(lineage).glob("*_summary.json"), None)
    try:
        return (json.loads(summ.read_text(encoding="utf-8")).get("run_config") or {}) if summ else {}
    except (OSError, ValueError):
        return {}


def _git_at(path, *args) -> "str | None":
    try:
        # UTF-8 whatever the locale (the workbench's worker may run with an ASCII one), as _git
        p = subprocess.run(["git", "-C", str(path), *args], capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return p.stdout if p.returncode == 0 else None


def _diff_sha(path) -> "str | None":
    """sha256 of ``git diff HEAD`` in ``path``, computed as run_provenance.code_provenance does."""
    import hashlib
    d = _git_at(path, "diff", "HEAD")
    if d is None:
        return None
    d = d.strip()
    return hashlib.sha256(d.encode()).hexdigest() if d else None


def _untracked(path) -> int:
    out = _git_at(path, "ls-files", "--others", "--exclude-standard") or ""
    return len([x for x in out.splitlines() if x])


def _worktrees() -> list:
    """(path, HEAD commit) of every worktree of this repository."""
    out, cur, res = _git("worktree", "list", "--porcelain") or "", None, []
    for line in out.splitlines():
        if line.startswith("worktree "):
            cur = line.split(" ", 1)[1]
        elif line.startswith("HEAD ") and cur:
            res.append((cur, line.split(" ", 1)[1]))
    return res


from viva_wholecell_explorer.launch import (check_recipe, infer_runner, launch_recipe,  # noqa: E402,F401
                                   runner_command, runner_options)


def _scripts_at(commit: str) -> dict:
    """Scripts at ``commit`` that write a ``*_summary.json`` (the candidates to be a run's runner)."""
    out = {}
    for line in (_git("grep", "-l", "_summary.json", commit, "--", "scripts") or "").splitlines():
        path = line.split(":", 1)[-1]
        if path.endswith(".py"):
            src = _git("show", f"{commit}:{path}")
            if src:
                out[path] = src
    return out


def _scripts_in(root) -> dict:
    out = {}
    for f in sorted((Path(root) / "scripts").glob("*.py")):
        try:
            src = f.read_text(errors="replace", encoding="utf-8")
        except OSError:
            continue
        if "_summary.json" in src:
            out[f"scripts/{f.name}"] = src
    return out


def launch_of(lineage, cfg: dict, *, commit: "str | None" = None, root=None) -> dict:
    """How a run was launched, for replaying it with the code at ``commit`` (or in folder
    ``root``): ``{script, options, recipe, problems, candidates}`` or ``{"error": str}``. The
    study's recipe (canonical_runs) when there is one, checked against the run's record; else
    the runner identified from the run's ``run_config`` (launch.infer_runner)."""
    def source(path):
        if commit:
            return _git("show", f"{commit}:{path}")
        f = Path(root) / path
        return f.read_text(errors="replace", encoding="utf-8") if f.is_file() else None
    recipe = launch_recipe(lineage, cfg.get("experiment_id") or Path(lineage).name)
    if recipe and "ambiguous" in recipe:
        return {"error": "several studies' launch recipes name this run, differently: " + "; ".join(recipe["ambiguous"])}
    if recipe:
        script, cands = recipe["script"], []
    else:
        script, cands = infer_runner(cfg, _scripts_at(commit) if commit else _scripts_in(root))
        if script is None:
            return {"error": ("no script in the run's code writes a run like it" if not cands else
                              "several scripts could have made it (" + ", ".join(cands) + ") and nothing says which"),
                    "candidates": cands}
    src = source(script)
    if src is None:
        return {"error": f"the run's code has no {script}"}
    options = runner_options(src)
    rid = cfg.get("run_identity") or {}
    problems = check_recipe(recipe, options, cfg, rid.get("env"), lineage) if recipe else []
    return {"script": script, "options": options, "recipe": recipe, "problems": problems, "candidates": cands}


def settings_read_at(commit: str) -> list:
    """The settings the simulation code at ``commit`` reads from the environment
    (run_provenance.MODEL_CODE, scanned as model_env scans it), so a run that recorded none can
    be judged. Secrets and infrastructure are left out."""
    out = _git("grep", "-h", "-E", r"environ|getenv|ENV[A-Z0-9_]*\s*=", commit, "--", *_rp().MODEL_CODE) or ""
    return sorted(n for n in env_names_in(out) if is_model_setting(n, read=(n,)))


def workbench_record(wrun: "dict | None") -> "dict | None":
    """The workbench's own record of a run it launched (a study baseline/variant or a composite
    run): its runs.db row's manifest -- composite spec, full parameters, steps, emit paths,
    runtime (max generations), code commit. None for a run the workbench only registered (a
    script run: origin "bespoke"), or with no manifest."""
    import sqlite3
    if not wrun or not wrun.get("workspace") or not wrun.get("study"):
        return None
    from viva_wholecell_explorer import workbench_runs as wb
    sd = next((d for d in wb.study_dirs(Path(wrun["workspace"])) if d.name == wrun["study"]), None)
    db = sd / "runs.db" if sd else None
    if not db or not db.exists():
        return None
    try:
        con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
        try:
            row = con.execute("SELECT manifest_json, status FROM runs_meta WHERE run_id = ?", (wrun["run_id"],)).fetchone()
        finally:
            con.close()
    except sqlite3.Error:
        return None
    try:
        man = json.loads(row[0]) if row and row[0] else None
    except ValueError:
        man = None
    if not man or man.get("origin") not in ("study", "composite") or not man.get("spec_id"):
        return None
    return {"db": str(db), "run_id": wrun["run_id"], "workspace": wrun["workspace"], "study": wrun["study"],
            "status": row[1], "manifest": man, "store": wrun.get("out")}


WORKFLOW_RECORD = "workflow_config.json"     # v2ecoli.workflow.run.record_launch


def workflow_record(lineage) -> "dict | None":
    """A v2ecoli-workflow sweep's record of how it was launched, for one of its lineages
    (``.../history/experiment_id=E/variant=V/lineage_seed=S``): the sweep folder holding its
    summary.json, run_identity.json and launch record (workflow_config.json: the resolved
    config, command and uncommitted code), and which branch this lineage is. None if the
    lineage is not a workflow sweep's; ``record`` None for a sweep made before sweeps recorded
    their launch (sweep.pbg keeps no process configs, so nothing else holds a branch's)."""
    d = Path(lineage).resolve()
    parts = dict(x.split("=", 1) for x in d.parts if "=" in x)
    if not {"variant", "lineage_seed"} <= set(parts):
        return None
    root = next((b for b in list(d.parents)[:8] if (b / WORKFLOW_RECORD).exists()
                 or ((b / "summary.json").exists() and (b / "run_identity.json").exists())), None)
    if root is None:
        return None
    rec = rid = None
    try:
        rec = json.loads((root / WORKFLOW_RECORD).read_text(encoding="utf-8")) if (root / WORKFLOW_RECORD).exists() else None
    except ValueError:
        rec = None
    try:
        rid = json.loads((root / "run_identity.json").read_text(encoding="utf-8")) if (root / "run_identity.json").exists() else {}
    except ValueError:
        rid = {}
    try:
        variant, seed = int(parts["variant"]), int(parts["lineage_seed"])
    except ValueError:
        return None
    return {"root": str(root), "record": rec, "run_identity": rid or {}, "variant": variant, "seed": seed,
            "experiment_id": parts.get("experiment_id"), "branch_key": f"variant={variant}/seed={seed}"}


def _workflow_branch(config: dict, variant: int, seed: int) -> "dict | None":
    """The branch (variant, seed) of a sweep config, as the model's workflow code expands it
    (a builder, ``workflow_branch``)."""
    from viva_wholecell_explorer import builders
    try:
        return builders.build_now("workflow_branch", None, REPO.resolve(), None, opts={
            "config": json.dumps(config, sort_keys=True, default=str), "variant": str(variant),
            "seed": str(seed)}).get("branch")
    except Exception:                       # noqa: BLE001 -- a config this code can't expand
        return None


def _generator_default(commit: str, spec_id: str, arg: str):
    """A composite generator's default for ``arg``, read from its source at ``commit``
    (``v2ecoli.composites.ecoli_baseline.ecoli_baseline`` -> that module's function)."""
    import ast
    mod, _, fn = spec_id.rpartition(".")
    src = _git("show", f"{commit}:{mod.replace('.', '/')}.py") if commit else None
    if not src:
        return None
    def registered_as(node):          # @composite_generator(name="...") names it, else the function does
        for d in node.decorator_list:
            if isinstance(d, ast.Call) and getattr(d.func, "id", getattr(d.func, "attr", None)) == "composite_generator":
                for k in d.keywords:
                    if k.arg == "name" and isinstance(k.value, ast.Constant):
                        return k.value.value
        return node.name
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.FunctionDef) and registered_as(node) == fn:
            a = node.args
            pos = a.args[len(a.args) - len(a.defaults):]
            for name, d in [*zip([x.arg for x in pos], a.defaults),
                            *[(x.arg, d) for x, d in zip(a.kwonlyargs, a.kw_defaults) if d is not None]]:
                if name == arg and isinstance(d, ast.Constant):
                    return d.value
    return None


def vecoli_record(lineage) -> "dict | None":
    """A vEcoli lineage (its run's Nextflow tasks ran vEcoli's runner): the run's folder, the vEcoli
    checkout it lies in, its model build, and the command each generation was given. None otherwise."""
    from viva_wholecell_explorer import checkout as checkout_mod
    from viva_wholecell_explorer import ledger_vecoli as lv
    from viva_wholecell_explorer.lineages import lineage_meta
    lineage = Path(lineage).resolve()
    root = lv.run_root(lineage)
    if not (root / "nextflow").is_dir():
        return None
    try:
        if not lv._commands(root):
            return None
    except OSError:
        return None
    repo = checkout_mod.find(root)
    meta = lineage_meta(lineage) or {}
    gens = {}
    for g in meta.get("gens") or []:
        try:
            gens[g["gen"]] = lv.generation_command(lineage, g["gen"], g.get("agent_id"))
        except (LookupError, StopIteration):
            continue
    return {"root": str(root), "repo": str(repo) if repo else None,
            "family": checkout_mod.family_of(repo) if repo else None,
            "cache": str(root / "parca" / "kb"), "gens": gens}


def vecoli_plan(info: dict, generation: int) -> dict:
    """Can generation ``generation`` of a vEcoli lineage be replayed with the command its run gave it?
    Its command found, its starting state and model build on disk, a vEcoli checkout to run it."""
    rec = vecoli_record(info["path"]) or {}
    opts = (rec.get("gens") or {}).get(generation)
    checks = []

    def check(label, ok, detail, unverified=False):
        checks.append({"label": label, "state": "ok" if ok else ("unverified" if unverified else "blocked"),
                       "detail": detail})
    check("Command", opts is not None,
          (f"The run's own command for generation {generation} (seed {opts.get('seed')}, agent "
           f"{opts.get('agent_id')}, from its Nextflow task), re-executed with the model's own runner."
           if opts else f"No Nextflow task of this run ran generation {generation}."))
    if opts:
        start = opts.get("initial_state_file")
        check("Starting state", start is None or Path(start).exists(),
              "Initial state of the run (a new cell, as the run began)." if start is None else
              (f"{Path(start).name} (daughter cell saved at the previous division), on disk." if Path(start).exists()
               else f"{start} is not on disk."))
        sd = opts.get("sim_data_path")
        check("Model build", bool(sd) and Path(sd).exists(),
              f"{Path(sd).name if sd else 'sim_data'}{' , on disk' if sd and Path(sd).exists() else ' is not on disk'}.".replace(" ,", ","))
    repo = rec.get("repo")
    check("Code", False,                       # the run did not record its commit: unverified at best
          (f"The model checkout the run lies in ({Path(repo).name}), as it is now: the run did not "
           "record its commit, so the time-step-by-time-step check says whether this is the same code."
           if repo else "The run is not inside a model checkout to run it with."),
          unverified=bool(repo) and rec.get("family") == "vecoli")
    exact = all(c["state"] != "blocked" for c in checks)
    return {"exact": exact, "checks": checks,
            "how": {"runner": "vEcoli ecoli_master_sim.py", "repo": repo,
                    "python": str(Path(repo) / ".venv" / "bin" / "python") if repo else None}}


def exact_plan(info: dict, generation: int, workbench: "dict | None" = None,
               workflow: "dict | None" = None) -> dict:
    """Can generation ``generation`` be replayed exactly -- the same code, packages, cache,
    settings, medium and starting state as the run? Each check is ok, unverified (the replay
    can run, says so, and its tick-by-tick check decides) or blocked (it would not be the same
    simulation, so it does not start). Also says how: which code folder, which environment.
    ``workbench``: the workbench's record of a run it launched (workbench_record)."""
    lineage = Path(info["path"])
    if info.get("vecoli"):
        return vecoli_plan(info, generation)
    if workbench:
        man = workbench["manifest"]
        params = man.get("params") or {}
        sha = (man.get("code_version") or {}).get("git_sha") or (man.get("env") or {}).get("workspace_commit")
        cd = params.get("cache_dir") or _generator_default(sha, man["spec_id"], "cache_dir")
        # the workbench records the commit but not uncommitted changes, the cache, or the settings
        cfg = {"run_identity": {"code": {"commit": sha, "dirty": None}}, "cache_dir": cd,
               "cache_from": "params" if params.get("cache_dir") else "default" if cd else None,
               "cache_fingerprint": (man.get("env") or {}).get("cache_fingerprint")}
        lineage_ws = Path(workbench["workspace"])
    elif workflow:
        rc = (workflow.get("record") or {}).get("config") or {}
        cfg = {"run_identity": workflow.get("run_identity") or {},
               "code_snapshot": (workflow.get("record") or {}).get("code_snapshot") or {},
               "cache_dir": rc.get("cache_dir", "out/cache") if workflow.get("record") else None}
    else:
        cfg = run_config_of(lineage)
    rid = cfg.get("run_identity") or {}
    code = rid.get("code") or {}
    checks, how = [], {}
    snap_base = Path(workflow["root"]) if workflow else lineage     # where the saved code lies

    def add(key, label, state, detail, names=None):
        # ``names``: the settings a check is about, listed on hover rather than in its sentence
        checks.append({"key": key, "label": label, "state": state, "detail": detail,
                       **({"names": sorted(names)} if names else {})})

    # --- the code ----------------------------------------------------------
    commit = code.get("commit")
    snap = cfg.get("code_snapshot") or {}
    if not commit:
        add("code", "Code", "blocked", "Not reproducible: the run recorded no commit.")
    elif _git("cat-file", "-e", f"{commit}^{{commit}}") is None:
        add("code", "Code", "blocked", f"The run's commit {commit[:9]} is not in this repository.")
    elif code.get("dirty") is None and workbench:
        add("code", "Code", "unverified", f"Commit {commit[:9]}. The workbench records the commit but not whether "
            "the code had uncommitted changes; the replay uses the commit as it is.")
        how["code"] = {"commit": commit}
    elif not code.get("dirty") and not code.get("untracked"):
        add("code", "Code", "ok", f"Commit {commit[:9]}, with no uncommitted changes.")
        how["code"] = {"commit": commit}
    elif snap and all((snap_base / snap[k]).exists() for k in ("diff", "untracked") if snap.get(k)):
        # the runner saved its uncommitted code (run_provenance.snapshot_code)
        import hashlib
        bad = snap.get("diff") and snap.get("diff_sha256") and \
            hashlib.sha256((snap_base / snap["diff"]).read_bytes()).hexdigest() != snap["diff_sha256"]
        code_skipped = [n for n in snap.get("untracked_skipped") or [] if n.startswith(("v2ecoli/", "scripts/"))]
        if bad:
            add("code", "Code", "blocked", "The run's saved uncommitted changes don't match the hash saved with them.")
        elif code_skipped:
            add("code", "Code", "blocked", f"The run had untracked code files too large to save ({', '.join(code_skipped[:3])}), "
                "so its exact code can't be rebuilt.")
        else:
            add("code", "Code", "ok", f"Commit {commit[:9]} plus the uncommitted changes the run saved"
                + (f" and its {snap.get('untracked_files')} untracked files" if snap.get("untracked") else "") + ".")
            how["code"] = {"commit": commit, "diff": str(snap_base / snap["diff"]) if snap.get("diff") else None,
                           "untracked": str(snap_base / snap["untracked"]) if snap.get("untracked") else None,
                           "tag": (snap.get("diff_sha256") or "")[:8] or Path(lineage).name}
    else:
        # made with uncommitted changes that were not saved: only a worktree that still has
        # exactly those changes (same commit, same diff hash, same untracked count) will do
        match = next((p for p, head in _worktrees() if head == commit
                      and _diff_sha(p) == code.get("diff_sha256") and _untracked(p) == (code.get("untracked") or 0)), None)
        if match:
            add("code", "Code", "ok", f"Commit {commit[:9]} with uncommitted changes: the worktree {Path(match).name} "
                f"has the same changes (its diff hashes to the run's) and the same {code.get('untracked') or 0} untracked files.")
            how["code"] = {"commit": commit, "worktree": match}
        else:
            what = " and ".join(x for x in (["uncommitted changes"] if code.get("dirty") else [])
                                + ([f"{code.get('untracked')} untracked files"] if code.get("untracked") else []))
            add("code", "Code", "blocked", f"Not reproducible: the run was made at {commit[:9]} with {what}, which were not saved, and no "
                "worktree has the same changes now.")

    # --- packages ----------------------------------------------------------
    if commit and "code" in how:
        then = _git("show", f"{commit}:uv.lock")
        now = (REPO / "uv.lock").read_text(encoding="utf-8") if (REPO / "uv.lock").exists() else None
        # the environment the run ran in: its own checkout's, when that is on this machine with the
        # same uv.lock as the run's commit (its packages, including any patched in place there)
        own = checkout_of(lineage)
        if own is None and cfg.get("cache_dir"):     # output outside its checkout: where its cache is
            rc = resolve_cache(cfg["cache_dir"], lineage, cfg.get("out_dir"))
            own = checkout_of(rc) if rc is not None and Path(rc).exists() else None
        own_py = None
        if own is not None and own.resolve() != REPO.resolve() and then is not None:
            lock = own / "uv.lock"
            if lock.exists() and lock.read_text(encoding="utf-8") == then:
                from viva_wholecell_explorer import builders
                own_py = builders.checkout_python(own)
        if own_py is not None:
            add("packages", "Packages", "ok", f"The run's own checkout ({own.name}) has the same uv.lock as its commit, "
                "so the environment it ran in is used.")
            how["venv"], how["python"] = None, str(own_py)
        elif then is not None and now is not None and then == now:
            add("packages", "Packages", "ok", "The run's commit has the same uv.lock as this Explorer, so its environment is used.")
            how["venv"] = None
        elif then is None:
            add("packages", "Packages", "unverified", "The run's commit has no uv.lock; this Explorer's environment is used.")
            how["venv"] = None
        else:
            import shutil as _sh
            if _sh.which("uv"):
                add("packages", "Packages", "ok", "The run's commit has a different uv.lock: the replay builds an environment "
                    "from it (uv sync; a few minutes the first time).")
                how["venv"] = "build"
            else:
                add("packages", "Packages", "blocked", "The run's commit has a different uv.lock and uv isn't installed to build it.")

    # --- the cache ---------------------------------------------------------
    if workflow:
        cache = resolve_run_path(cfg["cache_dir"], Path(workflow["root"])) if cfg.get("cache_dir") else None
    elif workbench:      # the workbench runs a composite from its workspace root
        cache = (Path(cfg["cache_dir"]) if Path(cfg["cache_dir"]).is_absolute() else lineage_ws / cfg["cache_dir"]) \
            if cfg.get("cache_dir") else None
    else:
        cache = resolve_cache(cfg.get("cache_dir"), lineage, cfg.get("out_dir")) if cfg.get("cache_dir") else None
    if cache is None or not (Path(cache) / "simData.cPickle").exists():
        add("cache", "Cache", "blocked", f"Missing: the run's cache{f' ({cache})' if cache else ''} is not on disk.")
    else:
        rec = cfg.get("cache_fingerprint") or ((cfg.get("cache_fingerprint_detail") or {}).get("fingerprint"))
        import hashlib
        f = Path(cache) / "sim_data_cache.dill"
        now_fp = hashlib.sha256(f"{f.stat().st_size}:{f.stat().st_mtime_ns}".encode()).hexdigest()[:16] if f.exists() else None
        if rec and now_fp and rec != now_fp:
            add("cache", "Cache", "blocked", f"{Path(cache).name}: model file modified since the run (size or modification time "
                "differs from the run's record); it may not be the model the run used.")
        elif rec:
            add("cache", "Cache", "ok", f"{Path(cache).name}, unchanged since the run.")
        elif workbench and cfg.get("cache_from") == "default":
            add("cache", "Cache", "unverified", f"{Path(cache).name}: the workbench didn't record a cache; this is the "
                "composite's default at the run's commit, and nothing records whether it has changed since.")
        else:
            add("cache", "Cache", "unverified", f"{Path(cache).name}: the run didn't record a fingerprint to compare.")
        how["cache"] = str(cache)

    # --- settings from the environment ---------------------------------------
    env = rid.get("env")
    if isinstance(env, dict):
        mine = {k: v for k, v in env.items() if is_replayable_setting(k)}
        add("settings", "Model settings", "ok", f"The run's {len(mine)} recorded model setting{' is' if len(mine) == 1 else 's are'} set again; "
            "any other the Explorer's environment carries is dropped." if mine else
            "The run recorded its model settings: none were set, so the code defaults apply.", names=mine)
    elif (rcp := launch_recipe(lineage, cfg.get("experiment_id") or lineage.name)) and "ambiguous" not in rcp:
        mine = {k: v for k, v in rcp["env"].items() if is_replayable_setting(k)}
        add("settings", "Model settings", "ok", f"The run didn't record its settings; the study's launch recipe sets "
            f"{len(mine)}, and the replay sets the same; any other the Explorer's environment carries is dropped."
            if mine else "The run didn't record its settings; the study's launch recipe sets none, so the code "
            "defaults apply.", names=mine)
    elif commit and "code" in how:
        reads = settings_read_at(commit)
        if not reads:
            add("settings", "Model settings", "ok", "The run's code reads no model settings from the environment.")
        else:
            add("settings", "Model settings", "unverified", f"The run's code reads {len(reads)} settings from the "
                "environment, and the run didn't record which were set. The replay assumes none were (the code "
                "defaults), and drops any the Explorer carries.", names=reads)

    if workflow:
        rec = workflow.get("record")
        br = _workflow_branch(rec["config"], workflow["variant"], workflow["seed"]) if rec else None
        if not rec:
            add("runner", "Launch", "blocked", "This sweep was made before workflow sweeps recorded how they were "
                "launched (workflow_config.json), and nothing else keeps its branches' configuration (sweep.pbg "
                "drops it), so this branch can't be rebuilt.")
        elif br is None:
            add("runner", "Launch", "blocked", f"The sweep's recorded config has no branch with variant "
                f"{workflow['variant']} and seed {workflow['seed']}.")
        else:
            gens = int(rec["config"].get("generations", 1))
            add("runner", "Launch", "ok", f"The sweep's own record of its launch (workflow_config.json): branch "
                f"“{br['variant_name']}” (variant {workflow['variant']}, seed {workflow['seed']})"
                + (f" with {len(br['overrides'])} override{'' if len(br['overrides']) == 1 else 's'}" if br["overrides"] else "")
                + f" of a {gens}-generation sweep, run by the workflow's own lineage process for this branch alone.")
            how["workflow"] = {k: workflow[k] for k in ("root", "variant", "seed", "branch_key")}
        if generation > 0:
            add("start", "Start", "ok", "A workflow sweep keeps no saved state between generations here, so the "
                f"replay runs this branch from the start: generation{'s' if generation > 1 else ''} 0"
                + (f"–{generation - 1}" if generation > 1 else "") + f" again, unrecorded, then {generation} with "
                "the recorder; runtime about that of all of them together.")
        blocked = [c for c in checks if c["state"] == "blocked"]
        return {"exact": not blocked, "checks": checks, "how": how if not blocked else {}}

    if workbench:
        man = workbench["manifest"]
        rt = man.get("runtime") or {}
        params = {k: v for k, v in (man.get("params") or {}).items() if k != "n_steps"}
        reg = commit and _git("grep", "-q", "-e", "composite_generator", commit, "--",
                              man["spec_id"].rpartition(".")[0].replace(".", "/") + ".py") is not None
        if not reg:
            add("runner", "Launch", "blocked", f"The run's composite, {man['spec_id']}, isn't a registered composite "
                "in the run's code, so it can't be rebuilt.")
        else:
            gens = rt.get("max_generations") or 1
            add("runner", "Launch", "ok", f"The workbench's own record of this run ({workbench['study']}, runs.db): "
                f"composite {man['spec_id'].rsplit('.', 1)[-1]}"
                + (f" with {len(params)} parameter{'' if len(params) == 1 else 's'} ({', '.join(params)})" if params
                   else " with its default parameters")
                + f", {man.get('n_steps')} steps, up to {gens} generation{'' if gens == 1 else 's'}, and the same "
                "readouts, built and run as the workbench's own run does.")
            how["workbench"] = {k: workbench[k] for k in ("db", "run_id", "store")}
        if generation > 1:
            add("start", "Start", "ok", f"A workbench run keeps no saved state between generations, so the replay "
                f"runs from the start: generation{'s' if generation > 2 else ''} 1"
                + (f"–{generation - 1}" if generation > 2 else "") + f" again, unrecorded, then {generation} with the "
                "recorder; runtime about that of all of them together.")
        blocked = [c for c in checks if c["state"] == "blocked"]
        return {"exact": not blocked, "checks": checks, "how": how if not blocked else {}}

    # --- how the run was launched: the study's recipe, or the runner its record points to ---
    launch = launch_of(lineage, cfg, commit=commit) if commit else {"error": "the run recorded no commit"}
    if launch.get("error"):
        add("runner", "Launch", "blocked", f"The run's own runner can't be identified: {launch['error']}.")
    else:
        rec = launch.get("recipe")
        try:
            _, what = runner_command(cfg, launch["options"], run_dir=lineage, generation=generation,
                                     out=Path("replay"), cache=how.get("cache") or "cache", recipe=rec)
        except (ValueError, KeyError) as e:
            add("runner", "Launch", "blocked", f"The run's own {Path(launch['script']).name} can't replay it: {e}.")
        else:
            start = "the run's cache" if what["started_from"] == "cache" else Path(what["started_from"]).name
            name = Path(launch["script"]).name
            if rec and launch["problems"]:
                add("runner", "Launch", "blocked", f"The study's launch recipe for this run ({rec['study']}, "
                    f"“{rec['name']}”) disagrees with what the run recorded, so it may have been edited after the "
                    "run: " + "; ".join(launch["problems"][:4]) + ("…" if len(launch["problems"]) > 4 else "") + ".")
            elif rec:
                add("runner", "Launch", "ok", f"The study's launch recipe for this run ({rec['study']}, “{rec['name']}”), "
                    f"which agrees with what the run recorded: {name} with its args"
                    + (f" and {len(rec['env'])} settings" if rec["env"] else "")
                    + f", for generation {generation} from {start}.")
            else:
                base = (f"No study recipe names this run; its runner is {name} (the one script in its code that "
                        f"writes runs like it), with the options the run recorded, for generation {generation} from {start}")
                # the medium: unrecorded, it is the saved state's (replay_generation passes that)
                from_state = "--media" in what["unrecorded"] and what["started_from"] != "cache"
                if from_state:
                    what["unrecorded"] = [o for o in what["unrecorded"] if o != "--media"]
                    what["media_from_state"] = True
                if what["unrecorded"]:
                    add("runner", "Launch", "unverified", base + f". Options the run did not record "
                        f"({', '.join(what['unrecorded'])}) use the runner's defaults; if the run set one, the "
                        "replay's divergence check reports where.")
                else:
                    add("runner", "Launch", "ok", base + " (every option it has).")
            how["runner"] = {"script": launch["script"], **what}
    start_gen = int(cfg.get("start_gen", 1))
    first = generation == start_gen and not cfg.get("resume_dill")
    if (how.get("runner") or {}).get("media_from_state"):
        add("medium", "Medium", "ok", "Medium: not recorded by the run; taken from its saved starting state (what the "
            "cell actually had) and verified when the replay starts.")
    else:
        add("medium", "Medium", "ok", "Set by the runner, as in the run. When the replay starts, its medium is compared "
            "with the saved state's (what the cell had)." if not first else
            "Set by the runner, as in the run (the first generation starts from the cache).")

    blocked = [c for c in checks if c["state"] == "blocked"]
    return {"exact": not blocked, "checks": checks, "how": how if not blocked else {}}


def prepare_code(runs_dir: Path, how: dict, log) -> "tuple[Path, str]":
    """The folder holding the run's code (an existing worktree with its exact changes, or a
    detached worktree at its commit, with its saved changes applied) and the Python to run it
    with (the run's own checkout's environment, this Explorer's, or one built from the commit's uv.lock)."""
    code = how["code"]
    if code.get("worktree"):
        folder = Path(code["worktree"]).resolve()
    else:
        tag = code["commit"][:12] + (f"_{code['tag']}" if code.get("tag") else "")
        folder = Path(runs_dir).resolve() / CODE_DIR / tag
        if not (folder / ".git").exists():
            folder.parent.mkdir(parents=True, exist_ok=True)
            log(f"checking out {code['commit'][:9]} into {folder}")
            if _git("worktree", "add", "--detach", str(folder), code["commit"]) is None:
                raise RuntimeError(f"could not check out {code['commit'][:9]}")
            if code.get("diff") and _git_at(folder, "apply", "--binary", str(code["diff"])) is None:
                raise RuntimeError("the run's saved uncommitted changes don't apply to its commit")
            if code.get("untracked"):
                import tarfile
                with tarfile.open(code["untracked"]) as t:
                    t.extractall(folder, filter="data")
    # the run's own checkout's environment (exact_plan found it), else the model checkout's; the run's code first
    python = how.get("python") or model_python()
    if how.get("venv") == "build":
        venv = folder / ".venv"
        if not (venv / "bin" / "python").exists():
            log(f"building the run's environment from its uv.lock in {venv}")
            r = subprocess.run(["uv", "sync", "--frozen", "--project", str(folder)], capture_output=True, text=True,
                               env={**os.environ, "VIRTUAL_ENV": str(venv), "UV_PROJECT_ENVIRONMENT": str(venv)})
            if r.returncode != 0:
                raise RuntimeError("uv sync failed: " + (r.stderr or r.stdout).strip().splitlines()[-1][:300])
        python = str(venv / "bin" / "python")
    return folder, python


def code_of(folder) -> dict:
    """The code in ``folder`` as explorer_code() describes the Explorer's: for an exact replay,
    the run's own (its worktree)."""
    f = Path(folder)
    commit = (_git_at(f, "rev-parse", "HEAD") or "").strip() or None
    branch = (_git_at(f, "rev-parse", "--abbrev-ref", "HEAD") or "").strip() or None
    status = _git_at(f, "status", "--porcelain", "--", *MODEL_PATHS)
    return {"root": str(f), "branch": None if branch == "HEAD" else branch, "commit": commit,
            "dirty": None if status is None else bool(status.strip())}


def explorer_code() -> dict:
    """The code this Explorer runs from -- and so the code a replay uses: the
    worktree it started in, its branch and commit, and whether the model code
    there has uncommitted changes (over MODEL_PATHS, as code_check counts them)."""
    commit = (_git("rev-parse", "HEAD") or "").strip() or None
    branch = (_git("rev-parse", "--abbrev-ref", "HEAD") or "").strip() or None
    status = _git("status", "--porcelain", "--", *MODEL_PATHS)
    return {"root": str(REPO), "branch": None if branch == "HEAD" else branch, "commit": commit,
            "dirty": None if status is None else bool(status.strip())}


def _sibling_checkouts() -> list:
    """The model checkouts beside the Explorer's model checkout (~/Documents/code/v2ecoli-*): where a
    run whose output was moved, or written elsewhere, was launched from."""
    from viva_wholecell_explorer import checkout as checkout_mod
    try:
        parent = REPO.resolve().parent
        return sorted(d for d in parent.iterdir() if d.is_dir() and checkout_mod.is_checkout(d))
    except OSError:
        return []


def in_one_checkout(rel, marker=None) -> "Path | None":
    """A relative path a run recorded, found in exactly one checkout beside the model checkout (its
    launch folder when the run's output is somewhere else). None when no checkout has it, or more
    than one does: then which was meant is not known, and it is not guessed."""
    rel = Path(rel)
    hits = [d / rel for d in _sibling_checkouts() if (d / rel / marker if marker else d / rel).exists()]
    return hits[0].resolve() if len(hits) == 1 else None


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
    # the run's output lies outside the folder it was launched from: the one checkout that has it
    return in_one_checkout(p) or p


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
    roots, pinned = [], False
    if lineage is not None:
        lin = Path(lineage).resolve()
        if out_dir and not Path(out_dir).is_absolute() and lin.as_posix().endswith(Path(out_dir).as_posix()):
            roots.append(Path(lin.as_posix()[: -len(Path(out_dir).as_posix())]))
            pinned = True                      # the recorded out_dir names the lineage's checkout exactly
        roots += list(lin.parents)
    own = list(roots)
    roots.append(REPO)
    for r in roots:
        if (r / c / "simData.cPickle").exists():
            return (r / c).resolve()
    found = in_one_checkout(c, "simData.cPickle")   # launched from another checkout than it lies in
    if found is not None:
        return found
    # not on disk anywhere: name it in the lineage's own checkout -- the one its out_dir names, else
    # the first folder above it that is a workspace -- not the folder right above the lineage (that
    # gave ".../out/out/cache-x" for "out/cache-x"), and never this checkout instead
    ws = own[0] if pinned else next((r for r in own if any((r / m).exists()
                                                             for m in ("workspace.yaml", ".git", "pyproject.toml"))), None)
    return ((ws or roots[0]) / c).resolve()


SKIP_VERIFY = "V2ECOLI_SKIP_CACHE_VERIFY"      # core.load_cache_bundle: "for deliberate cross-version work"
_CACHE_CHECKS: dict = {}


def checkout_of(path) -> "Path | None":
    """The v2ecoli checkout a path lies in (a folder with ``.git`` and a ``v2ecoli`` package), or None."""
    try:
        p = Path(path).resolve()
    except OSError:
        return None
    for d in [p] + list(p.parents):
        if (d / ".git").exists() and (d / "v2ecoli" / "__init__.py").exists():
            return d
    return None


def _check_view(p: Path, repo) -> dict:
    """The cache check of ``p`` run with ``repo``'s code (``viva_wholecell_explorer_builders.v2ecoli.cache_check``),
    kept per cache, code and cache_version.json time."""
    from viva_wholecell_explorer import builders
    marker = p / "cache_version.json"
    return builders.build_now("cache_check", p, repo, None,
                              opts={"marker": str(marker.stat().st_mtime) if marker.exists() else "none"})


class CannotTell(RuntimeError):
    """A cache's own checkout could not check it (its build failed): not an answer, so not kept."""


def own_code_check(cache: Path) -> "dict | None":
    """Is a cache current for the code of the checkout it lies in, when that is not the model
    checkout (another worktree's, e.g. an investigation branch's)? Then it was built for other
    code: that checkout reads it fully. None when the cache lies in no other checkout."""
    owner = checkout_of(cache)
    if owner is None or owner == REPO.resolve():
        return None
    try:
        current = _check_view(Path(cache).resolve(), owner).get("fresh") is True
    except Exception as e:                  # noqa: BLE001 -- cannot tell: say so, and let a later ask retry
        print(f"  could not check {Path(cache).name} against {owner.name}'s code: {type(e).__name__}: {e}"[:400],
              flush=True)
        raise CannotTell(str(e)) from e
    return {"checkout": str(owner), "name": owner.name,
            "branch": (_git_at(owner, "branch", "--show-current") or "").strip() or None, "current": current}


def cache_check(cache_dir: "str | None", fresh_only=False) -> dict:
    """Does the model checkout's code match what a cache was built from?

    Run with that code (a builder, ``cache_check``): ``verify_cache_version`` decides (the same
    check the model runs at load); when it says stale, which files were added, removed or changed,
    so the page can label a run made from an older (or other) model and say how it differs.
    Stale is information, not a refusal: comparing a model before and after a change is exactly
    what an old cache is for, and a replay's tick-by-tick check against the original says whether
    it reproduced the run. Memoized per cache folder and its ``cache_version.json`` mtime."""
    if not cache_dir:
        return {"cache": None, "fresh": None}
    p = Path(cache_dir)
    p = (p if p.is_absolute() else REPO / p).resolve()
    marker = p / "cache_version.json"
    key = (str(p), marker.stat().st_mtime if marker.exists() else None)
    if key in _CACHE_CHECKS:
        return _CACHE_CHECKS[key]
    out = {"cache": str(p), "fresh": None}
    from viva_wholecell_explorer import checkout
    from viva_wholecell_explorer_builders import PARCA_LINEAGE
    # a build inside a checkout of another family (viva-mgen's datasets, compared with this model) is that
    # family's: its own build rule, and no ParCa version to check it against
    owner = checkout.find(p)
    fam = checkout.family_of(owner) if owner else None
    judge = owner if owner and fam != checkout.family_of(REPO.resolve()) else REPO.resolve()
    if not checkout.has_build(p, judge):
        return dict(out, fresh=False, reason="the model build is not on disk", missing=True)
    if checkout.family_of(judge) not in PARCA_LINEAGE:
        # no ParCa cache version to check it against: whether it is current is not known here
        _CACHE_CHECKS[key] = out
        return out
    try:
        out.update({k: v for k, v in _check_view(p, REPO.resolve()).items() if k not in (
            "view", "schema", "family", "built_with", "version")})
        if out.get("fresh") is False:
            own = own_code_check(p)
            if own is not None:
                out["own_code"] = own
    except CannotTell as e:                 # asked again next time, not kept
        return dict(out, reason=f"could not check it against its own checkout's code: {e}"[:300])
    except Exception as e:                  # cannot tell; say so rather than guess
        out["reason"] = f"{type(e).__name__}: {e}"
    _CACHE_CHECKS[key] = out
    return out


from viva_wholecell_explorer.anomalies import division_error  # noqa: E402  (shared with the run flags)


def replay_settings(lineage, code_root, workbench: "dict | None" = None,
                    workflow: "dict | None" = None) -> "tuple[dict, list]":
    """The model settings a replay's process starts with: the run's recorded ones (or, when it
    recorded none, its study recipe's), and the names to remove from the Explorer's own
    environment -- every other setting the run's code reads, or with a model prefix. They are
    put in the process's environment before it starts, as the original's were: model code reads
    some of them when it is imported, so setting them from inside the replay would be too late."""
    code_root = Path(code_root or REPO)
    if workbench:                        # the workbench records no settings: the code defaults
        rec, script = None, None
    elif workflow:                       # a sweep records them in its run_identity.json
        rec, script = (workflow.get("run_identity") or {}).get("env"), None
    else:
        cfg = run_config_of(lineage)
        env = (cfg.get("run_identity") or {}).get("env")
        launch = launch_of(lineage, cfg, root=code_root)
        script = launch.get("script")
        rec = env if isinstance(env, dict) else ((launch.get("recipe") or {}).get("env"))
    rec = {k: str(v) for k, v in (rec or {}).items() if is_replayable_setting(k)}
    read = env_names_read(code_root, [script] if script else [])
    drop = sorted(k for k in os.environ if is_model_setting(k, read) and k not in rec)
    return rec, drop


# A recording is one generation: the recorder stops when the cell divides. This only caps a cell that
# never does (basal cycles are ~45-65 min of simulated time; a slow condition can take a few hours).
RECORD_CAP_S = 3 * 3600.0


def name_line(job: dict) -> str:
    return (f"recording {job['name']}: one generation, seed {job.get('seed', 0)} "
            f"(ends at division, or at {job['expected_s'] / 60:.0f} min without division)")


#: the recorder of each model family that has one: v2ecoli's process-bigraph ledger, or vivarium-core's
#: for vEcoli. A family not listed records no runs yet (the page then offers none).
RECORDERS = {"v2ecoli": "viva_wholecell_explorer.ledger", "vecoli": "viva_wholecell_explorer.ledger_vecoli",
             "mgen": "viva_wholecell_explorer.ledger_mgen"}
#: the longest recording each family allows, in seconds of cell time: 4 h for the E. coli models (each
#: about 5.5 GB and real time); a viva-mgen cell is light and quick, so a whole 9 h cell cycle and more
RECORD_MAX_S = {"mgen": 12 * 3600.0}
RECORD_MAX_DEFAULT_S = 4 * 3600.0


def record_max_s(family) -> float:
    return RECORD_MAX_S.get(family, RECORD_MAX_DEFAULT_S)


def record_cap_s(family) -> float:
    """How long a recording from the page runs at most: until the cell divides, capped at this in case it
    never does -- the E. coli models' 3 h, or a lighter model's longest (a viva-mgen cycle is ~9 h)."""
    return RECORD_MAX_S.get(family, RECORD_CAP_S)


def can_record(family) -> bool:
    return family in RECORDERS


def record_command(code: Path, cache: Path, out: Path, duration_s: float, seed: int,
                   options=(), media=None) -> list:
    """The command that records a new run of the model in ``code``'s checkout, with that model's
    recorder (``RECORDERS``). ``options``: recording options the model declares (its builder's ``RECORD``);
    ``media``: one of the cache's saved media to grow the cell in. Only a model that declares them is given them."""
    from viva_wholecell_explorer import checkout
    py = model_python(code)
    common = ["--cache", str(Path(cache).resolve()), "--out", str(Path(out).resolve()),
              "--duration", str(duration_s), "--seed", str(seed)]
    family = checkout.family_of(code) or "v2ecoli"
    if not can_record(family):
        raise ValueError(f"{checkout.FAMILY_NAMES.get(family, family)} runs cannot be recorded here yet")
    module = RECORDERS[family]
    extra = [x for k in options for x in ("--option", str(k))] + (["--media", str(media)] if media else [])
    return [py, "-m", module] + (["--repo", str(Path(code).resolve())] if family == "vecoli" else []) + common + extra


CONDITION_NAME = re.compile(r"^[A-Za-z0-9_]{1,60}$")


def condition_cache(code: Path, condition: str) -> Path:
    """Where the cache of the model's ``condition`` is, in the checkout ``code``, as its builder declares
    (``RECORD["conditions"]["cache"]``)."""
    from viva_wholecell_explorer import checkout, ledger
    decl = ledger.record_options(checkout.family_of(code))["conditions"]
    if not decl or not CONDITION_NAME.match(condition or ""):
        raise ValueError(f"no cache of condition {condition!r} for this model")
    return (Path(code) / decl["cache"].format(condition=condition)).resolve()


def condition_build_command(code: Path, condition: str, media: str, cache: Path) -> list:
    """The command that builds the cache of the model's ``condition`` (grown in ``media``) at ``cache``, as its builder
    declares (``RECORD["conditions"]["build"]``), with the checkout's own Python."""
    from viva_wholecell_explorer import checkout, ledger
    decl = ledger.record_options(checkout.family_of(code))["conditions"]
    if not decl:
        raise ValueError("this model declares no way to build a condition's cache")
    fill = {"condition": condition, "media": media, "cache": str(Path(cache).resolve())}
    return [model_python(code)] + [str(a).format(**fill) for a in decl["build"]]


class ReplayJobs:
    """At most one replay runs at a time (a replay is a full simulation); others
    asked for meanwhile wait in a queue and start, in order, as each one ends."""

    def __init__(self, runs_dir, on_done=None):
        self.runs_dir = Path(runs_dir)
        self.on_done = on_done
        self._lock = threading.Lock()
        self.job: "dict | None" = None
        self.queue: list = []                  # [{"info", "generation", "lineage", "experiment_id"}]
        self.queue_error: "dict | None" = None  # the last queued replay that could not start, and why
        self._threads: list = []               # every launch started, so close() can wait for them
        self._threads_lock = threading.Lock()  # its own: a launch is started while self._lock is held
        self._closed = False

    def _spawn(self, target, args) -> None:
        """Start a launch on its own thread (preparing code and waiting for the process must not
        hold up a page), kept so it can be waited for."""
        t = threading.Thread(target=target, args=args, daemon=True)
        with self._threads_lock:
            self._threads = [x for x in self._threads if getattr(x, "is_alive", lambda: False)()] + [t]
        t.start()

    def close(self, timeout: "float | None" = None) -> None:
        """Start nothing more, and wait for the launches already started (and the processes they
        wait on) to end. For a clean stop -- and so nothing one test started runs in the next."""
        with self._lock:
            self._closed = True
            self.queue = []
        with self._threads_lock:
            threads = list(self._threads)
        for t in threads:
            if hasattr(t, "join"):           # a launch a test runs by hand has none
                t.join(timeout)

    def out_dir(self, lineage: Path, generation: int, workbench: "dict | None" = None,
                workflow: "dict | None" = None, vecoli_name: "str | None" = None) -> Path:
        """The replay's folder: always directly in the runs folder. Its name comes from what the run recorded (its
        experiment, study, run id), so what would lead elsewhere (a "/" or "\\", a leading ".") is replaced; a name
        that leads nowhere else is kept as it was, so a replay made earlier is still found."""
        out = self._out_dir(lineage, generation, workbench, workflow, vecoli_name)
        name = re.sub(r"[/\\\x00]", "_", out.name).lstrip(".") or f"replay_g{generation}"
        return self.runs_dir / name

    def _out_dir(self, lineage: Path, generation: int, workbench: "dict | None" = None,
                 workflow: "dict | None" = None, vecoli_name: "str | None" = None) -> Path:
        if vecoli_name:                   # a vEcoli lineage: its experiment, variant and seed
            return self.runs_dir / f"{vecoli_name.replace('/', '_')}_g{generation}"
        # the script's own default name, so a replay made by hand is found too; a workbench run's
        # lineage folder is a converted store's (lineage_seed=0), so it is named by its study and run
        if workflow:                     # a sweep's lineage folder is lineage_seed=S
            return self.runs_dir / f"{workflow.get('experiment_id') or 'workflow'}_v{workflow['variant']}s{workflow['seed']}_g{generation}"
        if workbench and workbench.get("run_id"):
            rid = str(workbench["run_id"])
            short = rid.rsplit("__", 1)[-1] if "__" in rid else rid
            return self.runs_dir / f"{workbench.get('study') or 'workbench'}_{short}_g{generation}"
        return self.runs_dir / f"{lineage.name}_g{generation}"

    def start(self, info: dict, generation: int, queue: bool = False, mode: str = "today") -> "tuple[dict, int]":
        """``info`` is ``server.lineage_info`` for the lineage. With ``queue``, a
        replay asked for while another runs waits its turn instead of being refused.
        ``mode``: "exact" replays with the run's own code, packages and settings, after
        exact_plan's checks (refused, with them, if any blocks); "today" with this Explorer's."""
        if self._closed:
            return {"error": "the Explorer is stopping: no new job starts"}, 503
        try:
            model_python()
        except FileNotFoundError as e:
            return {"error": f"replay unavailable: {e}"}, 501
        if not info.get("is_lineage"):
            return {"error": "not a multigen run folder"}, 400
        if generation not in info.get("replayable", []):
            return {"error": f"generation {generation} cannot be replayed (no saved state before it)"}, 400
        if any(r.get("generation") == generation for r in info.get("replays", [])):
            return {"error": f"generation {generation} is already replayed"}, 409
        if info.get("vecoli"):            # a vEcoli lineage: its own command, through vEcoli's runner
            return self._start_vecoli(info, generation)
        cc = info.get("cache_check") or cache_check(info.get("cache_dir"))
        if cc.get("missing"):
            return {"error": f"model build missing ({cc.get('cache')}): the cell state cannot be reconstructed. "
                             "Open the generation from the run's saved output instead"}, 409
        lineage = Path(info["path"])
        plan = None
        wb = workbench_record(info.get("workbench"))
        if info.get("workbench") and wb is None:
            return {"error": "the workbench's record of this run (its runs.db row) is no longer readable"}, 409
        wf = workflow_record(lineage) if info.get("workflow") else None
        if wf is not None and not wf.get("record"):
            return {"error": "this sweep recorded no launch configuration, so this branch cannot be reproduced"}, 409
        if mode == "exact":
            plan = exact_plan(info, generation, workbench=wb, workflow=wf)
            if not plan["exact"]:
                why = "; ".join(c["detail"] for c in plan["checks"] if c["state"] == "blocked")
                return {"error": f"generation {generation} cannot be replayed exactly: {why}", "plan": plan}, 409
        out = self.out_dir(lineage, generation, info.get("workbench"), wf)
        if out.exists():
            if (out / "meta.json").exists() or out.resolve().parent != self.runs_dir.resolve():
                return {"error": f"output {out} already exists; delete it before replaying"}, 409
            import shutil                  # an unfinished replay (stopped, or crashed): start over
            shutil.rmtree(out)
        with self._lock:
            if self.job and self.job["state"] == "running":
                j = self.job
                if not queue:
                    return {"error": f"a replay is already running: {j['experiment_id']} generation {j['generation']}",
                            "job": self.status()}, 409
                key = (str(lineage), generation)
                if key == (j["lineage"], j["generation"]) or any((q["lineage"], q["generation"]) == key for q in self.queue):
                    return {"error": f"generation {generation} is already running or queued", "job": self.status()}, 409
                self.queue.append({"info": info, "generation": generation, "lineage": str(lineage),
                                   "experiment_id": info.get("experiment_id"), "mode": mode})
                return {"queued": len(self.queue), "job": self.status()}, 202
            log_dir = self.runs_dir / LOG_DIR
            log_dir.mkdir(parents=True, exist_ok=True)
            log = log_dir / f"{out.name}.log"
            expected = next((g.get("duration_min") for g in info.get("gens", []) if g.get("gen") == generation), None)
            wall = next((g.get("wall_seconds") for g in info.get("gens", []) if g.get("gen") == generation), None)
            open(log, "w", encoding="utf-8").close()
            self.job = {"state": "running", "lineage": str(lineage), "experiment_id": info.get("experiment_id"),
                        "generation": generation, "name": out.name, "log": str(log), "pid": None,
                        "started": time.time(), "expected_s": expected * 60 if expected else None,
                        "original_wall_s": wall, "cache_check": cc, "mode": mode,
                        "preparing": "preparing the run's code" if plan else None}
            self.job["workbench"] = wb
            self.job["workflow"] = wf
            self._spawn(self._launch, (self.job, lineage, generation, out, cc, plan))
        return {"job": self.status()}, 202

    RECORD_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,79}$")

    def record(self, cache: "str | None", name: str, seed: int = 0, duration_s: float = RECORD_CAP_S,
               options=(), media=None, condition=None, build=None) -> "tuple[dict, int]":
        """Record a new run of the Explorer's model: one cell from the cache's initial state, with the
        per-tick recorder (``ledger.record_run``, as ``python -m viva_wholecell_explorer.ledger``), into the
        runs folder as ``<name>``. It takes the replays' one job slot (a recording and a replay at once
        would both simulate on this machine), so one is refused while the other runs. Returns (reply,
        HTTP status); the job then shows in ``status()`` like a replay, as ``kind: "record"``. ``condition``: the model's
        condition the cell is of (``cache`` is that condition's); ``build``: the command that builds ``cache`` first, when
        it is not on disk yet (seconds, in the job's log)."""
        if self._closed:
            return {"error": "the Explorer is stopping: no new job starts"}, 503
        name = str(name or "").strip()
        if not self.RECORD_NAME.match(name) or name.startswith("."):
            return {"error": "name: letters, digits, '_', '-' or '.'; at most 80 characters"}, 400
        from viva_wholecell_explorer import checkout
        longest = record_max_s(checkout.family_of(code_for(cache) if cache else REPO.resolve()))
        if not (60 <= float(duration_s) <= longest):
            return {"error": f"length must be between 1 minute and {longest / 3600:g} hours of simulated time"}, 400
        cc = cache_check(cache) if not build else {"cache": str(cache), "fresh": None, "building": True}
        if not cache or cc.get("missing"):
            return {"error": f"this Explorer's model cache is not on disk ({cache}), so a cell cannot be built"}, 409
        out = Path(self.runs_dir) / name
        if out.exists():
            if (out / "meta.json").exists() or out.resolve().parent != Path(self.runs_dir).resolve():
                return {"error": f"a run named {name} already exists"}, 409
            import shutil                  # an unfinished recording (stopped, or crashed): start over
            shutil.rmtree(out)
        with self._lock:
            if self.job and self.job["state"] == "running":
                j = self.job
                what = (f"recording {j['name']}" if j.get("kind") == "record"
                        else f"a replay of {j.get('experiment_id')} generation {j.get('generation')}")
                return {"error": f"{what} is in progress; recording is available when it finishes", "job": self.status()}, 409
            log_dir = Path(self.runs_dir) / LOG_DIR
            log_dir.mkdir(parents=True, exist_ok=True)
            log = log_dir / f"{name}.log"
            open(log, "w", encoding="utf-8").close()
            self.job = {"state": "running", "kind": "record", "lineage": None, "experiment_id": name,
                        "generation": 1, "name": name, "log": str(log), "pid": None, "started": time.time(),
                        "expected_s": float(duration_s), "original_wall_s": None, "cache_check": cc,
                        "mode": "record", "preparing": None, "seed": int(seed),
                        "options": list(options), "media": media, "condition": condition,
                        "build": list(build) if build else None}
            self._spawn(self._launch_record, (self.job, Path(cache), out, int(seed),
                                                                float(duration_s), cc))
        return {"job": self.status()}, 202

    def _start_vecoli(self, info: dict, generation: int) -> "tuple[dict, int]":
        plan = vecoli_plan(info, generation)
        if not plan["exact"]:
            why = "; ".join(c["detail"] for c in plan["checks"] if c["state"] == "blocked")
            return {"error": f"generation {generation} can't be replayed: {why}", "plan": plan}, 409
        lineage = Path(info["path"])
        out = self.out_dir(lineage, generation, vecoli_name=info.get("run_name"))
        if out.exists():
            if (out / "meta.json").exists():
                return {"error": f"output {out} already exists; delete it before replaying"}, 409
            import shutil
            shutil.rmtree(out)
        repo = Path(plan["how"]["repo"])
        with self._lock:
            if self.job and self.job["state"] == "running":
                return {"error": "a replay or recording is running; replay when it has finished",
                        "job": self.status()}, 409
            log_dir = Path(self.runs_dir) / LOG_DIR
            log_dir.mkdir(parents=True, exist_ok=True)
            log = log_dir / f"{out.name}.log"
            open(log, "w", encoding="utf-8").close()
            self.job = {"state": "running", "kind": "replay", "lineage": str(lineage),
                        "experiment_id": info.get("experiment_id") or info.get("run_name"), "generation": generation,
                        "name": out.name, "log": str(log), "pid": None, "started": time.time(),
                        "expected_s": None, "original_wall_s": None, "cache_check": {}, "mode": "exact",
                        "preparing": None, "plan": plan}
            self._spawn(self._launch_vecoli, (self.job, repo, lineage, generation, out))
        return {"job": self.status()}, 202

    def _launch_vecoli(self, job, repo: Path, lineage: Path, generation: int, out: Path):
        from viva_wholecell_explorer import builders
        with open(job["log"], "a", encoding="utf-8") as fh:
            fh.write(f"[replay] generation {generation} of {lineage}, with its own command\n")
            fh.flush()
            try:
                cmd = [model_python(repo), "-m", "viva_wholecell_explorer.ledger_vecoli", "--repo", str(repo),
                       "--replay", str(lineage), "--generation", str(generation), "--out", str(out)]
            except FileNotFoundError as e:
                fh.write(f"[replay] {e}\n")
                with self._lock:
                    job.update(state="failed", returncode=-1, ended=time.time())
                self._next()
                return
            env = builders.job_env(repo, self.runs_dir / STAGE_DIR)
            env["POLARS_MAX_THREADS"] = env.get("POLARS_MAX_THREADS", "1")      # as vEcoli's workflow runs it
            proc = subprocess.Popen(cmd, cwd=str(repo), stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                    start_new_session=True, env=env)
        with self._lock:
            job.update(pid=proc.pid)
        self._wait(proc, job)

    def _launch_record(self, job, cache: Path, out: Path, seed: int, duration_s: float, cc: dict):
        from viva_wholecell_explorer import builders
        # recorded by the code the model belongs to (a condition's cache not built yet: the model checkout, which builds it)
        code = REPO.resolve() if job.get("build") else code_for(cache)
        with open(job["log"], "a", encoding="utf-8") as fh:
            fh.write(f"[record] {name_line(job)}\n")
            fh.flush()
            if job.get("build"):
                # the condition's cache first (its builder's command, in the model's checkout), then the cell from it
                fh.write(f"[record] building the {job.get('condition')} condition's cache at {cache}\n")
                fh.flush()
                with self._lock:
                    job.update(preparing=f"building the {job.get('condition')} condition's cache")
                rc = subprocess.run(job["build"], cwd=str(code), stdout=fh, stderr=subprocess.STDOUT,
                                    stdin=subprocess.DEVNULL, env=builders.job_env(code, self.runs_dir / STAGE_DIR)).returncode
                cc = cache_check(cache)
                with self._lock:
                    job.update(preparing=None, cache_check=cc)
                if rc != 0 or cc.get("missing"):
                    fh.write(f"[record] the {job.get('condition')} condition's cache could not be built (exit {rc})\n")
                    with self._lock:
                        job.update(state="failed", returncode=rc or -1, ended=time.time())
                    self._next()
                    return
                code = code_for(cache)
            try:
                cmd = record_command(code, cache, out, duration_s, seed, job.get("options") or (), job.get("media"))
            except FileNotFoundError as e:
                fh.write(f"[record] {e}\n")
                with self._lock:
                    job.update(state="failed", returncode=-1, ended=time.time())
                self._next()
                return
            # unbuffered (t=...s lines reach the log as they happen); the model's code first, then a copy
            # of the Explorer's recorder
            env = builders.job_env(code, self.runs_dir / STAGE_DIR)
            env.pop(SKIP_VERIFY, None)
            if code == REPO.resolve() and cc.get("fresh") is False:
                env[SKIP_VERIFY] = "1"   # the model checkout's code on a stale cache: load it anyway, as a replay "today" does
            proc = subprocess.Popen(cmd, cwd=str(code), stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                    start_new_session=True, env=env)
        with self._lock:
            job.update(pid=proc.pid)
        self._wait(proc, job)

    def _launch(self, job, lineage, generation, out, cc, plan):
        """Start the replay: for an exact one, first the run's code folder and environment
        (a checkout, maybe a uv sync: minutes the first time), then the script with them."""
        with open(job["log"], "a", encoding="utf-8") as fh:
            say = lambda m: (fh.write(f"[replay] {m}\n"), fh.flush())
            code = None
            try:
                python = model_python()
            except FileNotFoundError as e:
                say(str(e))
                with self._lock:
                    job.update(state="failed", returncode=-1, ended=time.time(), preparing=None)
                self._next()
                return
            if plan:
                try:
                    code, python = prepare_code(self.runs_dir, plan["how"], say)
                except Exception as e:                       # noqa: BLE001 -- shown on the page
                    say(f"could not prepare the run's code: {e}")
                    with self._lock:
                        job.update(state="failed", returncode=-1, ended=time.time(), preparing=None)
                    self._next()
                    return
            cache = (plan or {}).get("how", {}).get("cache") or cc.get("cache")
            # absolute paths: an exact replay runs from inside the run's code folder (the model locates the
            # files it fingerprints a cache with from there; from this checkout it read today's files)
            wb, wf = job.get("workbench"), job.get("workflow")
            if wf:      # a workflow sweep's branch: rebuilt from the sweep's launch record
                cmd = [python, "-m", REPLAY_MODULE, "--run", str(Path(lineage).resolve()), "--workflow-root", wf["root"],
                       "--branch", f"{wf['variant']}:{wf['seed']}", "--generation", str(generation),
                       "--out", str(Path(out).resolve())]
            elif wb:    # a run the workbench launched: rebuilt from its record (scripts/replay_generation.py)
                cmd = [python, "-m", REPLAY_MODULE, "--run", str(Path(wb["store"]).resolve()), "--workbench-db", wb["db"],
                       "--workbench-run", wb["run_id"], "--lineage", str(Path(lineage).resolve()),
                       "--generation", str(generation), "--out", str(Path(out).resolve())]
            else:
                cmd = [python, "-m", REPLAY_MODULE, "--run", str(Path(lineage).resolve()), "--generation", str(generation),
                       "--out", str(Path(out).resolve())]
            cmd += (["--cache-dir", str(Path(cache).resolve())] if cache else []) + (["--code", str(code)] if code else [])
            env = {**os.environ, "PYTHONUNBUFFERED": "1"}   # unbuffered: t=...s lines reach the log as they happen
            try:            # the run's settings, in place before the process starts (replay_settings)
                sets, drops = replay_settings(lineage, code, wb, wf)
            except Exception as e:                           # noqa: BLE001 -- said in the log; the script reports too
                sets, drops = {}, []
                say(f"could not work out the run's settings ({e}); the replay sets them itself")
            for k in drops:
                env.pop(k, None)
            env.update(sets)
            if sets or drops:
                say(f"settings: {len(sets)} of the run's set" + (f"; removed from this environment: {', '.join(drops)}" if drops else ""))
            if code:
                env.pop("PYTHONPATH", None)                 # the run's code, not whatever this process had on its path
                env.pop(SKIP_VERIFY, None)
                # the run's own code checks the run's cache. If it rejects it, the original can only have
                # run with the check skipped (or with other code than it recorded): the replay skips it
                # too, says so, and its tick-by-tick comparison decides whether it matched
                r = subprocess.run([python, "-c", "import sys; from v2ecoli.library.cache_version import "
                                    "verify_cache_version as v; v(sys.argv[1])", str(cache)],
                                   cwd=str(code), env=env, capture_output=True, text=True)
                if r.returncode != 0:
                    first = next((x for x in (r.stderr or "").splitlines() if "Error" in x), "the check failed")
                    say(f"the run's own code rejects its model build (version check: {first.strip()[:200]}); check skipped, "
                        "as the original run must have done")
                    env[SKIP_VERIFY] = "1"
            elif cc.get("fresh") is False:
                env[SKIP_VERIFY] = "1"   # this checkout's code on a stale cache: load it anyway; the difference is recorded
            from viva_wholecell_explorer import builders      # the run's (or model checkout's) code first, then the Explorer's copy
            env = builders.job_env(code or REPO, self.runs_dir / STAGE_DIR, base=env)
            proc = subprocess.Popen(cmd, cwd=str(code) if code else REPO, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                    start_new_session=True, env=env)
        with self._lock:
            job.update(pid=proc.pid, preparing=None)
        self._wait(proc, job)

    def _wait(self, proc, job):
        rc = proc.wait()
        with self._lock:
            job["returncode"] = rc
            job["ended"] = time.time()
            meta_path = Path(self.runs_dir) / job["name"] / "meta.json"
            done = meta_path.exists() and rc == 0
            if done and job.get("kind") != "record":   # a replay: what the cache was, next to its own check
                try:
                    from viva_wholecell_explorer.ledger import _atomic_write_json
                    meta = json.loads(meta_path.read_text(encoding="utf-8"))
                    meta.setdefault("replay", {})["cache_check"] = job.get("cache_check")
                    try:
                        err = division_error(Path(job["log"]).read_text(errors="replace", encoding="utf-8"))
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
        self._next()

    def _next(self):
        """Start the first queued replay that can start; one that cannot (its output appeared,
        its cache went) is dropped, and the reason kept for the page."""
        while True:
            with self._lock:
                if self._closed or not self.queue or (self.job and self.job["state"] == "running"):
                    return
                q = self.queue.pop(0)
            body, code = self.start(q["info"], q["generation"], mode=q.get("mode", "today"))
            if code == 202:
                return
            self.queue_error = {"experiment_id": q["experiment_id"], "generation": q["generation"],
                                "error": body.get("error")}

    def unqueue(self, lineage: str, generation: int) -> "tuple[dict, int]":
        """Take a waiting replay out of the queue."""
        with self._lock:
            n = len(self.queue)
            self.queue = [q for q in self.queue
                          if not (Path(q["lineage"]).resolve() == Path(lineage).resolve() and q["generation"] == generation)]
            if len(self.queue) == n:
                return {"error": f"generation {generation} is not queued"}, 404
        return {"job": self.status()}, 200

    def _queue_view(self) -> list:
        return [{"lineage": q["lineage"], "experiment_id": q["experiment_id"], "generation": q["generation"]}
                for q in self.queue]

    def delete(self, name: str) -> "tuple[dict, int]":
        """Delete one finished replay: its folder in the runs dir and its log.
        Only a replay (its meta.json says so) directly in this runs dir, and
        never the one running. Returns (reply, HTTP status)."""
        import shutil
        out = self.runs_dir / str(name)
        if not name or "/" in str(name) or str(name).startswith(".") or \
                out.resolve().parent != self.runs_dir.resolve():
            return {"error": "not a run in this Explorer's runs folder"}, 400
        try:
            meta = json.loads((out / "meta.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {"error": f"{name} is not a finished run here"}, 404
        if not meta.get("replay"):
            return {"error": f"{name} is a recording, not a replay; only replays are deleted here"}, 400
        with self._lock:
            j = self.job
            if j and j.get("name") == name and j["state"] == "running":
                return {"error": "this replay is still running"}, 409
            size = sum(f.stat().st_size for f in out.rglob("*") if f.is_file())
            shutil.rmtree(out)
            log = self.runs_dir / LOG_DIR / f"{name}.log"
            if log.exists():
                log.unlink()
            if j and j.get("name") == name:          # the finished job no longer offers it
                self.job = None
        return {"deleted": name, "freed_bytes": size}, 200

    def status(self) -> dict:
        out = self._status()
        if self.queue:
            out["queue"] = self._queue_view()
        if self.queue_error:
            out["queue_error"] = self.queue_error
        return out

    def _status(self) -> dict:
        j = self.job
        if j is None:
            return {"state": "idle"}
        out = {k: j[k] for k in ("state", "kind", "lineage", "experiment_id", "generation", "name",
                                 "expected_s", "original_wall_s", "returncode", "seed") if k in j}
        out["elapsed_s"] = round((j.get("ended") or time.time()) - j["started"], 1)
        try:
            text = Path(j["log"]).read_text(errors="replace", encoding="utf-8")
        except OSError:
            text = ""
        ts = _T.findall(text)
        out["sim_s"] = int(ts[-1]) if ts else 0
        out["division_error"] = division_error(text)
        out["mode"] = j.get("mode", "today")
        if j["state"] == "running" and j.get("preparing"):
            out["phase"] = j["preparing"]
        elif j["state"] == "running":
            # the recorder logs t=...s per chunk; after the cell divides the script
            # compares the replay with the original and prints that, then exits
            near_end = out["expected_s"] and out["sim_s"] >= out["expected_s"] - 90 and j.get("kind") != "record"
            out["phase"] = ("comparing with the original" if near_end
                            else "simulating" if ts else "initialising the cell state")
        if j["state"] == "failed":
            out["log_tail"] = "\n".join(text.strip().splitlines()[-15:])
            out["log"] = j["log"]
        if j["state"] == "done":
            try:
                meta = json.loads((self.runs_dir / j["name"] / "meta.json").read_text(encoding="utf-8"))
                out["check"] = (meta.get("replay") or {}).get("check")
            except (OSError, ValueError):
                pass
        return out
