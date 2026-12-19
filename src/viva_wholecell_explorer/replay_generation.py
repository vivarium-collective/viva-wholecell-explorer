"""Replay one generation of a recorded lineage with the Whole-Cell Explorer's
ledger recorder, so the Explorer can show everything for it -- including
which process changed each molecule and the order within a tick.

    python -m viva_wholecell_explorer.replay_generation --run out/my_lineage_s1 --generation 14

The generation is run by the lineage's own runner
(``scripts/run_condition_multigen_parquet.py``, from the run's code with
``--code``), not rebuilt here: its command is rebuilt from what the run recorded
(``run_config``) -- one generation, ``--resume-dill gen{N-1}.dill --start-gen
N``, the run's seed, perturbations, time limit and any other option it recorded
-- and the recorder is attached to the runner's generation loop (``_run_gen``).
It only reads. The runner writes into the replay's folder, never the run's, and
is not given ``--study-dir``, so a replay is not filed as a study run.

Then it is checked against the original: every scalar listener column the
original kept (its full history, or ``distilled.pq`` for a distilled run) is
compared tick by tick with the replay, and the result -- identical or not, and
where it first differs -- is stored in the replay's ``meta.json`` under
``replay``. The Explorer shows it next to the run.

It runs in the model's environment (the run's code, or the model checkout's), never the
viewer's: saved states are dill files of that model, and the recorder only receives the
built composite.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from pathlib import Path

# ``--code DIR``: replay with the run's own model code (a worktree at its commit). The Explorer runs
# this module with that code first on the path and a copy of itself after it
# (viva_wholecell_explorer.builders.job_env), so ``v2ecoli`` must come from there -- checked before use.
_CODE = next((sys.argv[i + 1] for i, a in enumerate(sys.argv[:-1]) if a == "--code"), None)
if _CODE:
    import v2ecoli as _v2e                       # the run's code
    assert os.path.abspath(_v2e.__file__).startswith(os.path.abspath(_CODE)), \
        f"v2ecoli came from {_v2e.__file__}, not the run's code in {_CODE}"



def _model_root() -> Path:
    """The checkout whose code this replay runs: the one the imported v2ecoli comes from."""
    import v2ecoli
    return Path(v2ecoli.__file__).resolve().parents[1]


import dill  # noqa: E402
import numpy as np  # noqa: E402

def run_config(run_dir: Path) -> dict:
    run_dir = Path(run_dir)
    summ = next(run_dir.glob("*_summary.json"), None)
    if summ is None:
        raise SystemExit(f"{run_dir}: no *_summary.json -- not a multigen runner output")
    cfg = json.loads(summ.read_text(encoding="utf-8")).get("run_config") or {}
    for k in ("cache_dir", "seed", "experiment_id"):
        if k not in cfg:
            raise SystemExit(f"{summ}: run_config has no {k!r}")
    return cfg


from viva_wholecell_explorer.replays import resolve_run_path  # noqa: E402 -- shared with the Explorer
from viva_wholecell_explorer.replays import _original_table, _read, _scalar_columns  # noqa: E402,F401 -- and its replay-vs-original chart


def saved_media(path) -> "str | None":
    """The medium a saved cell state ran on (``environment.media_id``): what the cell actually
    had, whatever the runner's flags were. ``baseline()`` defaults ``media`` to "minimal" and
    writes it over the state's whenever they differ, so a replay must pass the state's own."""
    try:
        with open(path, "rb") as f:
            st = dill.load(f)
        return ((st.get("environment") or {}).get("media_id")) if isinstance(st, dict) else None
    except (OSError, EOFError, dill.UnpicklingError, AttributeError):
        return None


def apply_recorded_env(cfg: dict, read=(), recipe_env: "dict | None" = None) -> dict:
    """Set exactly the run's recorded settings in this process's environment, before any model
    code reads them (less infrastructure such as emitter paths), and drop every other setting
    the Explorer's environment carries that the run's code reads (``read``) or that has a model
    prefix. A run that recorded none is replayed with none: the code defaults. Returns what was
    done."""
    from viva_wholecell_explorer.replays import is_model_setting, is_replayable_setting
    rec = ((cfg.get("run_identity") or {}).get("env"))
    source = "run" if isinstance(rec, dict) else "recipe" if recipe_env is not None else None
    if source == "recipe":            # the run didn't record them; the study's launch recipe sets them
        rec = recipe_env
    rec = {k: str(v) for k, v in rec.items() if is_replayable_setting(k)} if isinstance(rec, dict) else None
    dropped = sorted(k for k in os.environ if is_model_setting(k, read) and k not in (rec or {}))
    for k in dropped:
        del os.environ[k]
    if rec is None:
        return {"recorded": False, "dropped": dropped}
    os.environ.update(rec)
    return {"recorded": True, "from": source, "applied": rec, "dropped": dropped}


def media_of(comp) -> "str | None":
    """The medium the built cell starts on (``environment.media_id``)."""
    try:
        return comp.state["agents"]["0"]["environment"]["media_id"]
    except (KeyError, TypeError):
        return None


def with_saved_media(argv: list, what: dict, read_media) -> list:
    """The runner's arguments with the medium the run had: a run that did not record its --media ran
    on the medium its starting state has (environment.media_id); the runner's default may be another,
    and baseline() writes it over the state's, so the replay passes the state's own. ``read_media``:
    a saved state's path -> its medium (saved_media)."""
    if "--media" not in (what.get("unrecorded") or []) or what.get("started_from") in (None, "cache"):
        return argv
    had = read_media(what["started_from"])
    if not had:
        return argv
    what["unrecorded"] = [o for o in what["unrecorded"] if o != "--media"]
    what.setdefault("passed", {})["--media"] = had
    what["media_from"] = "the saved state it starts from"
    return argv + ["--media", had]


def run_with_runner(run_dir: Path, cfg: dict, generation: int, out: Path, code_root: Path, launch: dict):
    """Run generation ``generation`` with the run's own runner (``launch``: the study's recipe or
    the runner identified from the run's record, launch.py), from ``code_root``, the ledger
    recorder attached to its generation loop. Returns (Recording, what was run)."""
    from viva_wholecell_explorer.replays import runner_command
    path = Path(code_root) / launch["script"]
    argv, what = runner_command(cfg, launch["options"], run_dir=run_dir, generation=generation, out=out,
                                cache=cfg["cache_dir"], recipe=launch.get("recipe"))
    argv = with_saved_media(argv, what, saved_media)
    spec = importlib.util.spec_from_file_location("_lineage_runner", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    loop, got = mod._run_gen, {}

    def recorded_loop(comp, max_duration, gen_idx):
        from viva_wholecell_explorer.ledger import Recording
        r = got["recording"] = Recording(comp)
        got["media"] = media_of(comp)
        real_run, done = comp.run, [0.0]

        def run(interval, *a, **k):
            # the runner advances the cell in chunks: the recorder checks its counts after each.
            # On an error the runner decides what it means (division or not).
            try:
                res = real_run(interval, *a, **k)
            except Exception:
                r.rec.flush_batch()
                raise
            done[0] += interval
            r.checkpoint(done[0])
            return res

        comp.run = run
        with r:
            result = loop(comp, max_duration, gen_idx)
        r.divided = bool(result[1])
        return result

    mod._run_gen = recorded_loop
    what["argv"] = [str(path)] + argv
    print("runner:", " ".join(what["argv"]), flush=True)
    sys.argv = what["argv"]
    mod.main()
    if "recording" not in got:
        raise SystemExit("the runner did not run the generation")
    what["media"] = got.get("media")
    return got["recording"], what


# --------------------------------------------------------------------------- #
# compare with the original
# --------------------------------------------------------------------------- #

def compare(run_dir: Path, cfg: dict, generation: int, replay_parquet: Path) -> dict:
    agent = "0" * generation
    orig, kind = _original_table(run_dir, cfg, generation, agent)
    files = sorted(Path(replay_parquet).glob(f"**/history/**/generation={generation}/agent_id={agent}/*.pq"))
    return compare_with(orig, kind, files)


def compare_with(orig, kind: str, files: list) -> dict:
    """Every scalar column the original and the replay both kept, tick by tick."""
    import pyarrow.parquet as pq
    if orig is None or orig.num_rows == 0:
        return {"compared": False, "reason": "the original run has no time-series output for this generation"}
    if not files:
        return {"compared": False, "reason": "replay wrote no history"}
    cols = sorted(_scalar_columns(orig.schema) & _scalar_columns(pq.read_schema(files[0])))
    rep = _read(files, ["global_time"] + cols)
    ot = orig["global_time"].to_numpy().astype(float)
    rt = rep["global_time"].to_numpy().astype(float)
    common = np.intersect1d(ot, rt)
    oi = {t: k for k, t in enumerate(ot)}
    ri = {t: k for k, t in enumerate(rt)}
    o_rows = np.array([oi[t] for t in common])
    r_rows = np.array([ri[t] for t in common])
    worst = []
    first_diff = None
    for c in cols:
        a = orig[c].to_numpy(zero_copy_only=False).astype(float)[o_rows]
        b = rep[c].to_numpy(zero_copy_only=False).astype(float)[r_rows]
        ok = np.isfinite(a) & np.isfinite(b)
        d = np.abs(a - b)
        rel = np.where(ok, d / np.maximum(np.abs(a), 1e-300), 0.0)
        bad = np.flatnonzero(ok & (d > 0))
        if bad.size:
            t0 = float(common[bad[0]])
            worst.append({"column": c, "first_time": t0, "max_rel": float(rel.max()),
                          "n_ticks_differ": int(bad.size)})
            if first_diff is None or t0 < first_diff:
                first_diff = t0
    worst.sort(key=lambda x: x["first_time"])
    if not cols:
        return {"compared": False, "reason": "no listener columns shared by the original and the replay: comparison not possible"}
    return {
        "compared": True, "against": kind, "columns": len(cols), "ticks": int(len(common)),
        "original_end": float(ot.max()), "replay_end": float(rt.max()),
        "identical": not worst and float(ot.max()) == float(rt.max()),
        "first_difference_time": first_diff, "differences": worst[:10],
    }


def _parquet_generation(root: Path, generation: int):
    """(table, files) of one generation of a parquet lineage (any agent)."""
    files = sorted(Path(root).glob(f"**/history/**/generation={generation}/agent_id=*/*.pq"))
    if not files:
        return None, []
    import pyarrow.parquet as pq
    cols = sorted(set.intersection(*[_scalar_columns(pq.read_schema(f)) for f in files]))
    return _read(files, ["global_time"] + [c for c in cols if c != "global_time"]), files


def replay_workbench_run(a) -> None:
    """Replay generation ``a.generation`` of a run the workbench launched (a study baseline or
    variant, run by the workbench's own child script): the composite rebuilt from the run's
    manifest exactly as the child builds it (the registered generator with the run's
    parameters, the run's readouts as emit paths), run by the same multigen loop into a store
    of the replay's own, from the start -- a workbench run keeps no state between generations --
    with the recorder attached for generation N only. Then compared with the original store."""
    import shutil
    import sqlite3

    from viva_wholecell_explorer import stores
    from viva_wholecell_explorer.ledger import Recording, _atomic_write_json
    from viva_wholecell_explorer.replays import code_of, env_names_read, explorer_code
    con = sqlite3.connect(f"file:{a.workbench_db}?mode=ro", uri=True)
    try:
        row = con.execute("SELECT manifest_json FROM runs_meta WHERE run_id = ?", (a.workbench_run,)).fetchone()
    finally:
        con.close()
    if not row or not row[0]:
        raise SystemExit(f"{a.workbench_run}: no workbench record in {a.workbench_db}")
    man = json.loads(row[0])
    out = Path(a.out)
    if (out / "meta.json").exists():
        raise SystemExit(f"{out} already holds a recorded run")
    original = Path(a.run)
    if original.suffix != ".zarr":
        raise SystemExit("only workbench runs written to a zarr store (the xarray emitter) can be replayed yet")
    code_root = Path(a.code) if a.code else _model_root()
    env_used = apply_recorded_env({}, env_names_read(code_root, []))   # the workbench records no settings
    from process_bigraph import Composite
    from process_bigraph.composite_generator import (_REGISTRY, apply_core_extensions, build_generator,
                                                     discover_generators)
    from vivarium_workbench.lib import composite_runs as cr

    from v2ecoli.core import build_core
    from v2ecoli.library.xarray_run import run_multigen_xarray, view_from_emit_paths
    spec = man["spec_id"]
    if spec not in _REGISTRY:
        discover_generators()
    entry = _REGISTRY[spec]
    core = apply_core_extensions(entry, build_core())
    overrides = {k: v for k, v in (man.get("params") or {}).items() if k != "n_steps"}
    built_with = dict(overrides)
    if a.cache_dir and "cache_dir" not in overrides:
        # the workbench ran from its workspace root, where the composite's default cache path
        # resolved; the replay runs from the run's code folder, so it is given that same cache
        built_with["cache_dir"] = str(Path(a.cache_dir).resolve())
    doc = build_generator(entry, overrides=built_with)
    state = doc.get("state", doc) if isinstance(doc, dict) else doc
    emit_paths = man.get("emit_paths") or []
    if emit_paths:
        state = cr.inject_emitter_for_declared_paths(state, emit_paths)
    composite = Composite({"state": state}, core=core)
    rt = man.get("runtime") or {}
    steps = int(man.get("n_steps") or 0)
    N = a.generation
    # the recorder follows the cell the loop follows: "0", then after each division the first
    # surviving id ending in "0" (as run_multigen_xarray picks it)
    real_run, st = composite.run, {"gen": 1, "follow": "0", "rec": None, "done": 0.0}
    st["ids"] = set(((composite.state or {}).get("agents") or {}).keys())

    def run(interval, *aa, **kk):
        if st["rec"] is None and st["gen"] == N:
            st["rec"] = Recording(composite, agent_id=st["follow"])
            st["rec"].__enter__()
        r = st["rec"] if st["rec"] is not None and not st["rec"].divided else None
        try:
            res = real_run(interval, *aa, **kk)
        except Exception:
            if r:
                r.rec.flush_batch()
            raise
        st["done"] += interval
        ids = set(((composite.state or {}).get("agents") or {}).keys())
        if ids - st["ids"] or len(ids) > len(st["ids"]):       # a division, as the loop detects it
            if r:
                r.division(st["done"])
            surv = sorted(ids)
            st["follow"] = next((i for i in surv if i.endswith("0")), surv[0] if surv else None)
            st["gen"] += 1
        elif r:
            r.checkpoint(st["done"])
        st["ids"] = ids
        return res

    composite.run = run
    store = out / "store.zarr"
    out.mkdir(parents=True, exist_ok=True)
    md = {"experiment_id": out.name, "variant": 0, "lineage_seed": 0, "time_step": 1.0, "max_duration": float(steps)}
    print(f"replaying workbench run {a.workbench_run} generation {N} (from the start) -> {out}", flush=True)
    try:
        run_multigen_xarray(composite, store_path=str(store), view=view_from_emit_paths(emit_paths),
                            metadata_base=md, max_steps=steps, max_generations=N,
                            single_daughters=bool(rt.get("single_daughters")))
    finally:
        if st["rec"] is not None:
            st["rec"].__exit__(None, None, None)
    if st["rec"] is None:
        raise SystemExit(f"the run never reached generation {N}")
    # both stores converted the same way, to the Explorer's parquet layout, then compared
    conv, tmp = out / "parquet", out / ".original"
    conv.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(parents=True, exist_ok=True)
    # columns named by listener as the Explorer names them, from the run's own emit paths
    # ("listeners/mass/dry_mass" -> listeners__mass__dry_mass)
    fl = stores.field_listener_map([{"column": p.split("/")[-1], "listener": p.split("/")[-2]}
                                    for p in emit_paths if p.startswith("listeners/") and p.count("/") == 2])
    for g in stores.zarr_lineages(store):
        stores.convert_zarr_lineage(g, conv, fl)
    orig_groups = stores.zarr_lineages(original)
    for g in orig_groups:
        stores.convert_zarr_lineage(g, tmp, fl)
    orig, _ = _parquet_generation(tmp, N)
    _, files = _parquet_generation(conv, N)
    check = compare_with(orig, "the workbench run's zarr store", files)
    shutil.rmtree(tmp, ignore_errors=True)
    meta = st["rec"].finish(
        out, cache_dir=Path(a.cache_dir or "out/cache"), seed=0, generation=N, agent_id=st["rec"].rec.agent_id,
        duration=float(steps), parquet_dir=conv,
        extra_meta={"replay": {"source_run": str(Path(a.lineage).resolve()) if a.lineage else str(original),
                               "experiment_id": a.workbench_run, "generation": N,
                               "started_from": "the start of the lineage" + ("" if N == 1 else " (generation 1 re-simulated, not recorded)" if N == 2
                                                              else f" (generations 1–{N - 1} re-simulated, not recorded)"),
                               "lineage_seed": 0, "perturbations": {},
                               "code": code_of(a.code) if a.code else explorer_code(),
                               "source_commit": (man.get("code_version") or {}).get("git_sha"),
                               "check": check,
                               "config": {"env": env_used, "mode": "exact" if a.code else "today",
                                          "cache_check_skipped": os.environ.get("V2ECOLI_SKIP_CACHE_VERIFY") == "1",
                                          "perturbations": {},
                                          "runner": {"from": "workbench", "spec_id": spec, "params": overrides,
                                                     "cache_dir_given": built_with.get("cache_dir") if "cache_dir" not in overrides else None,
                                                     "steps": steps, "max_generations": rt.get("max_generations"),
                                                     "emit_paths": emit_paths, "run_id": a.workbench_run,
                                                     "db": str(a.workbench_db)}}}})
    _atomic_write_json(out / "meta.json", meta)
    print(json.dumps(check, indent=2))


def replay_workflow_branch(a) -> None:
    """Replay generation ``a.generation`` of one branch of a v2ecoli-workflow sweep: the
    branch's lineage node rebuilt from the sweep's launch record (workflow_config.json) by the
    run's own workflow code (expand_branches + the meta-composite's lineage node), alone, for
    generations 0..N, into the replay's folder; the workflow's own core and tick loop run it,
    and the recorder attaches to the cell's composite when generation N is built. The sweep
    keeps no state between generations, so the earlier ones run again first, unrecorded."""
    from process_bigraph import Composite

    from viva_wholecell_explorer.ledger import Recording, _atomic_write_json
    from viva_wholecell_explorer.replays import code_of, explorer_code
    from v2ecoli.core import build_core
    from v2ecoli.workflow.lineage import LineageProcess
    from v2ecoli.workflow.meta_composite import _branch_key, _lineage_node, register_workflow_processes
    from v2ecoli.workflow.variants import expand_branches
    root = Path(a.workflow_root)
    rec = json.loads((root / "workflow_config.json").read_text(encoding="utf-8"))
    rid = json.loads((root / "run_identity.json").read_text(encoding="utf-8")) if (root / "run_identity.json").exists() else {}
    config = dict(rec["config"])
    variant, seed = (int(x) for x in a.branch.split(":"))
    spec = next((b for b in expand_branches(config) if b.variant_index == variant and b.seed == seed), None)
    if spec is None:
        raise SystemExit(f"the sweep's config has no branch variant={variant} seed={seed}")
    out = Path(a.out)
    if (out / "meta.json").exists():
        raise SystemExit(f"{out} already holds a recorded run")
    N = a.generation
    env_used = apply_recorded_env({"run_identity": rid})      # already set at start (replays.replay_settings)
    if a.cache_dir:
        config["cache_dir"] = str(Path(a.cache_dir).resolve())
    # the sweep's own branch, changed only in how far it runs and where it writes
    config.update(generations=N + 1, out_dir=str(out / "parquet"), analysis_options={})
    node = _lineage_node(spec, config)
    doc = {"state": {"global_time": 0.0, "branches": {_branch_key(spec): node}},
           "skip_initial_steps": True, "sequential_steps": False}
    st = {"rec": None, "last": None}
    built = LineageProcess._build_generation

    def build(self):
        built(self)
        if self._generation == N and st["rec"] is None:
            comp = self._composite
            r = st["rec"] = Recording(comp, agent_id="0")
            r.__enter__()
            real_run, st["last"] = comp.run, r.start_s

            def run(interval, *aa, **kk):
                res = real_run(interval, *aa, **kk)
                if r.divided:
                    return res
                agents = (comp.state or {}).get("agents") or {}
                if set(agents) != {"0"}:              # the cell divided (or is gone): this generation ends
                    r.division(float(comp.state.get("global_time", 0.0)) - r.start_s)
                    return res
                now = float(comp.state.get("global_time", 0.0))
                if now - st["last"] >= 60 - 1e-9:      # a checkpoint a minute, as the other replays take them
                    r.checkpoint(now - r.start_s)
                    st["last"] = now
                return res
            comp.run = run

    LineageProcess._build_generation = build
    core = build_core()
    register_workflow_processes(core)
    composite = Composite(doc, core=core)
    dt = float(config.get("time_step", 1.0))
    print(f"replaying {spec.variant_name} (variant {variant}, seed {seed}) generation {N} of the sweep in {root} "
          f"(from the start) -> {out}", flush=True)
    branches = lambda: (composite.state.get("branches") or {}).values()    # noqa: E731
    try:
        while not all(b.get("complete") for b in branches()):
            composite.run(dt)
    finally:
        if st["rec"] is not None:
            st["rec"].__exit__(None, None, None)
    if st["rec"] is None:
        raise SystemExit(f"the branch never reached generation {N}")
    agent = "0" * (N + 1)                               # the workflow's phylogeny id for generation N
    # the original lineage folder is already inside history/; the replay's output folder holds
    # history/ and configuration/ side by side (both partitioned by generation and agent)
    o_files = sorted(Path(a.run).glob(f"**/generation={N}/agent_id={agent}/*.pq"))
    r_files = sorted((out / "parquet").glob(f"**/history/**/generation={N}/agent_id={agent}/*.pq"))
    orig = None
    if o_files:
        import pyarrow.parquet as pq
        cols = set.intersection(*[_scalar_columns(pq.read_schema(f)) for f in o_files])
        orig = _read(o_files, ["global_time"] + sorted(cols))
    check = compare_with(orig, "the sweep's own output", r_files)
    meta = st["rec"].finish(
        out, cache_dir=Path(config.get("cache_dir", "out/cache")), seed=seed, generation=N, agent_id=agent,
        duration=float(config.get("max_duration_per_gen", 3600.0)), parquet_dir=out / "parquet",
        extra_meta={"replay": {"source_run": str(Path(a.run).resolve()), "experiment_id": config.get("experiment_id"),
                               "generation": N,
                               "started_from": "the start of the branch" + ("" if N == 0 else " (generation 0 re-simulated, not recorded)"
                                                                          if N == 1 else f" (generations 0–{N - 1} re-simulated, not recorded)"),
                               "lineage_seed": seed, "perturbations": dict(spec.overrides),
                               "code": code_of(a.code) if a.code else explorer_code(),
                               "source_commit": (rid.get("code") or {}).get("commit"),
                               "check": check,
                               "config": {"env": env_used, "mode": "exact" if a.code else "today",
                                          "cache_check_skipped": os.environ.get("V2ECOLI_SKIP_CACHE_VERIFY") == "1",
                                          "perturbations": dict(spec.overrides),
                                          "runner": {"from": "workflow", "branch": spec.variant_name,
                                                     "variant": variant, "seed": seed, "record": str(root / "workflow_config.json"),
                                                     "argv": rec.get("argv")}}}})
    _atomic_write_json(out / "meta.json", meta)
    print(json.dumps(check, indent=2))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="a multigen runner output dir (has gen_dills/ and *_summary.json), "
                    "or with --workbench-run the workbench run's zarr store")
    ap.add_argument("--workbench-db", default=None, help="the study runs.db holding a workbench-launched run")
    ap.add_argument("--workbench-run", default=None, help="that run's run_id: replay it from the workbench's record")
    ap.add_argument("--lineage", default=None, help="the Explorer's lineage folder for the run (labels the replay)")
    ap.add_argument("--workflow-root", default=None, help="a v2ecoli-workflow sweep's folder (its workflow_config.json)")
    ap.add_argument("--branch", default=None, help="with --workflow-root: VARIANT:SEED of the branch to replay")
    ap.add_argument("--generation", type=int, required=True)
    ap.add_argument("--out", default=None, help="default out/browser/runs/<run>_g<N>")
    ap.add_argument("--chunk", type=float, default=60.0, help="seconds between closure checks")
    ap.add_argument("--code", default=None,
                    help="replay with this folder's model code (the run's own commit), not this checkout's")
    ap.add_argument("--cache-dir", default=None,
                    help="the lineage's cache, if its recorded (relative) cache_dir is not under the cwd -- "
                         "e.g. a lineage run from another worktree")
    ap.add_argument("--check-only", action="store_true",
                    help="re-run only the comparison against the original for an existing replay")
    a = ap.parse_args(argv)
    if a.workflow_root:
        if not (a.out and a.branch):
            raise SystemExit("--out and --branch are required with --workflow-root")
        return replay_workflow_branch(a)
    if a.workbench_run:
        if not a.out:
            raise SystemExit("--out is required with --workbench-run")
        return replay_workbench_run(a)

    from viva_wholecell_explorer.ledger import _atomic_write_json
    from viva_wholecell_explorer.replays import code_of, explorer_code

    run_dir = Path(a.run)
    cfg = run_config(run_dir)
    if a.cache_dir:
        cfg["cache_dir"] = a.cache_dir
    else:                                   # relative to the run's workspace, as the runner wrote it
        cfg["cache_dir"] = str(resolve_run_path(cfg["cache_dir"], run_dir))
    out = Path(a.out or f"out/browser/runs/{run_dir.name}_g{a.generation}")
    if a.check_only:
        meta = json.loads((out / "meta.json").read_text(encoding="utf-8"))
        meta.setdefault("replay", {})["check"] = check = compare(run_dir, cfg, a.generation, out / "parquet")
        _atomic_write_json(out / "meta.json", meta)
        print(json.dumps(check, indent=2))
        return
    from viva_wholecell_explorer.replays import env_names_read, launch_of   # the Explorer's own, not the run's
    code_root = Path(a.code) if a.code else _model_root()
    launch = launch_of(run_dir, cfg, root=code_root)
    if launch.get("error"):
        raise SystemExit(f"can't replay: the run's own runner can't be identified: {launch['error']}")
    if launch.get("recipe") and launch["problems"] and a.code:
        raise SystemExit("can't replay exactly: the study's launch recipe disagrees with what the run recorded: "
                         + "; ".join(launch["problems"]))
    rcp = launch.get("recipe")
    # before any model code reads the environment; "read": the names the run's own code reads
    env_used = apply_recorded_env(cfg, env_names_read(code_root, [launch["script"]]),
                                  rcp["env"] if rcp else None)
    if (out / "meta.json").exists():
        raise SystemExit(f"{out} already holds a recorded run")
    rec, what = run_with_runner(run_dir, cfg, a.generation, out, code_root, launch)
    start = what["started_from"]
    # the medium the runner gave the cell, against the saved state it started from (what the cell had)
    had = saved_media(start) if start != "cache" else None
    media = {"media": what.get("media"), "saved_state_media": had,
             "media_matches_saved_state": None if had is None or what.get("media") is None
             else had == what["media"]}
    print(f"replayed {run_dir.name} generation {a.generation} (from {start}) -> {out}")
    meta = rec.finish(
        out, cache_dir=cfg["cache_dir"], seed=int(cfg["seed"]), generation=a.generation,
        agent_id="0" * a.generation, duration=float(cfg.get("max_min", 200)) * 60, parquet_dir=out / "parquet",
        extra_meta={"replay": {"source_run": str(run_dir.resolve()), "experiment_id": cfg["experiment_id"],
                               "generation": a.generation, "started_from": start,
                               "lineage_seed": int(cfg["seed"]),
                               "perturbations": cfg.get("perturbations") or {},
                               # the code this replay ran with (worktree, branch, commit, uncommitted
                               # model edits), and the commit that made the original run
                               "code": code_of(a.code) if a.code else explorer_code(),
                               "source_commit": ((cfg.get("run_identity") or {}).get("code") or {}).get("commit"),
                               # what it was configured with, and where each came from
                               "config": {"env": env_used, **media,
                                          "mode": "exact" if a.code else "today",
                                          # the run's own runner, and the command it was given
                                          "runner": {**{k: what[k] for k in ("argv", "passed", "unrecorded", "left_out", "from")},
                                                     "recipe": ({k: rcp[k] for k in ("study", "name", "file")} if rcp else None)},
                                          # the model's cache check, skipped for this replay (and why)
                                          "cache_check_skipped": os.environ.get("V2ECOLI_SKIP_CACHE_VERIFY") == "1",
                                          "perturbations": cfg.get("perturbations") or {}}}})
    check = compare(run_dir, cfg, a.generation, out / "parquet")
    meta["replay"]["check"] = check
    _atomic_write_json(out / "meta.json", meta)
    print(json.dumps(check, indent=2))


if __name__ == "__main__":
    main()
