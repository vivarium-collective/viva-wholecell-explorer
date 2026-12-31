"""Replaying a generation from the Explorer, and the workbench card's rows.

No simulation runs here: the job runner is checked for what it refuses, and the
card for the rows it builds from a fake lineage + replay on disk.
"""
from __future__ import annotations

import pytest

import json
import sqlite3
import sys
from pathlib import Path

from viva_wholecell_explorer import replays
from viva_wholecell_explorer.server import lineage_info



def _lineage(root: Path, name="lin_s0", gens=3) -> Path:
    d = root / "out" / name
    (d / "gen_dills").mkdir(parents=True)
    for g in range(1, gens):
        (d / "gen_dills" / f"gen{g}.dill").write_bytes(b"")
    (d / f"{name}_summary.json").write_text(json.dumps({
        "generations_completed": gens,
        "run_config": {"experiment_id": name, "seed": 0, "start_gen": 1, "generations": gens,
                       "run_identity": {"code": {"commit": "0" * 40}}},
        "gens": [{"gen": g, "duration_min": 40.0 + g, "wall_seconds": 200.0, "divided": True}
                 for g in range(1, gens + 1)]}))
    return d


def _replay(root: Path, lineage: Path, gen: int, identical=True) -> Path:
    r = root / "out" / "browser" / "runs" / f"{lineage.name}_g{gen}"
    r.mkdir(parents=True)
    (r / "meta.json").write_text(json.dumps({
        "cache_dir": "out/cache", "generation": gen,
        "replay": {"source_run": str(lineage.resolve()), "experiment_id": lineage.name, "generation": gen,
                   "check": {"compared": True, "identical": identical}}}))
    return r


class _Run:
    def __init__(self, path):
        self.name = path.name
        self.meta = json.loads((path / "meta.json").read_text())


def test_lineage_lists_generation_lengths_and_the_code_check(tmp_path):
    lin = _lineage(tmp_path)
    info = lineage_info(lin, {})
    assert info["replayable"] == [1, 2, 3]
    assert [g["gen"] for g in info["gens"]] == [1, 2, 3]
    # a commit this checkout does not have: the page says it cannot tell
    assert info["code"]["run_commit"] == "0" * 40 and info["code"]["same"] is None
    assert info["code"].get("unknown_commit")


def test_code_check_ignores_the_explorer_itself():
    head = replays._git("rev-parse", "HEAD").strip()
    c = replays.code_check(head)
    assert c["explorer_commit"] == head
    assert not any(n.startswith("viva_wholecell_explorer/") for n in c["changed"])


@pytest.mark.needs_model
def test_replay_refuses_what_it_cannot_do(tmp_path):
    lin = _lineage(tmp_path)
    jobs = replays.ReplayJobs(tmp_path / "out" / "browser" / "runs")
    done = _replay(tmp_path, lin, 2)
    info = lineage_info(lin, {done.name: _Run(done)})
    assert jobs.start(info, 7)[1] == 400                    # no saved state before it
    assert jobs.start(info, 2)[1] == 409                    # already replayed
    finished = jobs.out_dir(lin, 3)                          # finished but not listed: never overwritten
    finished.mkdir(parents=True)
    (finished / "meta.json").write_text("{}")
    body, status = jobs.start(info, 3)
    assert status == 409 and "already exists" in body["error"]
    assert jobs.start({"is_lineage": False}, 1)[1] == 400
    assert jobs.status() == {"state": "idle"}               # nothing was started


def test_an_unfinished_replay_folder_does_not_block_a_retry(tmp_path, monkeypatch):
    lin = _lineage(tmp_path)
    jobs = replays.ReplayJobs(tmp_path / "out" / "browser" / "runs")
    partial = jobs.out_dir(lin, 3)
    (partial / "parquet").mkdir(parents=True)               # stopped before the recorder wrote meta.json
    real_popen = replays.subprocess.Popen

    class _Proc:
        pid = 1

        def wait(self):
            return 1
    monkeypatch.setattr(replays.subprocess, "Popen",
                        lambda cmd, **kw: _Proc() if "--generation" in cmd else real_popen(cmd, **kw))
    monkeypatch.setattr(replays, "model_python", lambda repo=None: sys.executable)
    body, status = jobs.start(lineage_info(lin, {}), 3)
    assert status == 202, body
    assert not (partial / "parquet").exists()



def test_a_stale_cache_is_replayed_with_its_difference_recorded(tmp_path, monkeypatch):
    """Stale is information, not a refusal: an old cache is how a model before
    a change is compared with after. The replay loads it with the model's own
    switch (V2ECOLI_SKIP_CACHE_VERIFY) and keeps what differed."""
    lin = _lineage(tmp_path)
    stale = {"cache": "x", "fresh": False, "reason": "inputs_hash mismatch",
             "differences": [{"path": "v2ecoli/a.py", "change": "changed"}]}
    seen = {}

    class _Proc:
        pid = 1

        def wait(self):
            return 1

    real_popen = replays.subprocess.Popen

    def fake_popen(cmd, **kw):
        if "--generation" not in cmd:                 # git, for the code check
            return real_popen(cmd, **kw)
        seen["env"], seen["cmd"] = kw["env"], cmd
        return _Proc()
    monkeypatch.setattr(replays.subprocess, "Popen", fake_popen)
    monkeypatch.setattr(replays, "model_python", lambda repo=None: sys.executable)
    info = lineage_info(lin, {})
    # the launch runs on a thread once start() returns; here, by hand
    launches = []
    monkeypatch.setattr(replays.threading, "Thread",
                        lambda target, args=(), daemon=None: type("T", (), {"start": lambda self: launches.append((target, args))})())
    jobs = replays.ReplayJobs(tmp_path / "runs")
    body, status = jobs.start(dict(info, cache_check=stale), 2)
    assert status == 202, body
    target, args = launches.pop(0)
    target(*args)
    assert seen["env"].get("V2ECOLI_SKIP_CACHE_VERIFY") == "1"
    assert jobs.job["cache_check"] == stale
    # a fresh cache keeps the check on
    jobs.job = None
    monkeypatch.delenv("V2ECOLI_SKIP_CACHE_VERIFY", raising=False)
    jobs.start(dict(info, cache_check={"cache": "x", "fresh": True}), 3)
    target, args = launches.pop(0)
    target(*args)
    assert "V2ECOLI_SKIP_CACHE_VERIFY" not in seen["env"]


@pytest.mark.needs_model
def test_a_missing_cache_is_refused(tmp_path):
    lin = _lineage(tmp_path)
    cc = replays.cache_check(str(tmp_path / "nope"))
    assert cc["fresh"] is False and cc["missing"]
    body, status = replays.ReplayJobs(tmp_path / "runs").start(dict(lineage_info(lin, {}), cache_check=cc), 2)
    assert status == 409 and "model build missing" in body["error"]


def test_the_run_menu_lists_lineages(tmp_path, monkeypatch):
    from viva_wholecell_explorer import server
    from viva_wholecell_explorer.server import discover_lineages
    monkeypatch.setattr(server, "SEEN_LINEAGES", set())     # lineages other tests opened by path
    lin = _lineage(tmp_path)
    done = _replay(tmp_path, lin, 2)
    got = discover_lineages([tmp_path / "out"], {done.name: _Run(done)})
    assert [(x["name"], x["generations"], x["replayed"]) for x in got] == [("lin_s0", 3, [2])]


def test_a_runs_relative_paths_resolve_in_its_own_workspace(tmp_path, monkeypatch):
    # the runner wrote out/... relative to its workspace; the Explorer may run in another one
    from viva_wholecell_explorer.replays import resolve_run_path
    ws = tmp_path / "their_workspace"
    run = ws / "out" / "run_b"
    (ws / "out" / "run_a" / "gen_dills").mkdir(parents=True)
    (ws / "out" / "run_a" / "gen_dills" / "gen8.dill").write_text("x")
    run.mkdir(parents=True)
    monkeypatch.chdir(tmp_path)                                     # the Explorer's own folder: elsewhere
    got = resolve_run_path("out/run_a/gen_dills/gen8.dill", run)
    assert got == (ws / "out" / "run_a" / "gen_dills" / "gen8.dill").resolve() and got.exists()
    assert not resolve_run_path("out/gone.dill", run).exists()      # not anywhere: returned as given


def test_a_resumed_runs_first_generation_needs_its_starting_state(tmp_path, monkeypatch):
    import json as _json
    from viva_wholecell_explorer import server
    monkeypatch.setattr(server, "run_registry", lambda wait=True: [])
    d = tmp_path / "out" / "resumed"
    (d / "gen_dills").mkdir(parents=True)
    (d / "gen_dills" / "gen5.dill").write_text("x")
    (d / "resumed_summary.json").write_text(_json.dumps({"generations_completed": 2, "run_config": {
        "experiment_id": "resumed", "seed": 0, "start_gen": 5, "resume_dill": "out/earlier/gen_dills/gen4.dill"},
        "gens": [{"gen": 5, "duration_min": 50.0, "divided": True}, {"gen": 6, "duration_min": 50.0, "divided": True}]}))
    info = server.lineage_info(d, {})
    assert info["replayable"] == [6]                                # 6 from gen5.dill; 5's start is gone
    assert info["start_state_missing"] == "out/earlier/gen_dills/gen4.dill"
    (tmp_path / "out" / "earlier" / "gen_dills").mkdir(parents=True)
    (tmp_path / "out" / "earlier" / "gen_dills" / "gen4.dill").write_text("x")
    assert server.lineage_info(d, {})["replayable"] == [5, 6]       # there again: replayable


def test_relative_paths_stop_at_the_runs_own_workspace(tmp_path, monkeypatch):
    from viva_wholecell_explorer.replays import resolve_run_path
    (tmp_path / "out" / "cache").mkdir(parents=True)                # someone else's, above the workspace
    ws = tmp_path / "projects" / "mine"
    (ws / "out" / "run").mkdir(parents=True)
    (ws / "workspace.yaml").write_text("")
    monkeypatch.chdir(ws)
    assert not resolve_run_path("out/cache", ws / "out" / "run").exists()     # not the one above it


def test_deleting_a_replay_removes_its_folder_and_log_and_nothing_else(tmp_path):
    """The run page's Delete: only a finished replay directly in the runs folder,
    never a recording, a path outside it, or the replay still running."""
    lin = _lineage(tmp_path)
    runs = tmp_path / "out" / "browser" / "runs"
    rep = _replay(tmp_path, lin, 2)
    (rep / "ledger.npz").write_bytes(b"x" * 1000)
    (runs / replays.LOG_DIR).mkdir()
    log = runs / replays.LOG_DIR / f"{rep.name}.log"
    log.write_text("t=1s")
    rec = runs / "a_recording"
    rec.mkdir()
    (rec / "meta.json").write_text(json.dumps({"cache_dir": "out/cache"}))
    jobs = replays.ReplayJobs(runs)

    for name in ("", "../out", ".replay_logs", "a/b"):
        assert jobs.delete(name)[1] == 400, name
    assert jobs.delete("not_there")[1] == 404
    body, status = jobs.delete("a_recording")
    assert status == 400 and "recording" in body["error"] and rec.exists()

    jobs.job = {"state": "running", "name": rep.name}
    assert jobs.delete(rep.name)[1] == 409 and rep.exists()

    jobs.job = {"state": "done", "name": rep.name}
    body, status = jobs.delete(rep.name)
    assert status == 200 and body["freed_bytes"] >= 1000
    assert not rep.exists() and not log.exists() and rec.exists() and lin.exists()
    assert jobs.job is None                        # the finished job no longer offers it


def test_a_run_whose_folder_is_gone_leaves_the_list_and_its_caches(tmp_path):
    """The run list only used to add runs: one deleted by hand stayed listed (and
    its cached replies served) until a restart."""
    from viva_wholecell_explorer.server import Handler, RunRegistry
    from viva_wholecell_explorer.run_view import RunLedger

    class _Ledger:                                  # stands in for a RunLedger on disk
        version = 3

        def __init__(self, d):
            self.dir, self.name, self.meta = d, d.name, json.loads((d / "meta.json").read_text())

    lin = _lineage(tmp_path)
    keep, gone = _replay(tmp_path, lin, 1), _replay(tmp_path, lin, 2)
    reg = RunRegistry()
    reg._add([_Ledger(keep), _Ledger(gone)])
    Handler._cell_cache[gone.name] = "old"
    Handler._lin_cache[("forks", gone.name)] = "old"
    Handler._cell_cache[keep.name] = "kept"
    try:
        import shutil
        shutil.rmtree(gone)
        reg.refresh()
        assert gone.name not in reg and keep.name in reg
        assert gone.name not in Handler._cell_cache and ("forks", gone.name) not in Handler._lin_cache
        assert Handler._cell_cache[keep.name] == "kept"
    finally:
        Handler._cell_cache.pop(keep.name, None)
    assert RunLedger                                 # the real class the stand-in mimics


def test_replays_asked_for_while_one_runs_wait_in_a_queue(tmp_path, monkeypatch):
    """One replay at a time: another asked for meanwhile is queued (not refused, if asked to
    queue), never twice, can be taken out, and starts by itself when the running one ends."""
    lin = _lineage(tmp_path, gens=5)
    jobs = replays.ReplayJobs(tmp_path / "out" / "browser" / "runs")
    started, waits = [], []

    class _Proc:
        pid = 1

        def __init__(self, gen):
            self.gen = gen

        def wait(self):
            return 1
    info = lineage_info(lin, {})
    monkeypatch.setattr(replays, "model_python", lambda repo=None: sys.executable)
    monkeypatch.setattr(replays.subprocess, "Popen",
                        lambda cmd, **kw: started.append(int(cmd[cmd.index("--generation") + 1])) or _Proc(started[-1]))
    # each launch is run by hand once start() returns (it runs on a thread); the replay then
    # "runs" until its wait is called by hand ("the running replay ends")
    launches = []
    monkeypatch.setattr(replays.threading, "Thread",
                        lambda target, args=(), daemon=None: type("T", (), {"start": lambda self: launches.append((target, args))})())
    real_wait = replays.ReplayJobs._wait
    monkeypatch.setattr(replays.ReplayJobs, "_wait", lambda self, proc, job: waits.append((real_wait, (self, proc, job))))

    def launch():
        target, args = launches.pop(0)
        target(*args)

    assert jobs.start(info, 2)[1] == 202
    launch()
    assert started == [2]
    assert jobs.start(info, 3)[1] == 409                      # not asked to queue: refused, as before
    body, status = jobs.start(info, 3, queue=True)
    assert status == 202 and body["queued"] == 1
    assert jobs.start(info, 4, queue=True)[0]["queued"] == 2
    assert jobs.start(info, 3, queue=True)[1] == 409          # already queued
    assert jobs.start(info, 2, queue=True)[1] == 409          # the one running
    assert [q["generation"] for q in jobs.status()["queue"]] == [3, 4]

    assert jobs.unqueue(str(lin), 4)[1] == 200
    assert jobs.unqueue(str(lin), 4)[1] == 404
    assert [q["generation"] for q in jobs.status()["queue"]] == [3]

    target, args = waits[-1]                                   # the running replay ends...
    target(*args)
    launch()
    assert started == [2, 3] and jobs.job["generation"] == 3   # ...and the queued one starts
    assert "queue" not in jobs.status()


def test_where_a_replay_differs_reads_both_as_recorded(tmp_path):
    """The whole-cell page's chart: each flagged column from the original (distilled.pq)
    and the replay, at their own recorded times -- nothing aligned or filled."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    lin = _lineage(tmp_path)
    pq.write_table(pa.table({"generation": pa.array([2, 2, 2, 1], pa.int32()), "agent_id": ["00", "00", "00", "0"],
                             "global_time": [0.0, 1.0, 2.0, 0.0],
                             "listeners__mass__dry_mass": [10.0, 11.0, 12.0, 99.0]}), lin / "distilled.pq")
    rep = _replay(tmp_path, lin, 2, identical=False)
    h = rep / "parquet" / "x" / "history" / "generation=2" / "agent_id=00"
    h.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [1.0, 0.0], "listeners__mass__dry_mass": [10.5, 10.0]}), h / "a.pq")
    meta = json.loads((rep / "meta.json").read_text())
    d = replays.replay_vs_original(rep, meta, ["listeners__mass__dry_mass", "not_a_listener"])
    assert d["against"] == "distilled.pq" and [c["column"] for c in d["columns"]] == ["listeners__mass__dry_mass"]
    c = d["columns"][0]
    assert c["original"] == {"t": [0.0, 1.0, 2.0], "v": [10.0, 11.0, 12.0]}     # its own generation only
    assert c["replay"] == {"t": [0.0, 1.0], "v": [10.0, 10.5]}                  # sorted by time, not padded
    assert replays.replay_vs_original(rep, {}, ["listeners__mass__dry_mass"]) == {"error": "not a replay"}


def test_a_missing_cache_is_named_in_the_lineages_own_workspace(tmp_path):
    """A lineage recording ``out/cache-x`` whose cache is gone: the "not on disk" message names
    <workspace>/out/cache-x, not <workspace>/out/out/cache-x (the folder above the lineage)."""
    ws = tmp_path / "ws"
    (ws / "out" / "lin_s0").mkdir(parents=True)
    (ws / "pyproject.toml").write_text("")
    assert replays.resolve_cache("out/cache-x", ws / "out" / "lin_s0") == (ws / "out" / "cache-x").resolve()


def test_a_runs_medium_is_read_from_its_cache_when_its_model_is_gone(tmp_path):
    """The Explorer shows its own model for a run whose model is missing; the run's condition is
    then not the model's. Its cache's metadata.json (save_sim_input) may still say its medium."""
    from viva_wholecell_explorer.server import _cache_media
    c = tmp_path / "cache-succinate"
    assert _cache_media(c) is None                                  # nothing left: unknown
    c.mkdir()
    (c / "metadata.json").write_text(json.dumps({"media_id": "minimal_succinate"}))
    assert _cache_media(c) == "minimal_succinate"


def _replay_script():
    """The replay job, as the Explorer runs it (in the model's environment): the package's own module."""
    from viva_wholecell_explorer import replay_generation
    return replay_generation


def test_a_replay_sets_the_runs_recorded_settings_and_nothing_else(monkeypatch):
    """Settings read from the environment define an arm (RIDA, DnaA, DARS...). A replay sets
    exactly the ones the run recorded, and drops any the Explorer's own environment carries."""
    import os
    m = _replay_script()
    # start from no model settings at all, so a developer's shell (e.g. V2ECOLI_CACHE_DIR) can't add to
    # what the replay drops: the test then controls exactly which settings are present
    for k in [k for k in os.environ if replays.is_model_setting(k)]:
        monkeypatch.delenv(k)
    monkeypatch.setenv("RIDA_RATE_MULTIPLIER", "9")          # left over in the Explorer's environment
    monkeypatch.setenv("V2E_VECOLI_DIR", "/keep/me")         # not an experiment setting: kept
    monkeypatch.delenv("DNAA_AUTOREG_STRENGTH", raising=False)
    used = m.apply_recorded_env({"run_identity": {"env": {"DNAA_AUTOREG_STRENGTH": "0.6"}}},
                                read={"RIDA_RATE_MULTIPLIER", "DNAA_AUTOREG_STRENGTH"})   # what the code reads
    import os
    assert os.environ["DNAA_AUTOREG_STRENGTH"] == "0.6" and "RIDA_RATE_MULTIPLIER" not in os.environ
    assert os.environ["V2E_VECOLI_DIR"] == "/keep/me"
    assert used == {"recorded": True, "from": "run", "applied": {"DNAA_AUTOREG_STRENGTH": "0.6"},
                    "dropped": ["RIDA_RATE_MULTIPLIER"]}
    # nothing recorded: replayed with none (the code defaults), and that is what it says
    assert m.apply_recorded_env({}, read={"DNAA_AUTOREG_STRENGTH"}) == {"recorded": False, "dropped": ["DNAA_AUTOREG_STRENGTH"]}
    assert "DNAA_AUTOREG_STRENGTH" not in os.environ
    # not recorded by the run, but set by the study's launch recipe: the recipe's are set
    used = m.apply_recorded_env({}, recipe_env={"V2ECOLI_DNAA_WIRING": "0"})
    assert used["from"] == "recipe" and os.environ["V2ECOLI_DNAA_WIRING"] == "0"
    # a setting the run's code reads, without a model prefix, is dropped too
    monkeypatch.setenv("PYTHONHASHSEED", "7")
    assert "PYTHONHASHSEED" in m.apply_recorded_env({}, read={"PYTHONHASHSEED"})["dropped"]


def test_a_replay_reads_the_medium_the_saved_state_had(tmp_path):
    """The runner sets the medium as it did in the run; the replay compares it with what the
    saved state it starts from says the cell had."""
    import dill
    m = _replay_script()
    p = tmp_path / "gen2.dill"
    p.write_bytes(dill.dumps({"environment": {"media_id": "minimal_succinate"}, "bulk": []}))
    assert m.saved_media(p) == "minimal_succinate"
    assert m.saved_media(tmp_path / "missing.dill") is None


def test_the_run_page_lists_the_settings_a_run_recorded(tmp_path):
    lin = _lineage(tmp_path)
    summ = next(lin.glob("*_summary.json"))
    d = json.loads(summ.read_text())
    assert lineage_info(lin, {})["recorded_env"] is None                 # none recorded
    d["run_config"]["run_identity"]["env"] = {"RIDA_RATE_PER_MIN": "20.0"}
    summ.write_text(json.dumps(d))
    from viva_wholecell_explorer import lineages
    lineages._META_CACHE.clear()
    assert lineage_info(lin, {})["recorded_env"] == {"RIDA_RATE_PER_MIN": "20.0"}


RUNNER_SRC = """
import argparse
def _run_gen(comp, max_duration, gen_idx):
    pass
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--experiment-id", required=True)
    ap.add_argument("--generations", type=int, default=5)
    ap.add_argument("--max-min", type=float, default=200.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--media", default=None)
    ap.add_argument("--clamp-ppgpp-um", type=float, default=None)
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--dill-dir", default=None)
    ap.add_argument("--resume-dill", default=None)
    ap.add_argument("--start-gen", type=int, default=1)
    ap.add_argument("--perturbation", action="append", default=[])
    ap.add_argument("--study-dir", default=None)
    ap.add_argument("--spec-id", default=None)
    ap.add_argument("--dry-run", action="store_true")
"""


def test_the_runners_options_are_read_from_its_source():
    o = replays.runner_options(RUNNER_SRC)
    assert o["_run_gen"] is True
    assert o["--clamp-ppgpp-um"] == {"dest": "clamp_ppgpp_um", "flag": False, "append": False, "default": None}
    assert o["--max-min"]["default"] == 200.0 and o["--perturbation"]["append"] is True
    assert o["--fast"]["flag"] is True
    assert replays.runner_options("not python (") == {}


def test_a_replay_runs_the_runners_own_command_for_one_generation(tmp_path):
    """One generation from the saved state before it, into the replay's folders, with the
    run's seed, perturbations and time limit; options the run recorded are passed, the ones it
    didn't are named, and the ones that file a run in a study are left out."""
    lin = _lineage(tmp_path, gens=4)
    cfg = {"seed": 2, "start_gen": 1, "max_min": 150.0, "perturbations": {"TU00259[c]": 0.0017},
           "media": "minimal_succinate", "fast": True, "study_dir": "studies/x"}
    out = tmp_path / "runs" / "lin_s0_g3"
    argv, what = replays.runner_command(cfg, replays.runner_options(RUNNER_SRC), run_dir=lin,
                                        generation=3, out=out, cache="/c")
    pairs = dict(zip(argv[::2], argv[1::2]))
    assert pairs["--generations"] == "1" and pairs["--start-gen"] == "3" and pairs["--seed"] == "2"
    assert pairs["--max-min"] == "150.0" and pairs["--cache-dir"] == "/c"
    assert pairs["--resume-dill"] == str((lin / "gen_dills" / "gen2.dill").resolve())
    assert pairs["--out-dir"] == str(out / "parquet") and pairs["--dill-dir"] == str(out / "gen_dills")
    assert pairs["--experiment-id"] == "lin_s0_g3"           # never the run's: its default paths are the run's
    assert pairs["--perturbation"] == "TU00259[c]=0.0017"
    assert pairs["--media"] == "minimal_succinate" and "--fast" in argv
    assert "--study-dir" not in argv and "--spec-id" not in argv
    assert what["unrecorded"] == ["--clamp-ppgpp-um"]
    assert what["passed"] == {"--media": "minimal_succinate", "--fast": True}
    assert set(what["left_out"]) == {"--study-dir", "--spec-id", "--dry-run"}


def test_the_first_generation_starts_where_the_run_did(tmp_path):
    lin = _lineage(tmp_path)
    o = replays.runner_options(RUNNER_SRC)
    argv, what = replays.runner_command({"seed": 0}, o, run_dir=lin, generation=1, out=tmp_path / "r", cache="/c")
    assert "--resume-dill" not in argv and what["started_from"] == "cache"
    (tmp_path / "start.dill").write_bytes(b"")
    argv, _ = replays.runner_command({"seed": 0, "resume_dill": str(tmp_path / "start.dill")}, o,
                                     run_dir=lin, generation=1, out=tmp_path / "r", cache="/c")
    assert argv[argv.index("--resume-dill") + 1] == str((tmp_path / "start.dill").resolve())


def test_a_runner_that_cannot_resume_a_generation_is_refused(tmp_path):
    import pytest
    lin = _lineage(tmp_path)
    old = RUNNER_SRC.replace('    ap.add_argument("--start-gen", type=int, default=1)\n', "")
    with pytest.raises(ValueError, match="--start-gen"):
        replays.runner_command({"seed": 0}, replays.runner_options(old), run_dir=lin, generation=2,
                               out=tmp_path / "r", cache="/c")
    with pytest.raises(ValueError, match="_run_gen"):
        replays.runner_command({"seed": 0}, replays.runner_options(RUNNER_SRC.replace("_run_gen", "_loop")),
                               run_dir=lin, generation=2, out=tmp_path / "r", cache="/c")
    with pytest.raises(ValueError, match="no saved state"):
        replays.runner_command({"seed": 0}, replays.runner_options(RUNNER_SRC), run_dir=lin, generation=5,
                               out=tmp_path / "r", cache="/c")


def _workspace_with_recipe(tmp_path, args, env=None, name="lin_s0"):
    """A workspace whose study declares the run's launch recipe (canonical_runs)."""
    import yaml
    (tmp_path / "workspace.yaml").write_text("schema_version: 2\nlayout:\n  studies: workspace/studies\n")
    st = tmp_path / "workspace" / "studies" / "s1"
    st.mkdir(parents=True)
    (st / "study.yaml").write_text(yaml.safe_dump({"canonical_runs": [
        {"name": "arm", "script": "scripts/runner.py", "env": env or {}, "args": args}]}))
    return _lineage(tmp_path, name=name, gens=4)


def test_a_runs_launch_recipe_is_found_in_its_study(tmp_path):
    from viva_wholecell_explorer import launch
    lin = _workspace_with_recipe(tmp_path, ["--cache-dir", "out/c", "--experiment-id", "lin_s0", "--seed", "0"],
                                 env={"V2ECOLI_DNAA_WIRING": "0"})
    r = launch.launch_recipe(lin, "lin_s0")
    assert r["study"] == "s1" and r["script"] == "scripts/runner.py" and r["env"] == {"V2ECOLI_DNAA_WIRING": "0"}
    assert launch.launch_recipe(lin, "another_run") is None


def test_a_recipe_that_disagrees_with_the_runs_record_is_named(tmp_path):
    """A recipe is written by hand and can be edited after the run: every option the run
    recorded must match it, and its settings must be the ones the run recorded."""
    from viva_wholecell_explorer import launch
    (tmp_path / "out" / "c").mkdir(parents=True)
    args = ["--cache-dir", "out/c", "--experiment-id", "lin_s0", "--seed", "1", "--max-min", "200",
            "--perturbation", "TU00259[c]=0.5e-3", "--media", "minimal_succinate", "--study-dir", "x"]
    lin = _workspace_with_recipe(tmp_path, args, env={"DNAA_AUTOREG_STRENGTH": "0.5"})
    o = replays.runner_options(RUNNER_SRC)
    rec = launch.launch_recipe(lin, "lin_s0")
    cfg = {"cache_dir": "out/c", "seed": 1, "max_min": 200.0, "perturbations": {"TU00259[c]": 0.0005},
           "experiment_id": "lin_s0", "start_gen": 1, "generations": 5}
    assert launch.check_recipe(rec, o, cfg, {"DNAA_AUTOREG_STRENGTH": "0.5"}, lin) == []
    bad = launch.check_recipe(rec, o, {**cfg, "seed": 2}, {"DNAA_AUTOREG_STRENGTH": "0.6"}, lin)
    assert any(b.startswith("--seed") for b in bad) and any("DNAA_AUTOREG_STRENGTH" in b for b in bad)
    assert launch.check_recipe(rec, o, {**cfg, "perturbations": {}}, None, lin)[0].startswith("perturbations")


def test_a_replay_from_a_recipe_passes_its_args_through(tmp_path):
    """The recipe is the whole command: options the run's record lacks (here --media) are passed,
    the ones a replay sets are replaced, and the study filing is left out."""
    from viva_wholecell_explorer import launch
    (tmp_path / "out" / "c").mkdir(parents=True)
    args = ["--cache-dir", "out/c", "--out-dir", "out/lin_s0", "--experiment-id", "lin_s0", "--generations", "8",
            "--seed", "1", "--media", "minimal_succinate", "--fast", "--study-dir", "workspace/studies/s1"]
    lin = _workspace_with_recipe(tmp_path, args)
    argv, what = replays.runner_command({"seed": 1, "start_gen": 1}, replays.runner_options(RUNNER_SRC), run_dir=lin,
                                        generation=3, out=tmp_path / "r" / "lin_s0_g3", cache="/abs/c",
                                        recipe=launch.launch_recipe(lin, "lin_s0"))
    assert argv.count("--generations") == 1 and argv[argv.index("--generations") + 1] == "1"
    assert argv[argv.index("--cache-dir") + 1] == "/abs/c" and argv[argv.index("--experiment-id") + 1] == "lin_s0_g3"
    assert argv[argv.index("--media") + 1] == "minimal_succinate" and "--fast" in argv
    assert "--study-dir" not in argv
    assert what["from"] == "recipe" and what["unrecorded"] == [] and what["passed"]["--seed"] == "1"


def test_the_runner_is_identified_from_the_runs_record_when_no_recipe_names_it():
    from viva_wholecell_explorer import launch
    other = RUNNER_SRC.replace('ap.add_argument("--seed", type=int, default=0)', "")   # can't take a seed
    scripts = {"scripts/runner.py": RUNNER_SRC + "\n# writes f'{x}_summary.json' with run_config",
               "scripts/other.py": other + "\n# _summary.json run_config",
               "scripts/reader.py": "import json  # reads *_summary.json run_config"}
    cfg = {"seed": 0, "cache_dir": "c", "experiment_id": "x", "generations": 3, "start_gen": 1}
    assert launch.infer_runner(cfg, scripts) == ("scripts/runner.py", ["scripts/runner.py"])
    two = {**scripts, "scripts/copy.py": scripts["scripts/runner.py"]}
    assert launch.infer_runner(cfg, two)[0] is None


def _workbench_study(tmp_path, manifest, run_id="r1"):
    """A workspace with a study whose runs.db holds one workbench-launched run."""
    (tmp_path / "workspace.yaml").write_text("schema_version: 2\nlayout:\n  studies: workspace/studies\n")
    sd = tmp_path / "workspace" / "studies" / "s1"
    sd.mkdir(parents=True)
    con = sqlite3.connect(sd / "runs.db")
    con.execute("CREATE TABLE runs_meta (run_id TEXT PRIMARY KEY, manifest_json TEXT, status TEXT)")
    con.execute("INSERT INTO runs_meta VALUES (?, ?, ?)", (run_id, json.dumps(manifest), "completed"))
    con.commit()
    con.close()
    return {"workspace": str(tmp_path), "study": "s1", "run_id": run_id, "out": str(sd / f"runs.{run_id}.zarr")}


def test_a_workbench_launched_run_is_replayed_from_the_workbenchs_record(tmp_path):
    """A run the workbench launched (a study baseline) carries its full recipe in its runs.db
    manifest; a script run it only registered ("bespoke") does not, and is not treated as one."""
    man = {"spec_id": "v2ecoli.composites.ecoli_baseline.ecoli_baseline", "origin": "study",
           "params": {"n_steps": 300}, "n_steps": 300, "runtime": {"max_generations": 2},
           "emit_paths": ["listeners/mass/dry_mass"], "code_version": {"git_sha": "abc"}}
    rec = replays.workbench_record(_workbench_study(tmp_path, man))
    assert rec["manifest"]["spec_id"].endswith("ecoli_baseline") and rec["status"] == "completed"
    assert rec["db"].endswith("s1/runs.db")
    other = tmp_path / "other"
    other.mkdir()
    assert replays.workbench_record(_workbench_study(other, {**man, "origin": "bespoke"})) is None
    assert replays.workbench_record(None) is None


def test_a_composites_default_is_read_by_its_registered_name(monkeypatch):
    """ecoli_baseline is registered by @composite_generator(name=...) on a function called baseline."""
    src = ('@composite_generator(name="ecoli_baseline")\n'
           'def baseline(core=None, *, cache_dir: str = "out/cache", seed: int = 0):\n    pass\n'
           'def ecoli_baseline(cache_dir="elsewhere"):\n    pass\n')
    monkeypatch.setattr(replays, "_git", lambda *a: src)
    assert replays._generator_default("c", "v2ecoli.composites.ecoli_baseline.ecoli_baseline", "cache_dir") == "out/cache"
    assert replays._generator_default("c", "v2ecoli.composites.ecoli_baseline.ecoli_baseline", "seed") == 0
    assert replays._generator_default("c", "v2ecoli.composites.ecoli_baseline.nothing", "cache_dir") is None


def test_a_lineage_listed_by_a_relative_path_still_finds_its_run(tmp_path, monkeypatch):
    from viva_wholecell_explorer import workbench_runs as wb
    monkeypatch.chdir(tmp_path)
    (tmp_path / "out" / "lin").mkdir(parents=True)
    runs = [{"run_id": "r1", "out": "/elsewhere.zarr", "lineages": ["out/lin"]},
            {"run_id": "r2", "out": "/x.zarr", "lineages": [{"path": "out/other"}]}]
    assert wb.run_for(tmp_path / "out" / "lin", runs)["run_id"] == "r1"
    assert wb.run_for(tmp_path / "out" / "nope", runs) is None


def test_a_run_list_read_before_a_conversion_is_not_kept_after_it(tmp_path, monkeypatch):
    """A store converted while the run list is being read: that read is stale, so it must not be
    cached over the conversion's forget(), or the run reads "not readable" until runs.db changes."""
    from viva_wholecell_explorer import workbench_runs as wb
    wb.forget()
    monkeypatch.setattr(wb, "_sim_rows", lambda ws: (wb.forget(), [])[1])     # a conversion finishes mid-read
    monkeypatch.setattr(wb, "study_runs", lambda ws: [])
    wb.workspace_runs(tmp_path)
    assert wb.cached(tmp_path) is None
    monkeypatch.setattr(wb, "_sim_rows", lambda ws: [])
    wb.workspace_runs(tmp_path)
    assert wb.cached(tmp_path) == []


def test_a_store_still_being_written_is_looked_at_again(tmp_path, monkeypatch):
    from viva_wholecell_explorer import workbench_runs as wb
    wb.forget()
    monkeypatch.setattr(wb, "_sim_rows", lambda ws: [])
    monkeypatch.setattr(wb, "study_runs", lambda ws: [{"run_id": "r", "out": str(tmp_path), "lineages": []}])
    monkeypatch.setattr(wb, "store_state", lambda p: "still being written")
    wb.workspace_runs(tmp_path)
    assert wb.cached(tmp_path) is None


def test_a_replay_starts_with_the_runs_settings_in_its_environment(tmp_path, monkeypatch):
    """Model code reads some settings when it is imported, so a replay's process must start with
    them (as the original did), not have them set from inside it: the run's recorded settings, or
    its recipe's when it recorded none; every other setting the Explorer carries is removed."""
    lin = _lineage(tmp_path)
    s = json.loads(next(lin.glob("*_summary.json")).read_text())
    s["run_config"]["run_identity"]["env"] = {"V2ECOLI_DNAA_WIRING": "1", "V2ECOLI_EMITTER_OUT_DIR": "/x"}
    next(lin.glob("*_summary.json")).write_text(json.dumps(s))
    monkeypatch.setattr(replays, "launch_of", lambda *a, **k: {"script": "scripts/runner.py", "recipe": None})
    monkeypatch.setenv("RIDA_RATE_MULTIPLIER", "9")
    monkeypatch.setattr(replays, "env_names_read", lambda *a, **k: {"RIDA_RATE_MULTIPLIER"})   # the run's code reads it
    sets, drops = replays.replay_settings(lin, tmp_path)
    assert sets == {"V2ECOLI_DNAA_WIRING": "1"}            # infrastructure is not set again
    assert "RIDA_RATE_MULTIPLIER" in drops
    # nothing recorded: the study recipe's settings
    s["run_config"]["run_identity"].pop("env")
    next(lin.glob("*_summary.json")).write_text(json.dumps(s))
    monkeypatch.setattr(replays, "launch_of", lambda *a, **k: {"script": None, "recipe": {"env": {"DNAA_AUTOREG_STRENGTH": "0.5"}}})
    assert replays.replay_settings(lin, tmp_path)[0] == {"DNAA_AUTOREG_STRENGTH": "0.5"}
    # a workbench run records none: the code defaults
    assert replays.replay_settings(lin, tmp_path, workbench={"run_id": "r"})[0] == {}


def _sweep(tmp_path, record=True, config=None):
    """A v2ecoli-workflow sweep's folder with one lineage, as run.py lays it out."""
    root = tmp_path / "out" / "sw" / "parquet"
    lin = root / "sw" / "history" / "experiment_id=sw" / "variant=0" / "lineage_seed=1"
    (lin / "generation=0" / "agent_id=0").mkdir(parents=True)
    (root / "summary.json").write_text("{}")
    (root / "run_identity.json").write_text(json.dumps({"code": {"commit": "0" * 40}, "env": {"V2E_D_PERIOD_CV": "0.1"}}))
    if record:
        (root / "workflow_config.json").write_text(json.dumps({
            "config": config or {"experiment_id": "sw", "generations": 2, "n_init_sims": 2, "cache_dir": "out/cache"},
            "argv": ["v2ecoli-workflow", "--config", "c.json"], "code_snapshot": {}}))
    return root, lin


def test_a_workflow_lineage_finds_its_sweeps_launch_record(tmp_path):
    root, lin = _sweep(tmp_path)
    wf = replays.workflow_record(lin)
    assert wf["root"] == str(root.resolve()) and (wf["variant"], wf["seed"]) == (0, 1)
    assert wf["record"]["config"]["generations"] == 2 and wf["run_identity"]["env"] == {"V2E_D_PERIOD_CV": "0.1"}
    assert replays.workflow_record(tmp_path) is None                 # not a sweep's lineage
    _, old = _sweep(tmp_path / "old", record=False)
    assert replays.workflow_record(old)["record"] is None            # made before sweeps recorded their launch


@pytest.mark.needs_model
def test_a_sweeps_branch_is_found_as_the_workflow_expands_it():
    cfg = {"experiment_id": "sw", "n_init_sims": 2, "variants": {"k": {"target": "a.b", "value": [1, 2]}}}
    assert replays._workflow_branch(cfg, 0, 1) == {"variant_name": "baseline", "overrides": {}}
    hit = replays._workflow_branch(cfg, 2, 0)
    assert hit["variant_name"] == "k" and hit["overrides"] == {"a.b": 2}
    assert replays._workflow_branch(cfg, 9, 0) is None


def test_an_old_sweep_says_why_it_cant_be_replayed(tmp_path):
    _, lin = _sweep(tmp_path, record=False)
    plan = replays.exact_plan({"path": str(lin)}, 1, workflow=replays.workflow_record(lin))
    row = next(c for c in plan["checks"] if c["key"] == "runner")
    assert row["state"] == "blocked" and "workflow_config.json" in row["detail"] and not plan["exact"]


def test_a_workflow_replay_starts_with_the_sweeps_settings(tmp_path):
    _, lin = _sweep(tmp_path)
    sets, _ = replays.replay_settings(lin, tmp_path, workflow=replays.workflow_record(lin))
    assert sets == {"V2E_D_PERIOD_CV": "0.1"}



def test_a_replay_that_outruns_its_originals_record_says_so():
    """Every tick both kept agrees, but the original stopped writing early (a sweep's lost last
    batch): that is said as such, not as a replay that differs."""
    from viva_wholecell_explorer.anomalies import run_flags
    f = run_flags({"replay": {"check": {"compared": True, "identical": False, "differences": [],
                                        "original_end": 2867.0, "replay_end": 3088.0}}})
    assert [x["code"] for x in f] == ["replay_length"] and "output is truncated" in f[0]["text"]


def test_an_exact_replay_runs_in_the_runs_own_checkouts_environment(tmp_path, monkeypatch):
    """When the run's own checkout is on this machine with the same uv.lock as the run's commit, the
    replay runs with that checkout's Python: the environment the run ran in (patched packages too)."""
    from viva_wholecell_explorer import builders
    own = tmp_path / "v2ecoli-branch"
    (own / ".git").mkdir(parents=True)
    (own / "v2ecoli").mkdir()
    (own / "v2ecoli" / "__init__.py").write_text("")
    (own / "uv.lock").write_text("the run's lock")
    (own / ".venv" / "bin").mkdir(parents=True)
    (own / ".venv" / "bin" / "python").write_text("")
    lin = own / "out" / "run_s0"
    lin.mkdir(parents=True)
    monkeypatch.setattr(replays, "_git", lambda *a, **k: "the run's lock" if a and a[0] == "show" else "")
    how = {"code": {"commit": "abc123", "worktree": str(own)}}
    # the part of exact_plan that picks the environment, as it is written
    then = replays._git("show", "abc123:uv.lock")
    assert replays.checkout_of(lin) == own.resolve()
    assert (own / "uv.lock").read_text() == then and builders.checkout_python(own) is not None
    monkeypatch.setattr(replays, "model_python", lambda repo=None: "/model/python")
    folder, python = replays.prepare_code(tmp_path / "runs", dict(how, python=str(own / ".venv" / "bin" / "python")),
                                          lambda m: None)
    assert python == str(own / ".venv" / "bin" / "python") and folder == own.resolve()
    _, python = replays.prepare_code(tmp_path / "runs", how, lambda m: None)
    assert python == "/model/python"                             # none found: the model checkout's


def test_a_replay_passes_the_medium_its_starting_state_had():
    """A run that did not record --media ran on its starting state's medium; the replay passes it
    (the runner's default could be another). A recorded medium, or a start from the cache, is left."""
    from viva_wholecell_explorer.replay_generation import with_saved_media
    what = {"started_from": "/runs/a/gen22.dill", "unrecorded": ["--media", "--clamp-ppgpp-um"], "passed": {}}
    argv = with_saved_media(["--seed", "2"], what, lambda p: "minimal_succinate")
    assert argv == ["--seed", "2", "--media", "minimal_succinate"]
    assert what["unrecorded"] == ["--clamp-ppgpp-um"] and what["passed"]["--media"] == "minimal_succinate"
    for what in ({"started_from": "cache", "unrecorded": ["--media"]},                  # first generation
                 {"started_from": "/x.dill", "unrecorded": []},                       # recorded
                 {"started_from": "/x.dill", "unrecorded": ["--media"]}):             # state says nothing
        assert with_saved_media(["--seed", "2"], what, lambda p: None) == ["--seed", "2"]


def test_a_relative_path_is_found_in_the_one_checkout_that_has_it(tmp_path, monkeypatch):
    """A run whose output lies outside the checkout it was launched from records "out/..." paths: they
    are found in the one checkout beside the model checkout that has them -- never guessed when
    several do (a plain "out/cache" every checkout has)."""
    def co(name):
        d = tmp_path / name
        (d / ".git").mkdir(parents=True)
        (d / "v2ecoli").mkdir()
        (d / "v2ecoli" / "__init__.py").write_text("")
        return d
    main, branch, other = co("v2ecoli-main"), co("v2ecoli-branch"), co("v2ecoli-other")
    for d in (main, branch, other):
        (d / "out" / "cache").mkdir(parents=True)
        (d / "out" / "cache" / "simData.cPickle").write_bytes(b"x")
    (branch / "out" / "cache_branch").mkdir()
    (branch / "out" / "cache_branch" / "simData.cPickle").write_bytes(b"x")
    (branch / "out" / "a" / "gen_dills").mkdir(parents=True)
    (branch / "out" / "a" / "gen_dills" / "gen22.dill").write_bytes(b"x")
    monkeypatch.setattr(replays, "REPO", main)
    elsewhere = tmp_path / "scratch" / "run_h0"
    elsewhere.mkdir(parents=True)
    monkeypatch.chdir(tmp_path)
    assert replays.resolve_run_path("out/a/gen_dills/gen22.dill", elsewhere) == (branch / "out/a/gen_dills/gen22.dill").resolve()
    assert replays.resolve_cache("out/cache_branch", elsewhere) == (branch / "out/cache_branch").resolve()
    assert replays.resolve_run_path("out/cache", elsewhere) == Path("out/cache")          # three have it
    assert replays.resolve_run_path("out/nowhere", elsewhere) == Path("out/nowhere")


def test_a_model_module_is_never_handed_out_half_loaded(tmp_path, monkeypatch):
    """The server answers on many threads. While one loads a model-checkout file, the others wait
    and get the whole module: none sees it with its later names still missing."""
    import threading
    import time
    (tmp_path / "pkg").mkdir()
    (tmp_path / "pkg" / "slow.py").write_text(
        "import time\nFIRST = 1\ntime.sleep(0.3)\nLATER = ('a', 'b')\n")
    monkeypatch.setattr(replays, "REPO", tmp_path)
    n = 8
    gate = threading.Barrier(n)
    seen, errors = [], []

    def ask(delay):
        gate.wait()
        time.sleep(delay)                       # the rest ask while the first is still loading
        try:
            seen.append(replays._own_module("pkg/slow.py", f"_test_slow_{tmp_path.name}").LATER)
        except Exception as e:                  # noqa: BLE001 -- what the test is about
            errors.append(e)
    threads = [threading.Thread(target=ask, args=(0.05 * (i > 0),)) for i in range(n)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not errors
    assert len(seen) == n and len({id(x) for x in seen}) == 1


def test_a_run_whose_study_is_gone_or_has_no_database_has_no_workbench_record(tmp_path):
    wrun = _workbench_study(tmp_path, {"spec_id": "x.y", "origin": "study"})
    assert replays.workbench_record({**wrun, "study": "gone"}) is None
    (tmp_path / "workspace" / "studies" / "s1" / "runs.db").unlink()
    assert replays.workbench_record(wrun) is None
