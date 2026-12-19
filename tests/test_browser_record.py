"""Recording a new run of the Explorer's model from the Explorer itself (POST /api/record ->
``ReplayJobs.record``): one cell from the model cache, with the per-tick recorder, into the runs folder.

It shares the replays' one job slot (both simulate on this machine), shows progress like a replay, and a
finished recording is a recording, not a replay. The simulation is stubbed: what is tested is the job.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from viva_wholecell_explorer import replays


class FakeProc:
    """Stands in for the recorder process: on wait() it writes what the recorder would (or fails)."""

    def __init__(self, out: Path, ok: bool):
        self.out, self.ok, self.pid = out, ok, 4242

    def wait(self):
        if self.ok:
            self.out.mkdir(parents=True, exist_ok=True)
            (self.out / "meta.json").write_text(json.dumps({"name": self.out.name, "simulated_s": 120.0}))
            return 0
        return 1


@pytest.fixture
def jobs(tmp_path, monkeypatch):
    """A job queue on a temp runs folder, a cache the checks accept, and the recorder stubbed. Each
    launch is captured: its command, and the process to stand in for it."""
    cache = tmp_path / "cache"
    cache.mkdir()
    monkeypatch.setattr(replays, "cache_check", lambda c, *a, **k: {"cache": str(c), "fresh": True})
    # the model's code and environment a recording runs with (the model checkout's Python, the
    # model's code then a copy of the Explorer on the path), stood in for
    from viva_wholecell_explorer import builders
    monkeypatch.setattr(replays, "code_for", lambda c: tmp_path)
    monkeypatch.setattr(replays, "model_python", lambda repo=None: "/model/.venv/bin/python")
    monkeypatch.setattr(builders, "job_env", lambda code, stage, base=None: {"PYTHONPATH": f"{code}:staged"})
    launched = []
    results = {"ok": True}

    def popen(cmd, **kw):
        out = Path(cmd[cmd.index("--out") + 1])
        launched.append({"cmd": cmd, "env": kw.get("env", {})})
        return FakeProc(out, results["ok"])

    monkeypatch.setattr(replays.subprocess, "Popen", popen)
    done = []
    q = replays.ReplayJobs(tmp_path / "runs", on_done=lambda: done.append(True))
    (tmp_path / "runs").mkdir()
    return {"q": q, "cache": str(cache), "launched": launched, "results": results, "done": done,
            "runs": tmp_path / "runs"}


def _settle(q, timeout=5.0):
    t0 = time.time()
    while q.status().get("state") == "running" and time.time() - t0 < timeout:
        time.sleep(0.02)
    return q.status()


@pytest.mark.parametrize("name", ["", ".hidden", "a b", "../escape", "x" * 81, "bad/name"])
def test_a_bad_name_is_refused(jobs, name):
    reply, code = jobs["q"].record(jobs["cache"], name)
    assert code == 400 and not jobs["launched"]


@pytest.mark.parametrize("minutes, ok", [(0.5, False), (1, True), (45, True), (240, True), (241, False)])
def test_the_length_is_bounded(jobs, minutes, ok):
    reply, code = jobs["q"].record(jobs["cache"], f"len_{int(minutes * 10)}", duration_s=60 * minutes)
    assert (code == 202) is ok, reply
    _settle(jobs["q"])


def test_no_cache_no_recording(jobs, monkeypatch):
    monkeypatch.setattr(replays, "cache_check", lambda c, *a, **k: {"cache": str(c), "missing": True})
    reply, code = jobs["q"].record(jobs["cache"], "basal_s0")
    assert code == 409 and "not on disk" in reply["error"] and not jobs["launched"]


def test_a_recording_runs_the_recorder_on_the_model_and_lands_in_the_runs_folder(jobs):
    reply, code = jobs["q"].record(jobs["cache"], "basal_s3", seed=3, duration_s=1800)
    assert code == 202 and reply["job"]["kind"] == "record"
    status = _settle(jobs["q"])
    cmd = jobs["launched"][0]["cmd"]
    assert cmd[:3] == ["/model/.venv/bin/python", "-m", "viva_wholecell_explorer.ledger"]    # the model's Python
    assert jobs["launched"][0]["env"]["PYTHONPATH"].startswith(str(jobs["runs"].parent))  # its code first
    assert cmd[cmd.index("--cache") + 1] == str(Path(jobs["cache"]).resolve())
    assert Path(cmd[cmd.index("--out") + 1]) == (jobs["runs"] / "basal_s3").resolve()
    assert cmd[cmd.index("--seed") + 1] == "3" and float(cmd[cmd.index("--duration") + 1]) == 1800
    assert status["state"] == "done" and status["kind"] == "record" and jobs["done"] == [True]
    # a recording, not a replay: nothing marks it as one
    assert "replay" not in json.loads((jobs["runs"] / "basal_s3" / "meta.json").read_text())


def test_a_failed_recording_says_so(jobs):
    jobs["results"]["ok"] = False
    jobs["q"].record(jobs["cache"], "fails_s0")
    status = _settle(jobs["q"])
    assert status["state"] == "failed" and "log_tail" in status


def test_an_existing_run_name_is_refused(jobs):
    (jobs["runs"] / "taken").mkdir()
    (jobs["runs"] / "taken" / "meta.json").write_text("{}")
    reply, code = jobs["q"].record(jobs["cache"], "taken")
    assert code == 409 and "already exists" in reply["error"]


def test_one_job_at_a_time_shared_with_replays(jobs, monkeypatch):
    """While a replay (or another recording) runs, a recording is refused, saying what runs."""
    jobs["q"].job = {"state": "running", "experiment_id": "lin_s0", "generation": 4, "name": "lin_s0_g4",
                     "log": str(jobs["runs"] / "x.log"), "started": time.time(), "expected_s": None}
    (jobs["runs"] / "x.log").write_text("")
    reply, code = jobs["q"].record(jobs["cache"], "basal_s0")
    assert code == 409 and "lin_s0 generation 4" in reply["error"] and not jobs["launched"]


def test_a_recording_shows_progress_without_a_replay_check_phase(jobs, monkeypatch):
    """The recorder logs t=...s per chunk; near the end a recording is still "simulating" (a replay
    would be "checking against the original")."""
    q = jobs["q"]
    log = jobs["runs"] / "prog.log"
    log.write_text("[record] recording prog\n  t=    60s  rows=1\n  t=  1740s  rows=2\n")
    q.job = {"state": "running", "kind": "record", "experiment_id": "prog", "generation": 1, "name": "prog",
             "log": str(log), "started": time.time(), "expected_s": 1800.0}
    st = q.status()
    assert st["sim_s"] == 1740 and st["phase"] == "simulating" and st["kind"] == "record"


def test_a_recording_is_one_generation_until_division(jobs):
    """No length to choose: the recorder runs until the cell divides; the cap only stops a cell that
    never does, and is longer than a slow cell cycle (basal ~45-65 min of simulated time)."""
    jobs["q"].record(jobs["cache"], "one_gen")
    _settle(jobs["q"])
    cmd = jobs["launched"][0]["cmd"]
    cap = float(cmd[cmd.index("--duration") + 1])
    assert cap == replays.RECORD_CAP_S and cap >= 2 * 3600
    log = (jobs["runs"] / replays.LOG_DIR / "one_gen.log").read_text()
    assert "one generation" in log and "ends at division" in log


def test_a_conditions_cell_is_recorded_from_its_cache_built_first(jobs, monkeypatch, tmp_path):
    """Another of the model's conditions: its cache is built first (the builder's command, in the job), then the cell
    is recorded from that cache, never the Explorer's own."""
    cond_cache = tmp_path / "cache_cond"
    built = []

    def run(cmd, **kw):
        built.append(cmd)
        cond_cache.mkdir()
        return type("R", (), {"returncode": 0})()

    monkeypatch.setattr(replays.subprocess, "run", run)
    build = ["/model/.venv/bin/python", "build.py", "--cache", str(cond_cache)]
    reply, code = jobs["q"].record(str(cond_cache), "cond_s0", condition="cond", build=build)
    assert code == 202, reply
    status = _settle(jobs["q"])
    assert built == [build], "the condition's cache was not built first"
    cmd = jobs["launched"][0]["cmd"]
    assert Path(cmd[cmd.index("--cache") + 1]) == cond_cache.resolve()
    assert status["state"] == "done"


def test_a_conditions_cache_that_cannot_be_built_fails_the_recording_without_recording(jobs, monkeypatch, tmp_path):
    monkeypatch.setattr(replays.subprocess, "run", lambda cmd, **kw: type("R", (), {"returncode": 3})())
    monkeypatch.setattr(replays, "cache_check", lambda c, *a, **k: {"cache": str(c), "fresh": False, "missing": True})
    jobs["q"].record(str(tmp_path / "never"), "cond_s1", condition="cond", build=["/model/.venv/bin/python", "build.py"])
    status = _settle(jobs["q"])
    assert status["state"] == "failed" and not jobs["launched"]
    assert "could not be built" in (jobs["runs"] / replays.LOG_DIR / "cond_s1.log").read_text()


def test_a_conditions_cache_and_its_build_are_where_and_as_the_model_declares(monkeypatch, tmp_path):
    """The cache inside the model's checkout, the build command with its blanks filled and the checkout's Python; a
    condition name that could leave the checkout is refused."""
    from viva_wholecell_explorer import checkout, ledger
    decl = {"cache": "out/c_{condition}", "build": ["mk.py", "--c", "{condition}", "--m", "{media}", "--to", "{cache}"]}
    monkeypatch.setattr(checkout, "family_of", lambda code: "fam")
    monkeypatch.setattr(ledger, "record_options", lambda fam: {"options": [], "media": True, "conditions": decl})
    monkeypatch.setattr(replays, "model_python", lambda repo=None: "/model/.venv/bin/python")
    where = replays.condition_cache(tmp_path, "rich")
    assert where == (tmp_path / "out" / "c_rich").resolve()
    assert replays.condition_build_command(tmp_path, "rich", "rich_medium", where) == \
        ["/model/.venv/bin/python", "mk.py", "--c", "rich", "--m", "rich_medium", "--to", str(where)]
    for bad in ["../up", "a/b", "", "x" * 61]:
        with pytest.raises(ValueError):
            replays.condition_cache(tmp_path, bad)


@pytest.mark.parametrize("shift", [None, "another_medium"])
def test_a_recording_grows_the_cell_in_the_medium_its_cache_was_built_for_unless_shifted(tmp_path, monkeypatch, shift):
    """A condition's cache pins its medium (the model reads it: v2ecoli.core.cache_fixed_media); the recorder grows the
    cell in it, as the model's own runner does, not in the composite's default; a shift's medium replaces it. (Without
    it a condition's cell grew in glucose minimal.)"""
    import sys
    import types
    from viva_wholecell_explorer import ledger
    built = {}

    class _Built(Exception):
        pass

    def build_composite(name, **kw):
        built.update(kw)
        raise _Built
    pinned = "the_cache_s_own_medium"
    fake = types.ModuleType("v2ecoli")
    fake.build_composite = build_composite
    core = types.ModuleType("v2ecoli.core")
    core.cache_fixed_media = lambda cache_dir: pinned
    fake.core = core
    monkeypatch.setitem(sys.modules, "v2ecoli", fake)
    monkeypatch.setitem(sys.modules, "v2ecoli.core", core)
    with pytest.raises(_Built):
        ledger.record_run(tmp_path / "cache", tmp_path / "out", parquet=False, media=shift, log=lambda *_: None)
    assert built.get("media") == (shift or pinned)
