"""A model's process catalog is built by the code its cache belongs to.

For a run whose cache lies in another checkout and is current there (an investigation branch's),
the catalog is built inside that checkout -- its own Python, its own v2ecoli -- by running this
Explorer's builder there (process_catalog.built_by / builder_command / _main). The Explorer's own
code would list its own processes and listener fields instead of the branch's."""
from __future__ import annotations

import json
import os
import sys
import textwrap
import time
from pathlib import Path

import pytest

from ecoli_explorer import process_catalog as pc
from ecoli_explorer import server

# a checkout's own v2ecoli, as small as the builder allows: one process whose name, doc and
# listener are this checkout's, so the catalog shows whose code built it
_FAKE_V2ECOLI = textwrap.dedent('''
    class BranchOnlyStep:
        """Made by the branch's code."""
        parameters = {"rate": 3}

    class _Composite:
        def __init__(self):
            self.state = {"agents": {"7": {
                "bulk": [],
                "listeners": {"branch_listener": {"only_here": 1}},
                "branch-only-step": {"instance": BranchOnlyStep(), "address": "local:BranchOnlyStep",
                                     "inputs": {}, "outputs": {}}}}}

    def build_composite(name, **kw):
        assert name == "ecoli_baseline" and kw["emitter"] == "null"
        return _Composite()
''')


def _checkout(root: Path, name="v2ecoli-branch") -> Path:
    d = root / name
    (d / ".git").mkdir(parents=True)
    (d / "v2ecoli").mkdir()
    (d / "v2ecoli" / "__init__.py").write_text(_FAKE_V2ECOLI)
    (d / ".venv" / "bin").mkdir(parents=True)
    os.symlink(sys.executable, d / ".venv" / "bin" / "python")     # stands in for the checkout's own
    cache = d / "out" / "cache"
    cache.mkdir(parents=True)
    (cache / "simData.cPickle").write_bytes(b"model build")
    return d


def _wait(cache, checkout, index_dir, until=60):
    end = time.monotonic() + until
    while time.monotonic() < end:
        got = pc.built_by(cache, checkout, index_dir=index_dir)
        if got["state"] != "building":
            return got
        time.sleep(0.2)
    raise AssertionError("the build did not finish")


@pytest.fixture(autouse=True)
def _fresh_jobs(monkeypatch):
    monkeypatch.setattr(pc, "_JOBS", {})
    monkeypatch.setattr(pc, "_source_ref", lambda checkout: None)     # no git remote in a temp folder


def test_the_catalog_is_built_by_the_checkouts_own_code(tmp_path):
    co = _checkout(tmp_path)
    cache, idx = co / "out" / "cache", tmp_path / "index"
    first = pc.built_by(cache, co, index_dir=idx)
    assert first["state"] in ("building", "ready")
    got = _wait(cache, co, idx)
    assert got["state"] == "ready", got
    cat = got["catalog"]
    (proc,) = cat["processes"].values()
    assert proc["name"] == "branch-only-step"
    assert proc["doc"] == "Made by the branch's code."
    assert proc["source"]["url"] is None                      # no remote holds it: no link
    assert cat["agent_id"] == "7"
    assert cat["built_with"]["checkout"] == str(co.resolve())
    # kept: asked again, it is read, not rebuilt
    assert pc.catalog_path(cache, idx, repo_root=co).exists()
    assert pc.built_by(cache, co, index_dir=idx)["state"] == "ready"


def test_a_failed_build_says_why_and_is_not_retried_in_a_loop(tmp_path):
    co = _checkout(tmp_path)
    (co / "v2ecoli" / "__init__.py").write_text("raise ImportError('the branch is broken here')\n")
    got = _wait(co / "out" / "cache", co, tmp_path / "index")
    assert got["state"] == "failed"
    assert "the branch is broken here" in got["message"]
    assert "the branch is broken here" in got["log"]
    assert pc.built_by(co / "out" / "cache", co, index_dir=tmp_path / "index")["state"] == "failed"


def test_a_checkout_without_an_environment_is_not_built(tmp_path):
    co = _checkout(tmp_path)
    (co / ".venv" / "bin" / "python").unlink()
    got = pc.built_by(co / "out" / "cache", co, index_dir=tmp_path / "index")
    assert got["state"] == "failed" and ".venv" in got["message"]


def test_the_command_runs_in_the_checkout_with_its_python_as_it_is(tmp_path, monkeypatch):
    co = _checkout(tmp_path)
    monkeypatch.setenv("V2ECOLI_SKIP_CACHE_VERIFY", "1")
    monkeypatch.setenv("PYTHONPATH", "/somewhere/else")
    cmd, env = pc.builder_command(co / "out" / "cache", co, tmp_path / "out.json")
    assert cmd[0] == str(co.resolve() / ".venv" / "bin" / "python")
    assert cmd[3] == str(Path(pc.__file__).resolve())         # this Explorer's builder ...
    assert env["PYTHONPATH"] == str(co.resolve())             # ... with the checkout's v2ecoli
    assert "V2ECOLI_SKIP_CACHE_VERIFY" not in env             # its own code checks its own cache
    assert "--no-links" in cmd


def test_the_builder_refuses_another_checkouts_v2ecoli(tmp_path):
    co = _checkout(tmp_path)
    rc = pc._main(["--cache", str(co / "out" / "cache"), "--repo", str(co), "--out", str(tmp_path / "x.json")])
    assert rc == 2 and not (tmp_path / "x.json").exists()


# --- the server asks for it ------------------------------------------------------------------------

OWN = {"checkout": "/w/v2ecoli-branch", "name": "v2ecoli-branch", "branch": "feat/x", "current": True}


def _model(tmp_path, monkeypatch, allow_stale, own, states):
    monkeypatch.setattr(server.replay_jobs, "own_code_check", lambda cache: own)
    monkeypatch.setattr(server.replay_jobs, "cache_check", lambda cache, **kw: {"fresh": True})
    seq = iter(states)
    monkeypatch.setattr(server.process_catalog, "built_by", lambda cache, checkout, index_dir: next(seq))
    monkeypatch.setattr(server.process_catalog, "load_or_build",
                        lambda cache, index_dir: {"processes": {"mine": {}}, "flags": {}})
    return server.Model(tmp_path, index_dir=str(tmp_path / "idx"), allow_stale=allow_stale)


def test_a_runs_model_waits_for_its_own_codes_catalog(tmp_path, monkeypatch):
    cat = {"processes": {"branch": {}}, "flags": {"x": 1}}
    m = _model(tmp_path, monkeypatch, True, OWN,
               [{"state": "building", "message": None}, {"state": "ready", "catalog": cat}])
    first = m.catalog()
    assert first["processes"] == {} and first["unavailable"]["kind"] == "building"
    assert first["unavailable"]["own_code"]["name"] == "v2ecoli-branch"
    second = m.catalog()                                       # asked again: now built, and kept
    assert second["processes"] == {"branch": {}} and second["built_by"] == OWN
    assert m.catalog_error is None and m.catalog() is second


def test_a_failed_own_code_build_is_reported(tmp_path, monkeypatch):
    m = _model(tmp_path, monkeypatch, True, OWN, [{"state": "failed", "message": "ImportError: x", "log": "..."}])
    u = m.catalog()["unavailable"]
    assert u["kind"] == "other_code_failed" and u["message"] == "ImportError: x" and u["fix"] is None


def test_without_another_checkout_the_explorers_own_code_builds_it(tmp_path, monkeypatch):
    for own in (None, dict(OWN, current=False)):
        m = _model(tmp_path, monkeypatch, True, own, [])
        assert m.catalog()["processes"] == {"mine": {}}


def test_the_explorers_own_model_keeps_its_code_while_its_cache_is_current(tmp_path, monkeypatch):
    m = _model(tmp_path, monkeypatch, False, OWN, [])         # own_code_check is not asked for it
    assert m.catalog()["processes"] == {"mine": {}}
