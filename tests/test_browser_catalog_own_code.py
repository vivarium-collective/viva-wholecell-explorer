"""Every model's process catalog is built by the code its cache belongs to.

The builder (``viva_wholecell_explorer_builders``) runs inside the model's checkout -- its own Python, its
own model package, and a staged copy of the builders on the path, nothing of the Explorer's
(``viva_wholecell_explorer.builders``). A run's cache that lies in another checkout and is current there
(an investigation branch's) is read by that checkout; any other model by the Explorer's model
checkout. The Explorer's own code would list its own processes and listener fields instead."""
from __future__ import annotations

import os
import sys
import textwrap
import time
from pathlib import Path

import pytest
from types import SimpleNamespace

from viva_wholecell_explorer import builders, housekeeping, server

# a checkout's own model package, as small as the builder allows: one process whose name, doc
# and listener are this checkout's, so the catalog shows whose code built it
_FAKE_MODEL = textwrap.dedent('''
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


def _checkout(root: Path, name="v2ecoli-branch", model=_FAKE_MODEL) -> Path:
    d = root / name
    (d / ".git").mkdir(parents=True)
    (d / "v2ecoli").mkdir()
    (d / "v2ecoli" / "__init__.py").write_text(model)
    (d / ".venv" / "bin").mkdir(parents=True)
    os.symlink(sys.executable, d / ".venv" / "bin" / "python")     # stands in for the checkout's own
    cache = d / "out" / "cache"
    cache.mkdir(parents=True)
    (cache / "simData.cPickle").write_bytes(b"model build")
    return d


def _wait(view, cache, repo, index_dir, until=60):
    end = time.monotonic() + until
    while time.monotonic() < end:
        got = builders.get(view, cache, repo, index_dir)
        if got["state"] != "building":
            return got
        time.sleep(0.2)
    raise AssertionError("the build did not finish")


@pytest.fixture(autouse=True)
def _fresh(monkeypatch):
    monkeypatch.setattr(builders, "_JOBS", {})
    monkeypatch.setattr(builders, "_HASHES", {})
    monkeypatch.setattr(builders, "source_ref", lambda repo: None)     # no git remote in a temp folder


def test_the_catalog_is_built_by_the_checkouts_own_code(tmp_path):
    co = _checkout(tmp_path)
    cache, idx = co / "out" / "cache", tmp_path / "index"
    assert builders.get("process_catalog", cache, co, idx)["state"] in ("building", "ready")
    got = _wait("process_catalog", cache, co, idx)
    assert got["state"] == "ready", got
    v = got["view"]
    from viva_wholecell_explorer_builders import VIEWS
    assert (v["view"], v["family"], v["schema"]) == ("process_catalog", "v2ecoli", VIEWS["process_catalog"][1])
    # a model whose code has none of v2ecoli's settings gives no reason a field reads zero, and says why
    zr = v["zero_reasons"]
    assert zr["reasons"] == [] and zr["not_given"] and all(zr["not_given"].values())
    assert v["built_with"]["checkout"] == str(co.resolve())
    (proc,) = v["processes"].values()
    assert proc["name"] == "branch-only-step" and proc["doc"] == "Made by the branch's code."
    assert proc["source"]["url"] is None                       # no remote holds it: no link
    assert v["agent_id"] == "7"
    # kept: asked again it is read, and the blocking form reads the same file
    assert builders.view_path("process_catalog", cache, co, idx).exists()
    assert builders.build_now("process_catalog", cache, co, idx) == v


def test_a_failed_build_says_why_and_is_not_retried_in_a_loop(tmp_path):
    co = _checkout(tmp_path, model="raise ImportError('the branch is broken here')\n")
    got = _wait("process_catalog", co / "out" / "cache", co, tmp_path / "index")
    assert got["state"] == "failed" and "the branch is broken here" in got["message"]
    assert "the branch is broken here" in got["log"] and got["stale"] is False
    assert builders.get("process_catalog", co / "out" / "cache", co, tmp_path / "index")["state"] == "failed"
    with pytest.raises(builders.BuildFailed, match="the branch is broken here"):
        builders.build_now("process_catalog", co / "out" / "cache", co, tmp_path / "index2")


def test_a_stale_cache_is_told_apart(tmp_path):
    co = _checkout(tmp_path, model="class StaleCacheError(Exception): pass\n"
                                   "raise StaleCacheError('inputs_hash mismatch')\n")
    got = _wait("process_catalog", co / "out" / "cache", co, tmp_path / "index")
    assert got["state"] == "failed" and got["stale"] is True


def test_a_checkout_without_an_environment_is_not_built(tmp_path):
    co = _checkout(tmp_path)
    (co / ".venv" / "bin" / "python").unlink()
    got = builders.get("process_catalog", co / "out" / "cache", co, tmp_path / "index")
    assert got["state"] == "failed" and ".venv" in got["message"]


def test_the_command_uses_the_checkouts_python_and_nothing_of_the_explorers(tmp_path, monkeypatch):
    co = _checkout(tmp_path)
    monkeypatch.setenv("V2ECOLI_SKIP_CACHE_VERIFY", "1")
    monkeypatch.setenv("PYTHONPATH", "/somewhere/else")
    cmd, env = builders.command("process_catalog", co / "out" / "cache", co, tmp_path / "o.json", tmp_path / "i")
    assert cmd[:4] == [str(co.resolve() / ".venv" / "bin" / "python"), "-m", "viva_wholecell_explorer_builders",
                       "process_catalog"]
    path = env["PYTHONPATH"].split(os.pathsep)
    assert path[0] == str(co.resolve())                         # the checkout's model first ...
    assert len(path) == 2 and (Path(path[1]) / "viva_wholecell_explorer_builders" / "__init__.py").exists()
    assert not (Path(path[1]) / "viva_wholecell_explorer").exists()      # ... and no viewer code at all
    assert "V2ECOLI_SKIP_CACHE_VERIFY" not in env               # its own code checks its own cache
    _, env = builders.command("process_catalog", co / "out" / "cache", co, tmp_path / "o.json",
                              tmp_path / "i", skip_verify=True)
    assert env["V2ECOLI_SKIP_CACHE_VERIFY"] == "1"


def test_the_builder_refuses_another_checkouts_model(tmp_path):
    from viva_wholecell_explorer_builders.__main__ import main
    co = _checkout(tmp_path)
    rc = main(["process_catalog", "--cache", str(co / "out" / "cache"), "--repo", str(co),
               "--out", str(tmp_path / "x.json")])
    assert rc == 2 and not (tmp_path / "x.json").exists()


def test_old_views_and_builder_copies_are_tidied(tmp_path, monkeypatch):
    monkeypatch.setattr(housekeeping, "KEEP_VIEWS", 2)
    monkeypatch.setattr(housekeeping, "KEEP_BUILDERS", 1)
    views = tmp_path / "views"
    views.mkdir()
    for i, code in enumerate(("aaaa", "bbbb", "cccc")):         # three model codes, one model build
        f = views / f"process_catalog_simsha_bldr_{code}_v4.json"
        f.write_text("{}")
        os.utime(f, (1000 + i, 1000 + i))
    other = views / "name_index_simsha_bldr_aaaa_v1.json"        # another view: counted on its own
    other.write_text("{}")
    for i, h in enumerate(("old", "new")):
        d = tmp_path / "builders" / h
        (d / "viva_wholecell_explorer_builders").mkdir(parents=True)
        os.utime(d, (1000 + i, 1000 + i))
    housekeeping.tidy(tmp_path)
    assert sorted(f.name for f in views.iterdir()) == [
        "name_index_simsha_bldr_aaaa_v1.json",
        "process_catalog_simsha_bldr_bbbb_v4.json", "process_catalog_simsha_bldr_cccc_v4.json"]
    assert [d.name for d in (tmp_path / "builders").iterdir()] == ["new"]


# --- which code a model is read by ---------------------------------------------------------------

OWN = {"checkout": "/w/v2ecoli-branch", "name": "v2ecoli-branch", "branch": "feat/x", "current": True}


def _model(tmp_path, monkeypatch, allow_stale, own, states, asked=None):
    monkeypatch.setattr(server.replay_jobs, "own_code_check", lambda cache: own)
    monkeypatch.setattr(server.replay_jobs, "_git_at", lambda *a: "main\n")
    monkeypatch.setattr(server.checkout_mod, "default", lambda: Path("/w/v2ecoli-main"))
    seq = iter(states)

    def get(view, cache, repo, index_dir, skip_verify=False, settings=None):
        if asked is not None:
            asked.append((str(repo), skip_verify))
        return next(seq)
    monkeypatch.setattr(server.builders, "get", get)
    return server.Model(tmp_path, index_dir=str(tmp_path / "idx"), allow_stale=allow_stale)


def test_a_branchs_run_is_read_by_the_branch_and_waits_for_it(tmp_path, monkeypatch):
    cat = {"processes": {"branch": {}}, "flags": {"x": 1}}
    asked = []
    m = _model(tmp_path, monkeypatch, True, OWN,
               [{"state": "building"}, {"state": "ready", "view": cat}], asked)
    first = m.catalog()
    assert first["processes"] == {} and first["unavailable"]["kind"] == "building"
    assert first["unavailable"]["own_code"]["name"] == "v2ecoli-branch"
    second = m.catalog()                                        # asked again: built, and kept
    assert second["processes"] == {"branch": {}} and second["built_by"]["name"] == "v2ecoli-branch"
    assert m.catalog_error is None and m.catalog() is second
    assert asked == [("/w/v2ecoli-branch", False)] * 2          # its own code checks its own cache


def test_any_other_model_is_read_by_the_model_checkout(tmp_path, monkeypatch):
    for own in (None, dict(OWN, current=False)):
        asked = []
        m = _model(tmp_path, monkeypatch, True, own, [{"state": "ready", "view": {"processes": {"p": {}}}}], asked)
        cat = m.catalog()
        assert cat["processes"] == {"p": {}} and cat["built_by"] is None
        assert asked == [("/w/v2ecoli-main", True)]             # a run's model: shown though stale


def test_the_explorers_own_stale_model_says_how_to_rebuild(tmp_path, monkeypatch):
    m = _model(tmp_path, monkeypatch, False, None,
               [{"state": "failed", "message": "StaleCacheError: x", "log": "...", "stale": True}])
    u = m.catalog()["unavailable"]
    assert u["kind"] == "stale_cache" and "build_cache.py" in u["fix"]


def test_a_failed_branch_build_is_reported_without_a_rebuild_hint(tmp_path, monkeypatch):
    m = _model(tmp_path, monkeypatch, True, OWN,
               [{"state": "failed", "message": "ImportError: x", "log": "...", "stale": False}])
    u = m.catalog()["unavailable"]
    assert u["kind"] == "other_code_failed" and u["message"] == "ImportError: x" and u["fix"] is None


def test_builder_options_are_passed_and_keep_their_own_view(tmp_path):
    """A builder option (the name index's flat_dir) reaches the builder and keys its own view."""
    co = _checkout(tmp_path)
    cache = co / "out" / "cache"
    plain = builders.view_path("name_index", cache, co, tmp_path)
    flat = builders.view_path("name_index", cache, co, tmp_path, {"flat_dir": "/x"})
    assert plain != flat and builders.view_path("name_index", cache, co, tmp_path, {"flat_dir": "/x"}) == flat
    cmd, _ = builders.command("name_index", cache, co, flat, tmp_path, opts={"flat_dir": "/x"})
    assert cmd[-2:] == ["--opt", "flat_dir=/x"]


def test_a_view_of_the_code_alone_needs_no_model_build(tmp_path):
    """The files ParCa reads depend on the model's code, not a build: one view, built without a cache."""
    co = _checkout(tmp_path)
    p = builders.view_path("parca_sources", None, co, tmp_path)
    assert p.name.startswith("parca_sources_code_")
    cmd, _ = builders.command("parca_sources", None, co, p, tmp_path)
    assert cmd[cmd.index("--cache") + 1] == "-"


def test_a_view_built_without_a_folder_goes_to_the_explorers_index_folder(tmp_path, monkeypatch):
    """Never "out/browser" under whatever folder the Explorer was started from (a user's checkout)."""
    co = _checkout(tmp_path)
    idx = tmp_path / "explorer-index"
    monkeypatch.setattr(builders, "INDEX_DIR", str(idx))
    monkeypatch.chdir(co)                                        # started from inside a checkout
    builders.build_now("process_catalog", co / "out" / "cache", co)
    assert list((idx / "views").glob("process_catalog_*.json"))
    assert not (co / "out" / "browser").exists()


def test_an_ownership_check_that_could_not_run_is_asked_again(tmp_path, monkeypatch):
    calls = []

    def check(cache):
        calls.append(1)
        if len(calls) == 1:
            raise server.replay_jobs.CannotTell("its build failed")
        return OWN
    monkeypatch.setattr(server.replay_jobs, "own_code_check", check)
    monkeypatch.setattr(server.replay_jobs, "_git_at", lambda *a: "main\n")
    monkeypatch.setattr(server.checkout_mod, "default", lambda: Path("/w/v2ecoli-main"))
    m = server.Model(tmp_path, index_dir=str(tmp_path / "idx"), allow_stale=True)
    assert m.code()["name"] == "v2ecoli-main"                   # for now, the model checkout ...
    assert m.code()["name"] == "v2ecoli-branch"                 # ... and asked again: its own
    assert m.code()["name"] == "v2ecoli-branch" and len(calls) == 2    # then kept


# --- a run's model is its code, its cache and the settings it ran with ------------------------------

def test_a_runs_settings_reach_the_builder_and_no_other_model_setting_does(tmp_path, monkeypatch):
    co = _checkout(tmp_path)
    monkeypatch.setenv("V2ECOLI_DNAA_LEFTOVER", "9")            # in the Explorer's own environment
    monkeypatch.setenv("HOME_LIKE_SETTING", "kept")              # not a model setting: left alone
    run = {"V2ECOLI_DNAA_WIRING": "1", "RIDA_RATE_PER_MIN": "20.0"}
    _, env = builders.command("process_catalog", co / "out" / "cache", co, tmp_path / "o.json", tmp_path,
                              settings=run)
    assert env["V2ECOLI_DNAA_WIRING"] == "1" and env["RIDA_RATE_PER_MIN"] == "20.0"
    assert "V2ECOLI_DNAA_LEFTOVER" not in env and env["HOME_LIKE_SETTING"] == "kept"
    _, plain = builders.command("process_catalog", co / "out" / "cache", co, tmp_path / "o.json", tmp_path)
    assert plain["V2ECOLI_DNAA_LEFTOVER"] == "9"                 # the Explorer's own model: its environment


def test_views_are_kept_per_settings(tmp_path):
    co = _checkout(tmp_path)
    cache = co / "out" / "cache"
    a = builders.view_path("process_catalog", cache, co, tmp_path, settings={"V2ECOLI_DNAA_WIRING": "1"})
    b = builders.view_path("process_catalog", cache, co, tmp_path, settings={"V2ECOLI_DNAA_WIRING": "0"})
    c = builders.view_path("process_catalog", cache, co, tmp_path)
    assert len({a, b, c}) == 3
    assert a == builders.view_path("process_catalog", cache, co, tmp_path, settings={"V2ECOLI_DNAA_WIRING": "1"})


def test_two_runs_of_one_build_with_different_settings_get_their_own_models(tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / "simData.cPickle").write_bytes(b"x")
    other = tmp_path / "default"
    other.mkdir()
    monkeypatch.setattr(server.Model, "warm", lambda self: None)
    models = server.Models(server.Model(other, index_dir=str(tmp_path / "idx")))
    run = lambda settings: SimpleNamespace(meta={"cache_dir": str(cache), "settings": settings})   # noqa: E731
    on, off = models.for_run(run({"V2ECOLI_DNAA_WIRING": "1"})), models.for_run(run({"V2ECOLI_DNAA_WIRING": "0"}))
    assert on is not off and on.settings == {"V2ECOLI_DNAA_WIRING": "1"}
    assert models.for_run(run({"V2ECOLI_DNAA_WIRING": "1"})) is on        # one per (cache, settings)
    assert models.for_run(SimpleNamespace(meta={"cache_dir": str(tmp_path / "gone")})) is models.default


def test_a_recorded_run_carries_the_model_settings_it_ran_with():
    from viva_wholecell_explorer.recorded import _settings_of
    cfg = {"run_identity": {"env": {"V2ECOLI_DNAA_WIRING": "1", "RIDA_RATE_PER_MIN": 20.0,
                                    "V2ECOLI_EMITTER_OUT_DIR": "/out"}}}     # infrastructure: not a setting
    assert _settings_of(cfg) == {"RIDA_RATE_PER_MIN": "20.0", "V2ECOLI_DNAA_WIRING": "1"}
    assert _settings_of({}) is None and _settings_of({"run_identity": {"env": {}}}) is None


def test_a_replay_is_read_with_the_settings_it_ran_with():
    """A replay sets the run's settings again (replay.config.env.applied): its model has them too."""
    meta = {"replay": {"config": {"env": {"applied": {"V2ECOLI_DNAA_WIRING": "1"}, "dropped": ["X"]}}}}
    assert server.run_settings(meta) == {"V2ECOLI_DNAA_WIRING": "1"}
    assert server.run_settings({"settings": {"A": "1"}}) == {"A": "1"}
    assert server.run_settings({}) is None and server.run_settings({"replay": {"config": {"env": {}}}}) is None


def test_a_job_is_told_the_explorers_model_checkout(tmp_path, monkeypatch):
    """A job runs from the run's code folder, itself a checkout: it is told the Explorer's model
    checkout, so it resolves a run's recorded paths as the Explorer does."""
    from viva_wholecell_explorer import checkout
    co = _checkout(tmp_path)
    monkeypatch.setattr(checkout, "default", lambda: Path("/w/v2ecoli-main"))
    env = builders.job_env(co, tmp_path / "stage")
    assert env[checkout.ENV] == "/w/v2ecoli-main"


def test_a_relative_index_folder_is_the_explorers_not_the_checkouts(tmp_path, monkeypatch):
    """A builder runs inside the model checkout; a relative index folder ("out/browser", the
    default) must still name the Explorer's own folder, or what the builder writes lands in the
    checkout's and the Explorer never finds it."""
    explorer_home = tmp_path / "workspace"
    explorer_home.mkdir()
    monkeypatch.chdir(explorer_home)
    monkeypatch.setattr(builders, "INDEX_DIR", "out/browser")
    assert builders.index_dir() == explorer_home / "out" / "browser"
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / "simData.cPickle").write_bytes(b"x")
    path = builders.view_path("cache_check", cache, _checkout(tmp_path / "elsewhere"), "out/browser")
    assert path.is_absolute() and explorer_home / "out" / "browser" in path.parents
