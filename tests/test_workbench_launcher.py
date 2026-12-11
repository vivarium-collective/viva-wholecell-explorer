"""The Explorer's workbench launcher (workbench_viewers): which cache it opens, when its card shows, which
runs it lists and opens, and how it starts, reuses or restarts an Explorer. Moved from v2ecoli with the
launcher; the model-specific defaults are checked for both models (v2ecoli, vEcoli)."""
import json
import sqlite3
from pathlib import Path

import pytest
import yaml

from viva_wholecell_explorer import workbench_runs
from viva_wholecell_explorer.workbench_viewers import (
    DEFAULT_CACHE,
    _explorer_settings, _explorer_targets, _runs_dbs, find_run_output, get_viewers,
)


def _checkout(root, family="v2ecoli"):
    """Make ``root`` a checkout of a model family, as the Explorer recognises one (a .git and its package)."""
    from viva_wholecell_explorer.checkout import FAMILY_PACKAGES
    (root / ".git").mkdir(parents=True, exist_ok=True)
    (root / FAMILY_PACKAGES[family]).mkdir(exist_ok=True)
    (root / FAMILY_PACKAGES[family] / "__init__.py").write_text("")
    return root


def _run(ws, name, cache):
    d = ws / "out" / "browser" / "runs" / name
    d.mkdir(parents=True)
    (d / "meta.json").write_text(json.dumps({"cache_dir": str(cache)}))


def test_registered_as_a_launcher(tmp_path):
    v = {x["id"]: x for x in get_viewers(tmp_path)}["molecule-browser"]
    assert v["kind"] == "launcher" and callable(v["launch"])


def test_a_workspace_that_names_no_model_has_no_build(tmp_path):
    # not a model's checkout, and no ui.explorer in workspace.yaml: no model's build is assumed
    s = _explorer_settings(tmp_path)
    assert s["cache"] is None and s["port"] == 8334
    assert not {x["id"]: x for x in get_viewers(tmp_path)}["molecule-browser"]["applies"](tmp_path)
    out = __import__("viva_wholecell_explorer.workbench_viewers", fromlist=["x"])._explorer_launch(tmp_path)
    assert out["status"] == 404 and "ui.explorer.models" in out["error"]


def test_the_cache_is_not_taken_from_recorded_runs(tmp_path):
    # the newest run could be a variant with its own ParCa; it must not become the baseline
    _run(tmp_path, "b", "/caches/variant")
    assert _explorer_settings(tmp_path)["cache"] is None
    ws = _checkout(tmp_path / "m", next(iter(DEFAULT_CACHE)))
    _run(ws, "b", "/caches/variant")
    s = _explorer_settings(ws)
    assert s["cache"] == ws / DEFAULT_CACHE[next(iter(DEFAULT_CACHE))] and s["cache_source"] == "default"


def test_no_folder_of_its_own_is_looked_in(tmp_path):
    # a cache in any other folder (a fresh ParCa's, say) is the model only when workspace.yaml says so
    fam = next(iter(DEFAULT_CACHE))
    ws = _checkout(tmp_path / "m", fam)
    _run(ws, "b", "/caches/new")
    other = ws / "out" / "cache_fresh"
    other.mkdir(parents=True)
    (other / "simData.cPickle").write_bytes(b"")
    s = _explorer_settings(ws)
    assert s["cache"] == ws / DEFAULT_CACHE[fam] and s["cache_source"] == "default"


def test_workspace_yaml_wins(tmp_path):
    _run(tmp_path, "a", "/caches/old")
    (tmp_path / "workspace.yaml").write_text(
        "ui:\n  molecule_browser:\n    cache: out/my_cache\n    port: 9100\n")
    s = _explorer_settings(tmp_path)
    assert s["cache"] == tmp_path / "out" / "my_cache" and s["port"] == 9100


def test_new_config_key_is_read(tmp_path):
    (tmp_path / "workspace.yaml").write_text("ui:\n  explorer:\n    cache: out/x\n    port: 9101\n")
    s = _explorer_settings(tmp_path)
    assert s["port"] == 9101 and s["cache"] == tmp_path / "out/x" and "ui.explorer" in s["cache_source"]


def _fake_lineage(root, name="lin_s0", gens=(1, 2, 3), completed=3):
    import json
    d = root / "out" / name
    (d / "gen_dills").mkdir(parents=True)
    for g in gens:
        (d / "gen_dills" / f"gen{g}.dill").write_bytes(b"")
    (d / f"{name}_summary.json").write_text(json.dumps({
        "generations_completed": completed,
        "run_config": {"experiment_id": name, "seed": 0, "cache_dir": "out/cache", "start_gen": 1}}))
    return d


def test_lineage_lists_replayable_generations_only_up_to_what_the_run_made(tmp_path):
    from viva_wholecell_explorer.server import lineage_info
    d = _fake_lineage(tmp_path)
    info = lineage_info(d, {})
    assert info["is_lineage"] and info["saved_states"] == [1, 2, 3]
    assert info["replayable"] == [1, 2, 3]          # gen3.dill would start gen 4, which the run never made
    assert "--generation {N}" in info["command"]


def test_study_run_is_found_through_runs_db_and_opens_its_lineage(tmp_path):
    """A run row in a study's Simulations table opens its lineage page: the
    run's output folder comes from the study's runs.db (read-only)."""
    import json
    import sqlite3
    from viva_wholecell_explorer.workbench_viewers import _explorer_settings, _explorer_target, find_run_output
    d = _fake_lineage(tmp_path, "dnaa_x_s1")
    study = tmp_path / "workspace" / "studies" / "dnaa-x"
    study.mkdir(parents=True)
    con = sqlite3.connect(study / "runs.db")
    con.execute("CREATE TABLE runs_meta (run_id TEXT, params_json TEXT, emitter_path TEXT)")
    con.execute("INSERT INTO runs_meta VALUES (?, ?, ?)",
                ("dnaa_x_s1", json.dumps({"out_dir": "out/dnaa_x_s1"}), None))
    con.commit(); con.close()
    assert find_run_output(tmp_path, None, "dnaa_x_s1") == d.resolve()
    s = _explorer_settings(tmp_path)
    suffix, err = _explorer_target(tmp_path, s, None, "dnaa_x_s1")
    assert err is None and suffix.startswith("#lineage=") and "dnaa_x_s1" in suffix
    # an Explorer recording opens directly
    rec = s["runs_dir"] / "rec1"
    rec.mkdir(parents=True); (rec / "meta.json").write_text("{}")
    assert _explorer_target(tmp_path, s, None, "rec1") == ("?run=rec1", None)
    # a run whose data isn't on this machine opens the Explorer's All runs page
    # (which says so for that run) rather than erroring -- #895 lists/labels every
    # run instead of hiding or failing the ones that can't be opened here.
    assert _explorer_target(tmp_path, s, None, "missing") == ("#runs=missing", None)


def test_explorer_card_lists_every_workspace_run(tmp_path):
    """The card offers one row per run in the workspace (#1019: one row per on-machine
    study hid every run when no study's output was local), runs on this machine first,
    each saying its study and whether its output is here. Picking a row opens that run,
    however the workbench sends it: the Explore-tab card sends ``study or ref`` (never
    ``run``), the list card ``run``. So a row names its run as ref "run:<id>" and carries
    no ``study`` (with one, the card opened the study's All runs page instead; a
    "run:<id>" *study* gave 418 links to studies that do not exist). The Explorer's front
    page is not a row: the workbench's picker offers it first ("(default — no run)"); Explorer
    recordings are reached from there, not listed."""
    import json
    import sqlite3
    from viva_wholecell_explorer.workbench_viewers import _explorer_settings
    _fake_lineage(tmp_path, "dnaa_y_s0")
    study = tmp_path / "workspace" / "studies" / "dnaa-y"
    study.mkdir(parents=True)
    con = sqlite3.connect(study / "runs.db")
    con.execute("CREATE TABLE runs_meta (run_id TEXT, params_json TEXT, emitter_path TEXT)")
    con.execute("INSERT INTO runs_meta VALUES (?, ?, ?)", ("dnaa_y_s0", json.dumps({"out_dir": "out/dnaa_y_s0"}), None))
    con.execute("INSERT INTO runs_meta VALUES (?, ?, ?)", ("not_a_lineage", json.dumps({"out_dir": "out/nothing"}), None))
    con.commit(); con.close()
    rec = _explorer_settings(tmp_path)["runs_dir"] / "rec1"
    rec.mkdir(parents=True); (rec / "meta.json").write_text("{}")
    v = {x["id"]: x for x in get_viewers(tmp_path)}["molecule-browser"]
    assert "requires" not in v
    t = v["targets"](tmp_path)
    runs = ["dnaa_y_s0", "not_a_lineage"]                   # the study's runs.db above; dnaa_y_s0's output is here
    assert sorted(r["run"] for r in t) == runs                # every workspace run, once; not the recording rec1
    assert t[0]["run"] == "dnaa_y_s0"                         # on this machine first: the menu preselects it
    assert all("study" not in r and r["ref"] == "run:" + r["run"] for r in t)
    assert all(r["detail"].startswith("dnaa-y") for r in t)   # the study is still said
    assert "on this machine" in t[0]["detail"] and "not on this machine" in t[1]["detail"]
    # the runs given the workbench's per-run button: every workbench run, the one with no
    # output here too (it opens the All runs page, which says so), but not the Explorer
    # recording (not a workbench run)
    assert v["runs"](tmp_path) == ["dnaa_y_s0", "not_a_lineage"]
    import viva_wholecell_explorer.workbench_viewers as wv
    orig_port, orig_stale = wv._explorer_port, wv._explorer_stale
    wv._explorer_port = lambda ws, preferred: (preferred, True)          # this workspace's Explorer is up
    wv._explorer_stale = lambda port, ws_root=None: (False, None, "")                 # and current (never ask a real one)
    try:
        # the card sends the row's study: All runs, at that study
        assert wv._explorer_launch(tmp_path, "dnaa-y", None)["url"].endswith("/#runs=&study=dnaa-y")
        # a run row opens its run whichever way the workbench sends it: the Explore-tab card
        # (study or ref), the list card (run) -- and the same page as a per-run button
        for r in t:
            by_run = wv._explorer_launch(tmp_path, None, r["run"])["url"]
            assert wv._explorer_launch(tmp_path, r.get("study") or r["ref"], None)["url"] == by_run
            assert "study=" not in by_run
        # an older card's "run:<id>" row still opens that run
        assert "#lineage=" in wv._explorer_launch(tmp_path, wv.RUN_PREFIX + "dnaa_y_s0", None)["url"]
        # a run row in a study's Simulations table (study and run) still opens the run
        assert "#lineage=" in wv._explorer_launch(tmp_path, "dnaa-y", "dnaa_y_s0")["url"]
    finally:                     # restored: left patched, every later test saw an Explorer "up"
        wv._explorer_port, wv._explorer_stale = orig_port, orig_stale


def test_the_card_shows_before_the_cache_is_built_and_says_how_to_build_it(tmp_path):
    # hiding it until out/cache existed left a new user no way to find the Explorer
    import socket
    from viva_wholecell_explorer.workbench_viewers import _explorer_applies, _explorer_launch
    with socket.socket() as sk:                  # a port nothing listens on (not 8334, which may have
        sk.bind(("127.0.0.1", 0))                # an Explorer running); set before the settings are read
        port = sk.getsockname()[1]
    (tmp_path / "workspace.yaml").write_text(f"ui:\n  explorer:\n    port: {port}\n")
    assert not _explorer_applies(tmp_path)                       # not a model checkout: not shown
    _checkout(tmp_path)
    assert _explorer_applies(tmp_path)                           # a checkout that can build one: shown
    out = _explorer_launch(tmp_path)
    assert out["status"] == 404 and "scripts/build_cache.py" in out["error"]


def test_the_card_never_opens_an_explorer_serving_another_workspace(tmp_path, monkeypatch):
    # another checkout's Explorer on the default port was opened by the card: wrong runs, wrong model
    import viva_wholecell_explorer.workbench_viewers as wv
    other, mine = tmp_path / "other", tmp_path / "mine"
    other.mkdir(); mine.mkdir()
    serving = {8334: str(other)}                                 # 8334: an Explorer for "other"
    monkeypatch.setattr(wv, "_explorer_serving", lambda port: serving.get(port))
    monkeypatch.setattr(wv, "_port_free", lambda port: port not in serving)
    assert wv._explorer_port(mine, 8334) == (8335, False)        # left alone: start on the next free port
    serving[8336] = str(mine)
    assert wv._explorer_port(mine, 8334) == (8336, True)         # this workspace's own: reused


def test_the_explorer_parses_yaml_with_the_c_parser_and_gets_the_same_result(monkeypatch):
    # with the pure-Python parser, reading the workbench's study.yaml files at start-up held the
    # interpreter for ~20 s and the first page sat blank behind it
    import yaml
    from viva_wholecell_explorer import server
    if not yaml.__with_libyaml__:
        import pytest
        pytest.skip("PyYAML built without libyaml")
    monkeypatch.setattr(yaml, "safe_load", yaml.safe_load)            # undone after the test
    doc = "runs:\n  - {id: a, 'note': \"x: y\", seeds: [1, 2]}\n  - id: b\n    when: 2026-11-05\n"
    want = yaml.safe_load(doc)
    assert server._fast_yaml() is True and server._fast_yaml() is False   # once
    assert yaml.safe_load(doc) == want


def test_a_workspace_with_no_runs_opens_the_explorer_with_no_run(tmp_path, monkeypatch):
    # the Explorer opens without a run (search, regulation, parameters need only the model): the
    # workbench's picker offers that first ("(default — no run)"), so the rows are only runs
    from viva_wholecell_explorer.workbench_viewers import _explorer_launch
    _checkout(tmp_path)
    card = {x["id"]: x for x in get_viewers(tmp_path)}["molecule-browser"]
    assert card["targets"](tmp_path) == []
    # no cache here: the launch says how to build one instead of failing
    r = _explorer_launch(tmp_path)
    assert r["status"] == 404 and "build_cache.py" in r["error"]
    # with the Explorer running, the picker's no-run choice opens its front page: no run in the URL
    import viva_wholecell_explorer.workbench_viewers as wv
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: (port, True))
    monkeypatch.setattr(wv, "_explorer_stale", lambda port, ws_root=None: (False, None, ""))   # never ask a real Explorer
    assert _explorer_launch(tmp_path) == {"url": "http://127.0.0.1:8334/", "proxy": True}
    # the front-page row older cards offered still opens the front page
    for old in ({"run": "model:"}, {"study": "model:"}):
        assert _explorer_launch(tmp_path, **old) == {"url": "http://127.0.0.1:8334/", "proxy": True}


@pytest.mark.needs_model
def test_the_explorer_without_a_cache_exits_with_what_to_run(tmp_path):
    import pytest
    from viva_wholecell_explorer.server import main
    with pytest.raises(SystemExit) as e:
        main(["--cache", str(tmp_path / "nocache"), "--index-dir", str(tmp_path / "idx"),
              "--runs-dir", str(tmp_path / "runs"), "--port", "0"])
    msg = str(e.value.code)
    assert "No model cache at" in msg and "scripts/build_cache.py" in msg and "--cache" in msg


def test_an_explorer_running_older_code_is_restarted_unless_a_replay_needs_it(monkeypatch):
    """After a pull or a branch switch, a running Explorer keeps serving the code it started
    with. The launcher compares that with the code on disk now and restarts it -- but not
    while a replay is running or queued there."""
    import viva_wholecell_explorer.replays as rp
    import viva_wholecell_explorer.workbench_viewers as wv
    replies = {}
    monkeypatch.setattr(wv, "_explorer_get", lambda port, path: replies.get(path, {}))
    monkeypatch.setattr(rp, "code_fingerprint", lambda repo=None: "new")

    replies["/api/meta"] = {"started": {"fingerprint": "new", "pid": 11}}
    assert wv._explorer_stale(8334) == (False, None, "")               # current: reused
    replies["/api/meta"] = {}
    assert wv._explorer_stale(8334) == (False, None, "")               # too old to say: left alone
    replies["/api/meta"] = {"started": {"fingerprint": "old", "pid": 11}}
    assert wv._explorer_stale(8334) == (True, 11, "")                   # older code, idle: restart
    replies["/api/replay"] = {"state": "running"}
    stale, pid, why = wv._explorer_stale(8334)
    assert stale and pid is None and "replay" in why                     # busy: not restarted
    replies["/api/replay"] = {"state": "done", "queue": [{"generation": 3}]}
    assert wv._explorer_stale(8334)[1] is None                           # a queue counts too


def test_the_launcher_restarts_a_stale_explorer_on_the_same_port(tmp_path, monkeypatch):
    _checkout(tmp_path)                      # a model's workspace: its checkout
    import viva_wholecell_explorer.workbench_viewers as wv
    cache = tmp_path / "out" / "cache"
    cache.mkdir(parents=True)
    (cache / "simData.cPickle").write_bytes(b"")
    stopped, started = [], []
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: (port, True))
    monkeypatch.setattr(wv, "_explorer_stale", lambda port, ws_root=None: (True, 4242, ""))
    monkeypatch.setattr(wv, "_stop_explorer", lambda port, pid: stopped.append((port, pid)) or True)
    monkeypatch.setattr(wv, "_explorer_up", lambda port: bool(started))
    import subprocess
    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **kw: started.append(cmd))
    r = wv._explorer_launch(tmp_path)
    assert stopped == [(8334, 4242)] and started and "--port" in started[0] and "8334" in started[0]
    assert r == {"url": "http://127.0.0.1:8334/", "proxy": True}
    # busy: reused, and the launch says why it was not restarted
    started.clear(); stopped.clear()
    monkeypatch.setattr(wv, "_explorer_stale", lambda port, ws_root=None: (True, None, "a replay is running"))
    r = wv._explorer_launch(tmp_path)
    assert not stopped and not started and "not restarted" in r["note"]


def test_a_stale_explorer_slow_to_free_its_port_is_replaced_on_the_next_one(tmp_path, monkeypatch):
    """Stopping it can outlast the wait for its port: the launch then starts the new Explorer on
    the next free port, rather than returning the address of the one it just stopped."""
    _checkout(tmp_path)                      # a model's workspace: its checkout
    import subprocess
    import viva_wholecell_explorer.workbench_viewers as wv
    cache = tmp_path / "out" / "cache"
    cache.mkdir(parents=True)
    (cache / "simData.cPickle").write_bytes(b"")
    started = []
    ports = iter([(8334, True), (8335, False)])            # first the stale one; after the stop, the next free
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: next(ports))
    monkeypatch.setattr(wv, "_explorer_stale", lambda port, ws_root=None: (True, 4242, ""))
    monkeypatch.setattr(wv, "_stop_explorer", lambda port, pid: False)        # port not free in time
    monkeypatch.setattr(wv, "_explorer_up", lambda port: bool(started) and port == 8335)
    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **kw: started.append(cmd))
    r = wv._explorer_launch(tmp_path)
    assert started and started[0][started[0].index("--port") + 1] == "8335"
    assert r == {"url": "http://127.0.0.1:8335/", "proxy": True}


def test_a_launch_whose_explorer_exits_says_why_at_once(tmp_path, monkeypatch):
    """An Explorer that exits as it starts (a missing package, a broken cache) will never answer:
    the launch says so at once, with what it printed, instead of asking until its tries run out.
    The launch runs in the workbench's one worker for the workspace, so that wait held every other
    workbench call (EnvWorkerUnavailable)."""
    _checkout(tmp_path)                      # a model's workspace: its checkout
    import subprocess
    import sys
    import viva_wholecell_explorer.workbench_viewers as wv
    from viva_wholecell_explorer.workbench_viewers import _explorer_launch, _explorer_settings
    cache = _explorer_settings(tmp_path)["cache"]
    cache.mkdir(parents=True)
    (cache / "simData.cPickle").write_bytes(b"")
    said = "No module named viva_wholecell_explorer"
    real = subprocess.Popen
    started = []
    def exits_at_once(cmd, **kw):            # the launch's own process, swapped for one that fails as it starts
        started.append(cmd)
        return real([sys.executable, "-c", f"import sys; print({said!r}); sys.exit(3)"], **kw)
    monkeypatch.setattr(subprocess, "Popen", exits_at_once)
    asked = []
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: (port, False))
    monkeypatch.setattr(wv, "_explorer_up", lambda port: asked.append(port) or False)
    r = _explorer_launch(tmp_path)
    assert started and "viva_wholecell_explorer" in started[0]
    assert r["status"] == 503 and said in r["error"] and "exit code 3" in r["error"]
    assert len(asked) < 120 // 4              # far fewer asks than a launch that waits out its tries


def test_a_run_with_its_output_here_opens_on_its_first_generation(tmp_path):
    """A run that kept per-tick output opens the Explorer's home page with its first recorded
    generation -- the lowest one, whatever generation the run started from -- named as the Explorer
    names it; one that kept only saved states opens its lineage page (nothing to show without a replay)."""
    import json
    import pyarrow as pa
    import pyarrow.parquet as pq
    from urllib.parse import unquote
    from viva_wholecell_explorer import recorded
    from viva_wholecell_explorer.workbench_viewers import _explorer_settings, _explorer_target
    name, gens = "resumed_s3", [7, 5, 6]                     # started at 5, listed out of order
    d = _fake_lineage(tmp_path, name, gens=gens)
    summary = d / f"{name}_summary.json"
    sj = json.loads(summary.read_text())
    sj["gens"] = [{"gen": g} for g in gens]
    summary.write_text(json.dumps(sj))
    hist = d / "history" / f"experiment_id={name}" / "generation=5"
    hist.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 1.0]}), hist / "0.pq")
    s = _explorer_settings(tmp_path)
    suffix, err = _explorer_target(tmp_path, s, None, name)
    assert err is None and suffix.startswith("?run=")
    assert unquote(suffix[len("?run="):]) == recorded.run_name(name, min(gens))
    # the same run with no per-tick output: its lineage page
    (hist / "0.pq").unlink()
    suffix, err = _explorer_target(tmp_path, s, None, name)
    assert err is None and suffix.startswith("#lineage=")


# --- the picker's words, and the card's rows (moved from v2ecoli's test_explorer_workbench_entry) ---

CASES = {
    "kind_only":     ({"emitter": "parquet"}, "no location recorded"),
    "path_missing":  ({"out_dir": "out/not_here_s0"}, "not on this machine"),
    "sqlite_kind":   ({"emitter": "sqlite", "note": "dispatched in a batch"}, "no location recorded"),
    "explicit_none": ({"emitter": "none"}, "no output recorded"),
    "name_only":     ({"kind": "simulation"}, "no output recorded"),
    "parquet_path":  ({"parquet": "../elsewhere/runs_x"}, "not on this machine"),
}


@pytest.fixture
def rows(tmp_path, monkeypatch):
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [])      # study.yaml only
    sd = tmp_path / "workspace" / "studies" / "st"
    sd.mkdir(parents=True)
    (sd / "study.yaml").write_text(yaml.safe_dump({"title": "A study", "runs": [
        dict(entry, run_id=rid) for rid, (entry, _) in CASES.items()]}))
    workbench_runs._REG.clear()
    return {r["run_id"]: r for r in workbench_runs.workspace_runs(tmp_path)}


def test_the_picker_says_it_in_a_few_words(rows, monkeypatch):
    from viva_wholecell_explorer import workbench_viewers as wv
    monkeypatch.setattr(workbench_runs, "workspace_runs", lambda ws: list(rows.values()))
    detail = {r["run"]: r["detail"] for r in wv._explorer_run_rows("unused")}
    for rid, (_, want) in CASES.items():
        status = detail[rid].split(" · ")[-1]
        assert status == want and len(status.split()) <= 4, (rid, detail[rid])


# --- the card: one row per study, not per replay ---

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


def test_card_lists_the_study_not_each_replay(tmp_path):
    # replays are opened from their run's page in the Explorer (and its run menu),
    # not listed on the card: the card has one row per study
    from viva_wholecell_explorer.workbench_viewers import _explorer_targets
    lin = _lineage(tmp_path)
    _replay(tmp_path, lin, 2)
    _replay(tmp_path, lin, 1, identical=False)
    db = tmp_path / "workspace" / "studies" / "s1" / "runs.db"
    db.parent.mkdir(parents=True)
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE runs_meta (run_id TEXT, params_json TEXT)")
    con.execute("INSERT INTO runs_meta VALUES (?, ?)", ("lin_s0", json.dumps({"out_dir": "out/lin_s0"})))
    con.commit()
    con.close()
    rows = _explorer_targets(tmp_path)
    assert rows == [{"study": "s1", "label": "s1", "detail": "1 run · 1 on this machine"}]




# --- finding a run's output (moved from v2ecoli's test_workbench_viewers_run_selection) ---

def _mk_runs_db(path: Path, rows: list[tuple]) -> None:
    """A minimal runs.db whose runs_meta has the columns the viewers read."""
    path.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(path)
    con.execute("CREATE TABLE runs_meta (run_id TEXT, params_json TEXT, emitter_path TEXT)")
    con.executemany("INSERT INTO runs_meta VALUES (?, ?, ?)", rows)
    con.commit()
    con.close()


def _workspace_layout_ws(tmp_path: Path) -> Path:
    (tmp_path / "workspace.yaml").write_text(
        "name: t\nlayout:\n  studies: workspace/studies\n", encoding="utf-8")
    _mk_runs_db(
        tmp_path / "workspace/studies/mystudy/runs.db",
        [
            ("run_lineage", "{}", "../../out/run_lineage"),  # a multigen lineage
            ("run_plain", "{}", "../../out/run_plain"),      # a plain run w/ output
            ("run_noout", "{}", "../../out/does_not_exist"),  # no output on disk
        ],
    )
    # outputs resolve relative to the runs.db dir: workspace/studies/mystudy/../../out
    (tmp_path / "workspace/out/run_lineage").mkdir(parents=True)
    (tmp_path / "workspace/out/run_lineage/generation_summary.json").write_text("{}")
    (tmp_path / "workspace/out/run_plain").mkdir(parents=True)
    return tmp_path


def test_runs_dbs_finds_workspace_layout(tmp_path):
    ws = _workspace_layout_ws(tmp_path)
    dbs = _runs_dbs(ws, None)
    assert [p.name for p in dbs] == ["runs.db"]
    assert dbs[0].resolve() == (ws / "workspace/studies/mystudy/runs.db").resolve()


def test_runs_dbs_finds_root_layout(tmp_path):
    # studies/ at the ROOT — the old hardcoded workspace/ glob found 0 here.
    (tmp_path / "workspace.yaml").write_text(
        "name: t\nlayout:\n  studies: studies\n", encoding="utf-8")
    _mk_runs_db(tmp_path / "studies/s/runs.db", [("r", "{}", "../../out/r")])
    dbs = _runs_dbs(tmp_path, None)
    assert [p.resolve() for p in dbs] == [(tmp_path / "studies/s/runs.db").resolve()]


def test_find_run_output_resolves_emitter_path_relative_to_db_dir(tmp_path):
    ws = _workspace_layout_ws(tmp_path)
    assert find_run_output(ws, None, "run_lineage").resolve() == (
        ws / "workspace/out/run_lineage").resolve()
    assert find_run_output(ws, None, "run_plain").resolve() == (
        ws / "workspace/out/run_plain").resolve()


def test_find_run_output_none_when_no_output(tmp_path):
    ws = _workspace_layout_ws(tmp_path)
    # must NOT climb to an existing parent (workspace/out) for a missing run dir
    assert find_run_output(ws, None, "run_noout") is None


def test_explorer_targets_counts_every_run_in_its_study_row(tmp_path):
    # PR #895: list every run the workbench recorded and label which can be opened here.
    # The card now has one row per study (the workbench's viewer contract), so every run
    # is counted in its study's row, and the ones that cannot be opened here are not.
    ws = _workspace_layout_ws(tmp_path)
    rows = _explorer_targets(ws)
    assert rows == [{"study": "mystudy", "label": "mystudy", "detail": "3 runs · 1 on this machine"}]


def test_explorer_targets_leaves_off_a_study_with_no_run_here(tmp_path):
    # Like the Pathway Tools card (studies with exported files only), a study none of whose
    # runs' output is on this machine is left off: the Explorer could show only its run names.
    ws = _workspace_layout_ws(tmp_path)
    _mk_runs_db(ws / "workspace/studies/elsewhere/runs.db",
                [("run_remote", "{}", "../../out/not_here")])
    assert [r["study"] for r in _explorer_targets(ws)] == ["mystudy"]


# --- each model's own defaults ---

def test_each_model_opens_its_own_cache_and_is_named_after_itself(tmp_path):
    """The default cache, the card's title and the how-to-build hint follow the workspace's model, from
    the package's own tables (DEFAULT_CACHE, BUILD_HINT, the model's name)."""
    import socket
    from viva_wholecell_explorer import checkout
    from viva_wholecell_explorer.workbench_viewers import BUILD_HINT, DEFAULT_CACHE, _explorer_launch
    for family in DEFAULT_CACHE:
        ws = _checkout(tmp_path / family, family)
        with socket.socket() as sk:             # a port nothing listens on
            sk.bind(("127.0.0.1", 0))
            port = sk.getsockname()[1]
        (ws / "workspace.yaml").write_text(f"ui:\n  explorer:\n    port: {port}\n")
        s = _explorer_settings(ws)
        assert s["cache"] == ws / DEFAULT_CACHE[family] and s["cache_source"] == "default"
        card = {x["id"]: x for x in get_viewers(ws)}["molecule-browser"]
        assert card["title"] == f"Whole-Cell Explorer ({checkout.FAMILY_NAMES[family]})" and card["applies"](ws)
        out = _explorer_launch(ws)
        hint = BUILD_HINT[family].format(py="", cache=s["cache"]).split()[0]
        assert out["status"] == 404 and str(s["cache"]) in out["error"] and hint in out["error"]


def test_a_workspace_names_the_models_it_reads_installed_or_checked_out(tmp_path, monkeypatch):
    """``ui.explorer.models``: the first opens (here a package installed in the workspace's environment), the
    rest are offered to compare (here a checkout, with its build). The Explorer is started with exactly those."""
    import subprocess
    import viva_wholecell_explorer.workbench_viewers as wv
    from viva_wholecell_explorer.checkout import FAMILY_NAMES, FAMILY_PACKAGES
    fams = sorted(FAMILY_PACKAGES)
    first, second = fams[0], fams[1]
    other = _checkout(tmp_path / "other", second)
    (tmp_path / "workspace.yaml").write_text(yaml.safe_dump({"ui": {"explorer": {"models": [
        {"package": FAMILY_PACKAGES[first]},
        {"checkout": "other", "build": "other/its_build"},
        {"neither": "ignored"}]}}}))
    s = _explorer_settings(tmp_path)
    assert s["model"] == f"package:{FAMILY_PACKAGES[first]}" and s["cache"] is None
    assert s["compare"] == [[str(other.resolve()), str(tmp_path / "other/its_build")]]
    card = {x["id"]: x for x in get_viewers(tmp_path)}["molecule-browser"]
    assert card["applies"](tmp_path) and card["title"] == f"Whole-Cell Explorer ({FAMILY_NAMES[first]})"
    started = []
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: (port, False))
    monkeypatch.setattr(wv, "_explorer_up", lambda port: bool(started))
    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **kw: started.append(cmd))
    wv._explorer_launch(tmp_path)
    cmd = started[0]
    assert "--cache" not in cmd                                     # the installed model finds its own build
    assert cmd[cmd.index("--model-repo") + 1] == s["model"]
    i = cmd.index("--compare-with")
    assert cmd[i + 1: i + 3] == s["compare"][0]
