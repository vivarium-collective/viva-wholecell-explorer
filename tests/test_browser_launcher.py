"""The workbench launcher for the v2ecoli Explorer picks its cache explicitly."""
import json

from v2ecoli.workbench_viewers import _explorer_settings, get_viewers


def _run(ws, name, cache):
    d = ws / "out" / "browser" / "runs" / name
    d.mkdir(parents=True)
    (d / "meta.json").write_text(json.dumps({"cache_dir": str(cache)}))


def test_registered_as_a_launcher(tmp_path):
    v = {x["id"]: x for x in get_viewers(tmp_path)}["molecule-browser"]
    assert v["kind"] == "launcher" and callable(v["launch"])


def test_cache_defaults_to_out_cache(tmp_path):
    s = _explorer_settings(tmp_path)
    assert s["cache"] == tmp_path / "out" / "cache" and s["cache_source"] == "default"
    assert s["port"] == 8334


def test_the_cache_is_not_taken_from_recorded_runs(tmp_path):
    # the newest run could be a variant with its own ParCa; it must not become the baseline
    _run(tmp_path, "b", "/caches/variant")
    s = _explorer_settings(tmp_path)
    assert s["cache"] == tmp_path / "out" / "cache" and s["cache_source"] == "default"


def test_no_folder_of_its_own_is_looked_in(tmp_path):
    # a cache in any other folder (a fresh ParCa's, say) is the model only when workspace.yaml says so
    _run(tmp_path, "b", "/caches/new")
    other = tmp_path / "out" / "cache_fresh"
    other.mkdir(parents=True)
    (other / "simData.cPickle").write_bytes(b"")
    s = _explorer_settings(tmp_path)
    assert s["cache"] == tmp_path / "out" / "cache" and s["cache_source"] == "default"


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
    from ecoli_explorer.server import lineage_info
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
    from v2ecoli.workbench_viewers import _explorer_settings, _explorer_target, find_run_output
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
    page is the last row; Explorer recordings are reached from there, not listed."""
    import json
    import sqlite3
    from v2ecoli.workbench_viewers import _explorer_settings, MODEL_ONLY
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
    *t, home = v["targets"](tmp_path)
    # last: the workbench's menu preselects the first row, which stays a study
    assert home == MODEL_ONLY and "study" not in home        # no study, so no back-link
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
    import v2ecoli.workbench_viewers as wv
    orig_port, orig_stale = wv._explorer_port, wv._explorer_stale
    wv._explorer_port = lambda ws, preferred: (preferred, True)          # this workspace's Explorer is up
    wv._explorer_stale = lambda port: (False, None, "")                 # and current (never ask a real one)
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
    from v2ecoli.workbench_viewers import _explorer_applies, _explorer_launch
    with socket.socket() as sk:                  # a port nothing listens on (not 8334, which may have
        sk.bind(("127.0.0.1", 0))                # an Explorer running); set before the settings are read
        port = sk.getsockname()[1]
    (tmp_path / "workspace.yaml").write_text(f"ui:\n  explorer:\n    port: {port}\n")
    assert not _explorer_applies(tmp_path)                       # not a v2ecoli checkout: not shown
    (tmp_path / "scripts").mkdir()
    (tmp_path / "scripts" / "build_cache.py").write_text("")
    assert _explorer_applies(tmp_path)                           # a checkout that can build one: shown
    out = _explorer_launch(tmp_path)
    assert out["status"] == 404 and "scripts/build_cache.py" in out["error"]


def test_the_card_never_opens_an_explorer_serving_another_workspace(tmp_path, monkeypatch):
    # another checkout's Explorer on the default port was opened by the card: wrong runs, wrong model
    import v2ecoli.workbench_viewers as wv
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
    from ecoli_explorer import server
    if not yaml.__with_libyaml__:
        import pytest
        pytest.skip("PyYAML built without libyaml")
    monkeypatch.setattr(yaml, "safe_load", yaml.safe_load)            # undone after the test
    doc = "runs:\n  - {id: a, 'note': \"x: y\", seeds: [1, 2]}\n  - id: b\n    when: 2026-11-05\n"
    want = yaml.safe_load(doc)
    assert server._fast_yaml() is True and server._fast_yaml() is False   # once
    assert yaml.safe_load(doc) == want


def test_a_workspace_with_no_runs_still_has_a_launch_row(tmp_path, monkeypatch):
    # the Explorer opens without a run (search, regulation, parameters need only the model);
    # without a row the workbench card shows no button at all
    from v2ecoli.workbench_viewers import MODEL_ONLY, _explorer_launch
    card = {x["id"]: x for x in get_viewers(tmp_path)}["molecule-browser"]
    rows = card["targets"](tmp_path)
    assert rows == [MODEL_ONLY] and MODEL_ONLY["run"]        # the workbench drops a row with no key
    # no cache here: the launch says how to build one instead of failing
    r = _explorer_launch(tmp_path, run=MODEL_ONLY["run"])
    assert r["status"] == 404 and "build_cache.py" in r["error"]
    # with the Explorer running, the row opens its front page: no run in the URL
    import v2ecoli.workbench_viewers as wv
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: (port, True))
    monkeypatch.setattr(wv, "_explorer_stale", lambda port: (False, None, ""))   # never ask a real Explorer
    assert _explorer_launch(tmp_path, run=MODEL_ONLY["run"]) == {"url": "http://127.0.0.1:8334/", "proxy": True}
    # the workbench's Open sends only a row's study, so this row arrives with nothing
    assert _explorer_launch(tmp_path) == {"url": "http://127.0.0.1:8334/", "proxy": True}
    # an older card's Model only row
    assert _explorer_launch(tmp_path, study="model:") == {"url": "http://127.0.0.1:8334/", "proxy": True}


def test_the_explorer_without_a_cache_exits_with_what_to_run(tmp_path):
    import pytest
    from ecoli_explorer.server import main
    with pytest.raises(SystemExit) as e:
        main(["--cache", str(tmp_path / "nocache"), "--index-dir", str(tmp_path / "idx"),
              "--runs-dir", str(tmp_path / "runs"), "--port", "0"])
    msg = str(e.value.code)
    assert "No model cache at" in msg and "scripts/build_cache.py" in msg and "--cache" in msg


def test_an_explorer_running_older_code_is_restarted_unless_a_replay_needs_it(monkeypatch):
    """After a pull or a branch switch, a running Explorer keeps serving the code it started
    with. The launcher compares that with the code on disk now and restarts it -- but not
    while a replay is running or queued there."""
    import ecoli_explorer.replays as rp
    import v2ecoli.workbench_viewers as wv
    replies = {}
    monkeypatch.setattr(wv, "_explorer_get", lambda port, path: replies.get(path, {}))
    monkeypatch.setattr(rp, "code_fingerprint", lambda: "new")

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
    import v2ecoli.workbench_viewers as wv
    cache = tmp_path / "out" / "cache"
    cache.mkdir(parents=True)
    (cache / "simData.cPickle").write_bytes(b"")
    stopped, started = [], []
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: (port, True))
    monkeypatch.setattr(wv, "_explorer_stale", lambda port: (True, 4242, ""))
    monkeypatch.setattr(wv, "_stop_explorer", lambda port, pid: stopped.append((port, pid)) or True)
    monkeypatch.setattr(wv, "_explorer_up", lambda port: bool(started))
    import subprocess
    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **kw: started.append(cmd))
    r = wv._explorer_launch(tmp_path)
    assert stopped == [(8334, 4242)] and started and "--port" in started[0] and "8334" in started[0]
    assert r == {"url": "http://127.0.0.1:8334/", "proxy": True}
    # busy: reused, and the launch says why it was not restarted
    started.clear(); stopped.clear()
    monkeypatch.setattr(wv, "_explorer_stale", lambda port: (True, None, "a replay is running"))
    r = wv._explorer_launch(tmp_path)
    assert not stopped and not started and "not restarted" in r["note"]


def test_a_stale_explorer_slow_to_free_its_port_is_replaced_on_the_next_one(tmp_path, monkeypatch):
    """Stopping it can outlast the wait for its port: the launch then starts the new Explorer on
    the next free port, rather than returning the address of the one it just stopped."""
    import subprocess
    import v2ecoli.workbench_viewers as wv
    cache = tmp_path / "out" / "cache"
    cache.mkdir(parents=True)
    (cache / "simData.cPickle").write_bytes(b"")
    started = []
    ports = iter([(8334, True), (8335, False)])            # first the stale one; after the stop, the next free
    monkeypatch.setattr(wv, "_explorer_port", lambda ws, port: next(ports))
    monkeypatch.setattr(wv, "_explorer_stale", lambda port: (True, 4242, ""))
    monkeypatch.setattr(wv, "_stop_explorer", lambda port, pid: False)        # port not free in time
    monkeypatch.setattr(wv, "_explorer_up", lambda port: bool(started) and port == 8335)
    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **kw: started.append(cmd))
    r = wv._explorer_launch(tmp_path)
    assert started and started[0][started[0].index("--port") + 1] == "8335"
    assert r == {"url": "http://127.0.0.1:8335/", "proxy": True}
