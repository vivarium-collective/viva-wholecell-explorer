"""The workbench card for the Output Explorer (v2ecoli.workbench_viewers)."""
import json
import os
import shutil

import pytest

import v2ecoli.workbench_viewers as wv
from v2ecoli.workbench_viewers import get_viewers

FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures", "explore_mini")

pytestmark = pytest.mark.fast


def _ws(tmp_path):
    """A workspace with the fixture's two experiments under out/ and a fake cache."""
    shutil.copytree(FIXTURE, tmp_path / "out" / "runs")
    (tmp_path / "out" / "cache").mkdir(parents=True)
    (tmp_path / "out" / "cache" / "simData.cPickle").write_bytes(b"x")
    return tmp_path


def test_registered_as_a_launcher_with_one_row_per_experiment(tmp_path):
    ws = _ws(tmp_path)
    v = {x["id"]: x for x in get_viewers(ws)}["output-explorer"]
    assert v["kind"] == "launcher" and callable(v["launch"]) and "requires" not in v
    rows = v["targets"](ws)
    assert [r["run"] for r in rows] == ["baseline-mini", "tfmatrix-mini"]
    assert rows[0]["study"] == "run:baseline-mini"
    assert rows[0]["detail"].startswith("2 cells · out/runs/baseline-mini")
    assert rows[1]["detail"].startswith("1 cell · ")


def test_applies_needs_marimo_and_a_cache(tmp_path, monkeypatch):
    ws = _ws(tmp_path)
    monkeypatch.setattr(wv, "_oe_importable", lambda: True)
    assert wv._oe_applies(ws)
    monkeypatch.setattr(wv, "_oe_importable", lambda: False)
    assert not wv._oe_applies(ws)
    monkeypatch.setattr(wv, "_oe_importable", lambda: True)
    assert not wv._oe_applies(tmp_path / "elsewhere")   # no cache, no build script


def test_settings_follow_workspace_yaml(tmp_path):
    ws = _ws(tmp_path)
    s = wv._oe_settings(ws)
    assert s["port"] == 8335 and s["sim_data"] == ws / "out" / "cache" / "simData.cPickle"
    assert s["pathways"] is None
    (ws / "workspace.yaml").write_text(
        "ui:\n  explorer:\n    cache: out/other\n  output_explorer:\n    port: 9300\n    pathways: data/pw.tsv\n")
    s = wv._oe_settings(ws)
    assert s["port"] == 9300 and s["sim_data"] == ws / "out" / "other" / "simData.cPickle"
    assert s["pathways"] == str(ws / "data" / "pw.tsv")


def test_launch_starts_once_reuses_and_deep_links(tmp_path, monkeypatch):
    ws = _ws(tmp_path)
    monkeypatch.setattr(wv, "_oe_importable", lambda: True)
    started = []

    class _Popen:
        def __init__(self, cmd, **kw):
            started.append(cmd)
            kw["stdout"].write(b"fake marimo\n")

    # subprocess / time are imported inside _oe_launch, so patch the real modules
    import subprocess as _sp
    monkeypatch.setattr(_sp, "Popen", _Popen)
    up = {"ports": set()}
    monkeypatch.setattr(wv, "_oe_up", lambda port: port in up["ports"])
    monkeypatch.setattr(wv, "_port_free", lambda port: port != 8335)   # 8335 busy → 8336
    import time as _t
    monkeypatch.setattr(_t, "sleep", lambda s: up["ports"].add(8336))

    r = wv._oe_launch(ws, study="run:baseline-mini")
    assert r == {"url": "http://127.0.0.1:8336/?experiment=baseline-mini"}
    assert len(started) == 1
    cmd = started[0]
    assert cmd[1:3] == ["-m", "v2ecoli.explore.cli"] and "--headless" in cmd
    assert cmd[cmd.index("--out") + 1] == str(ws.resolve()) and cmd[cmd.index("--port") + 1] == "8336"
    assert cmd[cmd.index("--sim-data") + 1] == str(ws / "out" / "cache" / "simData.cPickle")
    state = json.loads((ws / "out" / "explore" / "server.json").read_text())
    assert state["port"] == 8336 and state["workspace"] == str(ws.resolve())
    # a second launch reuses the running server (no new process), another row deep-links
    r2 = wv._oe_launch(ws, run="tfmatrix-mini")
    assert r2 == {"url": "http://127.0.0.1:8336/?experiment=tfmatrix-mini"} and len(started) == 1
    assert wv._oe_launch(ws) == {"url": "http://127.0.0.1:8336/"}
    # a stale state file (server gone) starts again
    up["ports"].clear()
    monkeypatch.setattr(_t, "sleep", lambda s: up["ports"].add(8336))
    assert wv._oe_launch(ws)["url"].startswith("http://127.0.0.1:8336/") and len(started) == 2


def test_launch_errors_are_actionable(tmp_path, monkeypatch):
    ws = _ws(tmp_path)
    monkeypatch.setattr(wv, "_oe_importable", lambda: False)
    r = wv._oe_launch(ws)
    assert r["status"] == 404 and "explore" in r["error"]
    monkeypatch.setattr(wv, "_oe_importable", lambda: True)
    os.remove(ws / "out" / "cache" / "simData.cPickle")
    r = wv._oe_launch(ws)
    assert r["status"] == 404 and "build_cache" in r["error"]
