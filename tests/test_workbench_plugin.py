"""The Explorer's workbench plugin: when a workspace turns it on, its read-only routes become chat tools
(they are in the workbench's OpenAPI, all GET, so Ask mode sees them), each carries the answering rules
where the chat model reads them, and each forwards to this workspace's Explorer -- refusing, never
starting one, when none is running."""
from __future__ import annotations

import threading
from types import SimpleNamespace

import pytest

pytest.importorskip("vivarium_workbench.plugins")
from fastapi import FastAPI                                    # noqa: E402
from fastapi.testclient import TestClient                      # noqa: E402
from vivarium_workbench.plugins import load_plugins            # noqa: E402

from viva_wholecell_explorer import workbench_plugin               # noqa: E402
from test_browser_ask import OUT, SERIES, TIME, _lineage, expected   # noqa: E402 -- the chat tests' synthetic run

BASE = f"/api/plugins/{workbench_plugin.NAME}/explorer"
OPS = {"runs", "focus", "signals", "summarize", "compare", "source", "checks", "check_answer", "changed_by", "regulated_by", "causes", "groups", "contributions", "parameter", "plot"}
DESCRIBE_LIMIT = 1500       # describe_operation shows this much of an operation's description


def _app(tmp_path, enabled=True):
    app = FastAPI()
    load_plugins(app, tmp_path, discovered=[workbench_plugin.ExplorerPlugin()],
                 env={"VIVARIUM_WORKBENCH_PLUGINS": workbench_plugin.NAME if enabled else ""})
    return app


def _ops(app):
    return {(p, m): op for p, item in app.openapi()["paths"].items() for m, op in item.items()
            if p.startswith(BASE)}


def test_routes_appear_only_when_the_workspace_turns_the_plugin_on(tmp_path):
    assert not _ops(_app(tmp_path, enabled=False))
    ops = _ops(_app(tmp_path))
    assert {p.rsplit("/", 1)[-1] for p, _ in ops} == OPS
    assert {m for _, m in ops} == {"get"}                     # read-only: Ask mode keeps every one


def test_every_route_carries_the_rules_where_the_model_reads_them(tmp_path):
    for (p, _), op in _ops(_app(tmp_path)).items():
        d = op.get("description") or ""
        assert workbench_plugin.RULES in d[:DESCRIBE_LIMIT], p


def test_every_route_takes_its_tools_parameters_and_forwards_them(tmp_path, monkeypatch):
    from viva_wholecell_explorer.ask import TOOLS
    app, sent = _app(tmp_path), {}
    monkeypatch.setattr(workbench_plugin, "_forward", lambda ws, name, params: sent.update({name: params}) or {})
    c = TestClient(app)
    for (p, _), op in _ops(app).items():
        name = p.rsplit("/", 1)[-1]
        _, _, params, required = TOOLS[name]
        declared = {q["name"]: q for q in op.get("parameters") or []}
        assert set(declared) == set(params), name
        assert {n for n, q in declared.items() if q.get("required")} == set(required), name
        # a different value for each, so one passed on as another shows
        given = {n: i + 1 if n in ("t0", "t1", "limit") else f"made-up-{n}" for i, n in enumerate(params)}
        r = c.get(p, params=given)
        assert r.status_code == 200, (name, r.text)
        assert sent[name] == given, name


def test_the_chat_index_lists_them_as_reads(tmp_path):
    pytest.importorskip("pydantic_ai")
    from vivarium_workbench.lib import ai_tools
    app = _app(tmp_path)
    idx = ai_tools.build_index(app)
    mine = [e for e in idx.values() if e["path"].startswith(BASE)]
    assert {e["path"].rsplit("/", 1)[-1] for e in mine} == OPS and not any(e["mutating"] for e in mine)
    asked = ai_tools.list_ops(SimpleNamespace(app=app, mode="ask"), None, "Explorer")
    assert {o["path"].rsplit("/", 1)[-1] for o in asked["operations"]} == OPS


def test_no_explorer_running_is_a_refusal_and_nothing_is_started(tmp_path, monkeypatch):
    monkeypatch.setattr(workbench_plugin, "explorer_port", lambda ws: None)
    started = []
    import viva_wholecell_explorer.workbench_viewers as wv
    monkeypatch.setattr(wv, "_explorer_launch", lambda *a, **k: started.append(a))
    r = TestClient(_app(tmp_path)).get(f"{BASE}/summarize", params={"run": "x", "field": OUT}).json()
    assert "not running" in r["refused"] and not started


def test_a_question_is_forwarded_to_the_explorer(tmp_path, monkeypatch):
    from viva_wholecell_explorer import ask, ask_routes, server
    (tmp_path / "lins").mkdir()
    _lineage(tmp_path / "lins", "lin")
    monkeypatch.setattr(server, "LINEAGE_ROOTS", [tmp_path / "lins"])
    monkeypatch.setattr(ask_routes, "REFS", ask.Refs(tmp_path / "refs.json"))

    class _Index:
        meta = {"cache_dir": ""}
        entries: dict = {}

        def search(self, q, limit=12):
            return []
    model = server.Model(tmp_path, index_dir=str(tmp_path / "idx"), index=_Index(),
                         catalog=lambda: {"processes": {}, "listener_fields": []}, regulation=lambda: None)
    models = server.Models(model)
    srv = server.make_server(models=models, port=0, runs=server.RunRegistry(models=models))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        monkeypatch.setattr(workbench_plugin, "explorer_port", lambda ws: srv.server_address[1])
        c = TestClient(_app(tmp_path))
        s = c.get(f"{BASE}/summarize", params={"run": "recorded:lin:1", "field": OUT, "t0": TIME[1], "t1": TIME[4]}).json()
        assert s["values"]["last"] == expected(SERIES, TIME[1], TIME[4])["last"] and s["cite"]["ref"].startswith("[ref:")
        assert c.get(f"{BASE}/runs").json()["runs"][0]["lineage"] == "lin"
        assert "refused" in c.get(f"{BASE}/summarize", params={"run": "recorded:lin:1", "field": "dry"}).json()
    finally:
        srv.shutdown()


def test_a_models_own_plugin_hands_the_tools_on_under_its_name(tmp_path):
    """A model's plugin that calls ``register`` serves the same tools under its own name, so its
    workspaces keep their ``plugins:`` line (v2ecoli's: ``plugins: [v2ecoli]``)."""
    from vivarium_workbench.plugins import WorkbenchPlugin

    class ModelPlugin(WorkbenchPlugin):
        name = "some-model"

        def register(self, reg) -> None:
            workbench_plugin.register(reg)
    app = FastAPI()
    load_plugins(app, tmp_path, discovered=[ModelPlugin()], env={"VIVARIUM_WORKBENCH_PLUGINS": "some-model"})
    paths = {p for p in app.openapi()["paths"] if p.startswith("/api/plugins/some-model/explorer/")}
    assert {p.rsplit("/", 1)[-1] for p in paths} == OPS
