"""The Explorer's tools over MCP (POST /mcp), for an assistant run without the workbench: the same tools,
rules, answers and refusals the workbench chat gets, plus a check of a written answer; nothing that writes;
requests from a web page on another site refused."""
from __future__ import annotations

import json
import urllib.error
import urllib.request

import pytest

from viva_wholecell_explorer import ask
from test_browser_ask import OUT, SERIES, TIME, expected, _fmt          # noqa: E402 -- synthetic series
from test_browser_ask_routes import RUN, explorer                      # noqa: E402,F401 -- the fixture


def _rpc(post, method, params=None, rid=1, headers=None):
    msg = {"jsonrpc": "2.0", "method": method, **({"id": rid} if rid is not None else {}),
           **({"params": params} if params is not None else {})}
    req = urllib.request.Request(f"{post.base}/mcp", data=json.dumps(msg).encode(), method="POST",
                                 headers={"Content-Type": "application/json", "Accept": "application/json, text/event-stream",
                                          **(headers or {})})
    with urllib.request.urlopen(req) as r:
        return r.status, (json.load(r) if r.status == 200 else None)


def _call(post, name, **args):
    _, r = _rpc(post, "tools/call", {"name": name, "arguments": args})
    return r["result"]


def test_handshake_and_the_tool_list_carry_the_rules(explorer):
    _, post = explorer
    _, r = _rpc(post, "initialize", {"protocolVersion": "2025-06-18", "capabilities": {},
                                     "clientInfo": {"name": "test", "version": "0"}})
    assert r["result"]["protocolVersion"] == "2025-06-18" and "tools" in r["result"]["capabilities"]
    assert _rpc(post, "notifications/initialized", rid=None)[0] == 202          # a notification: no reply
    _, r = _rpc(post, "tools/list")
    tools = {t["name"]: t for t in r["result"]["tools"]}
    assert set(tools) == set(ask.TOOLS) | {"check_answer"}
    assert all(t["annotations"]["readOnlyHint"] for t in tools.values())
    assert all(ask.RULES in tools[n]["description"] for n in ask.TOOLS)
    assert tools["summarize"]["inputSchema"]["required"] == ["run", "field"]


def test_a_tool_answers_as_the_chat_route_does(explorer):
    get, post = explorer
    r = _call(post, "summarize", run=RUN, field=OUT, t0=TIME[1], t1=TIME[4])
    e = expected(SERIES, TIME[1], TIME[4])
    s = r["structuredContent"]
    assert not r["isError"] and s["values"]["last"] == e["last"]
    assert s == get("/api/ask/summarize", run=RUN, field=OUT, t0=TIME[1], t1=TIME[4])
    assert json.loads(r["content"][0]["text"]) == s
    refused = _call(post, "summarize", run=RUN, field="dry")["structuredContent"]     # a name, not a field_path
    assert "refused" in refused


def test_check_answer_rereads_what_an_answer_cites(explorer):
    _, post = explorer
    s = _call(post, "summarize", run=RUN, field=OUT)["structuredContent"]
    ref, last = s["cite"]["ref"], s["values"]["last"]["value"]
    good = _call(post, "check_answer", text=f"It ended at {_fmt(last)} {ref}.")["structuredContent"]
    wrong = last + max(abs(v) for v in SERIES if v is not None) + 1                    # not a value in the data
    bad = _call(post, "check_answer", text=f"It ended at {_fmt(wrong)} {ref}.")["structuredContent"]
    assert good["ok"] and good["matched"] == 1
    assert not bad["ok"] and bad["mismatches"] == 1


def test_unknown_tools_and_methods_are_errors_not_guesses(explorer):
    _, post = explorer
    assert _call(post, "write_file", path="x")["isError"]
    _, r = _rpc(post, "resources/list")
    assert r["error"]["code"] == -32601


def test_a_web_page_on_another_site_is_refused(explorer):
    _, post = explorer
    with pytest.raises(urllib.error.HTTPError) as e:
        _rpc(post, "tools/list", headers={"Origin": "https://example.org"})
    assert e.value.code == 403
    assert _rpc(post, "tools/list", headers={"Origin": "http://localhost:8334"})[0] == 200
