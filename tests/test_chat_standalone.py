"""The chat of an Explorer without the workbench (``chat.py``): who may start a turn, what it finds on the machine,
and a turn with each kind of AI -- a local model server (the OpenAI chat API) and Claude Code -- each played here by
a stand-in, so no model is called. Expected values come from the made-up model of test_browser_ask_causes."""
from __future__ import annotations

import json
import os
import stat
import sys
import threading
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from types import SimpleNamespace

import pytest

sys.path.insert(0, os.path.dirname(__file__))
from test_browser_ask_causes import _explorer, _model   # noqa: E402 -- a real Explorer on a made-up model

from viva_wholecell_explorer import chat   # noqa: E402


def _h(origin=None, host="127.0.0.1:8334"):
    headers = {k: v for k, v in (("Origin", origin), ("Host", host)) if v is not None}
    return SimpleNamespace(headers=headers)


def test_only_the_explorers_own_page_on_this_computer_may_start_a_turn():
    assert chat.allowed(_h("http://127.0.0.1:8334"))
    assert chat.allowed(_h("http://localhost:8334", "localhost:8334"))
    assert not chat.allowed(_h(None))                                      # not a browser page
    assert not chat.allowed(_h("https://some-site.example"))               # a page on another site
    assert not chat.allowed(_h("http://127.0.0.1:8334", "rebound.example:8334"))   # a renamed address
    assert not chat.allowed(_h("http://192.168.1.20:8334", "192.168.1.20:8334"))   # another computer


def test_status_says_what_is_found_and_when_nothing_is(monkeypatch):
    monkeypatch.setattr(chat.shutil, "which", lambda name: None)
    monkeypatch.setattr(chat, "_get_json", lambda url, timeout=None: None)
    st = chat.status()
    assert st["standalone"] and not st["available"] and st["reason"] and st["selected"] is None
    models = ["model-b", "model-a"]                                       # in the server's own order
    monkeypatch.setattr(chat, "_get_json", lambda url, timeout=None:
                        {"data": [{"id": m} for m in models]} if url.startswith(chat.LOCAL_SERVERS[0][2]) else None)
    st = chat.status()
    (p,) = st["providers"]
    assert p["id"] == chat.LOCAL_SERVERS[0][0] and p["models"] == models
    assert st["available"] and st["selected"] == {"provider": p["id"], "model": models[0]}


def _post(base, body, origin=True):
    req = urllib.request.Request(f"{base}/api/chat/turn", data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json",
                                          **({"Origin": base} if origin else {})})
    with urllib.request.urlopen(req, timeout=60) as r:
        return [json.loads(x) for x in r.read().decode().splitlines() if x.strip()]


class _FakeModel(BaseHTTPRequestHandler):
    """An OpenAI-style chat server: first asks for regulated_by, then answers with what the tool returned."""
    seen: list = []

    def log_message(self, *a):
        pass

    def do_GET(self):                                       # /v1/models
        self._send({"data": [{"id": "made-up-model"}]})

    def do_POST(self):                                      # /v1/chat/completions
        body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
        _FakeModel.seen.append(body)
        tool = [m for m in body["messages"] if m["role"] == "tool"]
        if not tool:
            msg = {"role": "assistant", "content": None, "tool_calls": [
                {"id": "call-1", "type": "function",
                 "function": {"name": "regulated_by", "arguments": json.dumps({"molecule": "PROT-X"})}}]}
        else:
            got = json.loads(tool[-1]["content"])
            t = got["units"][0]["transcription_factors"][0]
            msg = {"role": "assistant", "content": f"{t['tf']} multiplies it by {t['fold_when_bound']} {got['cite']['ref']}."}
        self._send({"choices": [{"message": msg}]})

    def _send(self, obj):
        b = json.dumps(obj).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(b)))
        self.end_headers()
        self.wfile.write(b)


def test_a_turn_with_a_local_model_runs_the_explorers_tools_and_streams_the_answer(tmp_path, monkeypatch):
    reg, up, down = _model()
    fake = ThreadingHTTPServer(("127.0.0.1", 0), _FakeModel)
    threading.Thread(target=fake.serve_forever, daemon=True).start()
    monkeypatch.setattr(chat.shutil, "which", lambda name: None)                 # no Claude Code here
    monkeypatch.setattr(chat, "LOCAL_SERVERS", [("ollama", "Ollama", f"http://127.0.0.1:{fake.server_address[1]}/v1")])
    srv, base = _explorer(tmp_path, monkeypatch, reg)
    _FakeModel.seen = []
    try:
        frames = _post(base, {"prompt": "What controls geneX?", "messages": []})
        kinds = [f["type"] for f in frames]
        assert kinds[0] == "tool-call" and frames[0]["tool_name"] == "regulated_by"
        answer = "".join(f["text"] for f in frames if f["type"] == "text-delta")
        strongest = max(((up, "TF-UP"), (down, "TF-DOWN")), key=lambda x: abs(__import__("math").log(x[0])))
        assert str(strongest[0]) in answer and strongest[1] in answer         # the tool's own answer, handed back
        assert kinds[-1] == "done" and any(m["role"] == "tool" for m in frames[-1]["messages"])
        # the model got the Explorer's tools and rules, and nothing it could change things with
        first = _FakeModel.seen[0]
        assert {t["function"]["name"] for t in first["tools"]} == set(chat.ask.TOOLS)
        assert chat.ask.RULES in first["messages"][0]["content"]
        # the next question carries the conversation so far
        _post(base, {"prompt": "And TF-DOWN?", "messages": frames[-1]["messages"]})
        assert [m["role"] for m in _FakeModel.seen[-1]["messages"]][:2] == ["system", "user"]
        assert len(_FakeModel.seen[-1]["messages"]) > len(first["messages"])
        # a page on another site cannot start one
        with pytest.raises(urllib.error.HTTPError) as e:
            _post(base, {"prompt": "x"}, origin=False)
        assert e.value.code == 403
        # the panel's probe (asked before it offers this chat, behind a workbench too): taken from the Explorer's own
        # page, without asking the model anything; refused where a turn would be (a proxy that drops the page's origin)
        n = len(_FakeModel.seen)
        assert _post(base, {"probe": True}) == [{"ok": True}] and len(_FakeModel.seen) == n
        with pytest.raises(urllib.error.HTTPError) as e:
            _post(base, {"probe": True}, origin=False)
        assert e.value.code == 403
    finally:
        srv.shutdown()
        fake.shutdown()


FAKE_CLAUDE = r'''#!{python}
import json, sys
open({log!r}, "a").write(json.dumps(sys.argv[1:]) + "\n")
say = lambda **o: print(json.dumps(o), flush=True)
say(type="system", subtype="init", session_id="session-1")
say(type="assistant", message={{"content": [{{"type": "tool_use", "id": "t1", "name": "mcp__explorer__regulated_by",
                                             "input": {{"molecule": "PROT-X"}}}}]}})
for part in ("TF-UP ", "activates it."):
    say(type="stream_event", event={{"type": "content_block_delta", "delta": {{"type": "text_delta", "text": part}}}})
say(type="result", subtype="success", is_error=False, result="TF-UP activates it.", session_id="session-1")
'''


def test_a_turn_with_claude_code_has_only_the_explorers_tools_and_resumes_its_session(tmp_path, monkeypatch):
    reg, _, _ = _model()
    log = tmp_path / "argv.jsonl"
    exe = tmp_path / "claude"
    exe.write_text(FAKE_CLAUDE.format(python=sys.executable, log=str(log)))
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setattr(chat.shutil, "which", lambda name: str(exe) if name == "claude" else None)
    monkeypatch.setattr(chat, "_get_json", lambda url, timeout=None: None)        # no local server
    srv, base = _explorer(tmp_path, monkeypatch, reg)
    try:
        frames = _post(base, {"prompt": "What controls geneX?", "messages": []})
        assert frames[0] == {"type": "tool-call", "tool_call_id": "t1", "tool_name": "mcp__explorer__regulated_by",
                             "args": {"molecule": "PROT-X"}}
        assert "".join(f["text"] for f in frames if f["type"] == "text-delta") == "TF-UP activates it."
        assert frames[-1] == {"type": "done", "messages": [{"claude_session": "session-1"}]}
        argv = json.loads(log.read_text().splitlines()[0])
        opt = lambda k: argv[argv.index(k) + 1]   # noqa: E731
        assert opt("--tools") == ""                                       # none of its own tools
        assert "--strict-mcp-config" in argv and opt("--allowedTools") == "mcp__explorer"
        servers = json.loads(opt("--mcp-config"))["mcpServers"]
        assert list(servers) == ["explorer"] and servers["explorer"]["url"] == f"{base}/mcp"
        assert opt("--setting-sources") == "project" and chat.ask.RULES in opt("--system-prompt")
        assert "--resume" not in argv
        _post(base, {"prompt": "And TF-DOWN?", "messages": frames[-1]["messages"]})
        again = json.loads(log.read_text().splitlines()[1])
        assert again[again.index("--resume") + 1] == "session-1"
    finally:
        srv.shutdown()
