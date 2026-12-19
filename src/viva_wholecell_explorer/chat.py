"""A chat of the Explorer's own, for an Explorer running without the workbench.

Inside the workbench the chat panel uses the workbench's chat; this module is only for an Explorer on its own. It
answers the same two requests the panel makes of the workbench -- ``GET /api/ai/status`` (can it chat, with what)
and ``POST /api/chat/turn`` (one answer, streamed as the workbench streams it) -- so the panel works the same way.

It uses an AI the person already has on their machine, and nothing else:

* **Claude Code** (``claude`` on the PATH), with their own login: run with the Explorer's read-only tools attached
  over MCP (``/mcp``) as its only tools -- its own (files, shell, web) turned off, their settings, hooks and
  plugins not loaded.
* **A local model server** that speaks the OpenAI chat API: Ollama (port 11434) or LM Studio (port 1234). The
  Explorer runs the tool loop itself, calling its tools directly.

Nothing is installed for it and no key is asked for. The chat only reads: its tools are the read-only ones
(``ask.TOOLS``), with the same rules and citations as the workbench chat, and the panel checks every number in
an answer against what it cites.

Only the Explorer's own page may start a turn (``allowed``): a turn runs the person's AI, at their cost.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import urlparse

from viva_wholecell_explorer import ask, ask_routes, mcp

#: local model servers that speak the OpenAI chat API: (provider id, its name, its address)
LOCAL_SERVERS = [("ollama", "Ollama", "http://127.0.0.1:11434/v1"), ("lmstudio", "LM Studio", "http://127.0.0.1:1234/v1")]
#: the tool rounds one answer may take (a local model that keeps calling tools is stopped, and says so)
MAX_ROUNDS = 12
#: seconds a turn may take in all (Claude Code), or one model request (a local server)
TURN_TIMEOUT_S = 600
PROBE_TIMEOUT_S = 0.6

SYSTEM = ("You are the Whole-Cell Explorer's assistant, in the chat panel beside the Explorer (a viewer of a "
          "whole-cell model and its recorded simulations). Answer only from the Explorer's tools, which are "
          "read-only; you cannot change anything. Be brief. " + mcp.INSTRUCTIONS)


# --------------------------------------------------------------------------- #
# who may start a turn
# --------------------------------------------------------------------------- #

def allowed(h) -> bool:
    """Only the Explorer's own page, on this machine: a browser request (it carries Origin) from a local page,
    addressed to a local host name. A page on another site, one that renamed itself to this machine's address
    (DNS rebinding: its Host is its own name), or another computer on the network is refused."""
    origin, host = h.headers.get("Origin"), h.headers.get("Host") or ""
    if not origin or mcp.foreign_origin(origin):
        return False
    return (urlparse(f"//{host}").hostname or "") in mcp.LOCAL_HOSTS


# --------------------------------------------------------------------------- #
# what can answer
# --------------------------------------------------------------------------- #

def _get_json(url: str, timeout: float = PROBE_TIMEOUT_S):
    try:
        with urllib.request.urlopen(url, timeout=timeout) as r:
            return json.load(r)
    except (urllib.error.URLError, OSError, ValueError):
        return None


def providers() -> list:
    """What on this machine can answer: Claude Code if installed, and each local model server that answers, with
    its models. Read each time (a server started later is found)."""
    out = []
    if shutil.which("claude"):
        out.append({"id": "claude-code", "name": "Claude Code", "configured": True, "models": []})
    for pid, name, base in LOCAL_SERVERS:
        got = _get_json(f"{base}/models")
        if got is None:
            continue
        models = [m.get("id") for m in got.get("data") or [] if m.get("id")]
        out.append({"id": pid, "name": name, "configured": bool(models), "models": models, "url": base})
    return out


def status() -> dict:
    """The panel's ``/api/ai/status``: as the workbench answers it (available, providers, selected), plus
    ``standalone`` and what to install when nothing is found."""
    ps = providers()
    first = next((p for p in ps if p["configured"]), None)
    return {"standalone": True, "available": bool(first),
            "reason": None if first else "no language model available on this computer",
            "providers": ps,
            "selected": {"provider": first["id"], "model": (first["models"] or [None])[0]} if first else None}


# --------------------------------------------------------------------------- #
# one turn
# --------------------------------------------------------------------------- #

def turn(h, body: dict):
    """One answer, as NDJSON frames (the workbench's: text-delta, tool-call, error, done). ``body``: the panel's
    ``prompt`` and ``messages`` (this chat's transcript, as the last ``done`` returned it), and ``provider`` /
    ``model`` when the person picked one."""
    ps = {p["id"]: p for p in providers()}
    pid = body.get("provider") or next((p for p in ps if ps[p]["configured"]), None)
    p = ps.get(pid)
    if p is None or not p["configured"]:
        yield {"type": "error", "error": "no language model available on this computer: requires Claude Code, or "
                                         "Ollama or LM Studio with a model loaded"}
        return
    prompt = str(body.get("prompt") or "").strip()
    if not prompt:
        yield {"type": "error", "error": "empty prompt"}
        return
    history = body.get("messages") if isinstance(body.get("messages"), list) else []
    if pid == "claude-code":
        yield from _claude_code(h, prompt, history, body.get("model"))
    else:
        model = body.get("model") if body.get("model") in p["models"] else p["models"][0]
        yield from _local(h, p["url"], model, prompt, history)


def _claude_code(h, prompt: str, history: list, model: "str | None"):
    """A turn by Claude Code, run on its own with the Explorer's tools (over this Explorer's /mcp) as its only tools.
    The transcript is Claude Code's own session, resumed by id."""
    port = h.server.server_address[1]
    mcp_cfg = {"mcpServers": {"explorer": {"type": "http", "url": f"http://127.0.0.1:{port}/mcp"}}}
    session = next((m.get("claude_session") for m in history if isinstance(m, dict) and m.get("claude_session")), None)
    cmd = [shutil.which("claude") or "claude", "-p", prompt, "--output-format", "stream-json", "--verbose",
           "--include-partial-messages",
           "--tools", "",                                   # none of its own tools: no files, shell or web
           "--strict-mcp-config", "--mcp-config", json.dumps(mcp_cfg),
           "--allowedTools", "mcp__explorer",               # the Explorer's tools, all read-only
           "--setting-sources", "project",                  # run from an empty folder: none of the person's settings,
           "--disable-slash-commands",                      # hooks or plugins
           "--system-prompt", SYSTEM]
    if session:
        cmd += ["--resume", session]
    if model:
        cmd += ["--model", str(model)]
    where = Path(tempfile.gettempdir()) / "wholecell-explorer-chat"      # its sessions are kept under this folder
    where.mkdir(exist_ok=True)
    try:
        proc = subprocess.Popen(cmd, cwd=where, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                env=dict(os.environ, CLAUDE_CODE_ENTRYPOINT="wholecell-explorer"))
    except OSError as e:
        yield {"type": "error", "error": f"could not start Claude Code: {e}"}
        return
    new_session, failed = session, None
    try:
        for line in proc.stdout:
            try:
                ev = json.loads(line)
            except ValueError:
                continue
            t = ev.get("type")
            if t == "system" and ev.get("session_id"):
                new_session = ev["session_id"]
            elif t == "stream_event":
                d = (ev.get("event") or {}).get("delta") or {}
                if d.get("type") == "text_delta" and d.get("text"):
                    yield {"type": "text-delta", "text": d["text"]}
            elif t == "assistant":
                for c in (ev.get("message") or {}).get("content") or []:
                    if c.get("type") == "tool_use":
                        yield {"type": "tool-call", "tool_call_id": c.get("id"), "tool_name": c.get("name"),
                               "args": c.get("input") or {}}
            elif t == "result":
                new_session = ev.get("session_id") or new_session
                if ev.get("is_error"):
                    failed = str(ev.get("result") or ev.get("subtype") or "Claude Code failed")
        proc.wait(timeout=TURN_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        failed = "Claude Code took too long"
    finally:
        if proc.poll() is None:
            proc.kill()
    if failed is None and proc.returncode:
        err = (proc.stderr.read() or "").strip().splitlines()
        failed = err[-1] if err else f"Claude Code stopped ({proc.returncode})"
    if failed:
        signin = any(w in failed.lower() for w in ("log in", "login", "logged in", "authenticat", "sign in"))
        yield {"type": "error", "error": f"{failed} (Claude Code not signed in: run `claude` once to authenticate)"
               if signin else failed}
        return
    yield {"type": "done", "messages": [{"claude_session": new_session}] if new_session else []}


def _openai_tools() -> list:
    """The Explorer's tools in the OpenAI chat API's form (the MCP list's schemas)."""
    return [{"type": "function", "function": {"name": t["name"], "description": t["description"],
                                              "parameters": t["inputSchema"]}} for t in mcp.tools()]


def _local(h, base: str, model: str, prompt: str, history: list):
    """A turn by a local model server (the OpenAI chat API): the model asks for tools, the Explorer runs them here
    and hands back their answers, until it answers in words. The transcript is the API's own message list."""
    msgs = [m for m in history if isinstance(m, dict) and m.get("role") in ("user", "assistant", "tool")]
    msgs = [{"role": "system", "content": SYSTEM}] + msgs + [{"role": "user", "content": prompt}]
    tools = _openai_tools()
    for _ in range(MAX_ROUNDS):
        req = urllib.request.Request(f"{base}/chat/completions", headers={"Content-Type": "application/json"},
                                     data=json.dumps({"model": model, "messages": msgs, "tools": tools,
                                                      "stream": False}).encode())
        try:
            with urllib.request.urlopen(req, timeout=TURN_TIMEOUT_S) as r:
                got = json.load(r)
        except urllib.error.HTTPError as e:
            said = e.read().decode(errors="replace")[:300]
            hint = " (select a model with tool-calling support)" if "tool" in said.lower() else ""
            yield {"type": "error", "error": f"{model}: {said or e.reason}{hint}"}
            return
        except (urllib.error.URLError, OSError, ValueError) as e:
            yield {"type": "error", "error": f"could not reach {base}: {e}"}
            return
        msg = ((got.get("choices") or [{}])[0]).get("message") or {}
        calls = msg.get("tool_calls") or []
        msgs.append({k: v for k, v in msg.items() if k in ("role", "content", "tool_calls")} | {"role": "assistant"})
        if msg.get("content"):
            yield {"type": "text-delta", "text": msg["content"]}
        if not calls:
            yield {"type": "done", "messages": msgs[1:]}
            return
        for c in calls:
            fn = c.get("function") or {}
            try:
                args = json.loads(fn.get("arguments") or "{}")
            except ValueError:
                args = {}
            yield {"type": "tool-call", "tool_call_id": c.get("id"), "tool_name": fn.get("name"), "args": args}
            name = str(fn.get("name") or "")
            if name in ask.TOOLS:
                qs = {k: str(v) for k, v in (args if isinstance(args, dict) else {}).items()
                      if v is not None and k in ask.TOOLS[name][2]}
                try:
                    result, _ = ask_routes.answer(h, name, qs)
                except ValueError as e:
                    result = {"refused": str(e)}
            else:
                result = {"refused": f"unknown tool: {name}"}
            msgs.append({"role": "tool", "tool_call_id": c.get("id"), "content": json.dumps(result, default=str)})
    yield {"type": "error", "error": f"stopped after {MAX_ROUNDS} rounds of tool calls without an answer"}


def stream(h, body: dict) -> None:
    """Answer one POST /api/chat/turn: NDJSON, one frame a line, written as they come."""
    if not allowed(h):
        return h._json({"error": "chat requests are accepted only from the Explorer page on this computer"}, 403)
    if body.get("probe"):           # would a turn from this page be taken? (the panel asks before offering this chat)
        return h._json({"ok": True})
    h.send_response(200)
    h.send_header("Content-Type", "application/x-ndjson")
    h.send_header("Cache-Control", "no-store")
    h.send_header("Connection", "close")
    h.end_headers()
    h.close_connection = True
    try:
        for frame in turn(h, body):
            h.wfile.write((json.dumps(frame, default=str) + "\n").encode())
            h.wfile.flush()
    except (BrokenPipeError, ConnectionResetError):
        pass                                                  # the panel was closed: the turn ends with it
