"""A chat of the Explorer's own, for an Explorer running without the workbench.

Inside the workbench the chat panel uses the workbench's chat; this module is only for an Explorer on its own. It
answers the same two requests the panel makes of the workbench -- ``GET /api/ai/status`` (can it chat, with what)
and ``POST /api/chat/turn`` (one answer, streamed as the workbench streams it) -- so the panel works the same way.

It uses an AI the person already has on their machine, and nothing else:

* **Claude Code** (``claude`` on the PATH), with their own login (``signed_in`` asks it, so the panel says to sign in
  before a question is sent, not after): run with the Explorer's read-only tools attached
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
import time
import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import urlparse

from viva_wholecell_explorer import ask, ask_routes, mcp

#: what Claude Code calls its current models (it resolves these names itself); with none, the account's default answers
CLAUDE_MODELS = ["opus", "sonnet", "haiku"]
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
    """Only the Explorer's own page, on this machine: a browser request (it carries Origin) from this Explorer's own
    page (its port too: another program's page on this computer is another site), addressed to a local host name
    (DNS rebinding: its Host is its own name), and not from another computer."""
    origin = h.headers.get("Origin")
    if not origin or mcp.foreign_origin(origin):
        return False
    return mcp.own_host(h) and mcp.own_page(h)


# --------------------------------------------------------------------------- #
# what can answer
# --------------------------------------------------------------------------- #

def _get_json(url: str, timeout: float = PROBE_TIMEOUT_S):
    try:
        with urllib.request.urlopen(url, timeout=timeout) as r:
            return json.load(r)
    except (urllib.error.URLError, OSError, ValueError):
        return None


#: seconds Claude Code may take to say whether it is signed in, and how long a "yes" is taken as still true
SIGNIN_TIMEOUT_S = 15
SIGNED_IN_FOR_S = 600
_SIGNED_IN: dict = {}                # the claude command -> when it last said it was signed in

NOT_SIGNED_IN = "Claude Code is installed but not signed in"
SIGN_IN = "In a terminal, run \"claude\" and sign in. Then reload this page."
NOTHING_FOUND = "No language model found on this computer"
SET_UP = ("Install Claude Code for the terminal and sign in (the Claude desktop app alone is not enough), or run a "
          "model in Ollama or LM Studio. Then reload this page.")


def signed_in(exe: str) -> "bool | None":
    """Whether Claude Code is signed in, as it says itself (``claude auth status``: exit code 0 signed in, 1 not, with a
    JSON answer). None when it does not say: an older Claude Code without that command, or no answer in time; a turn
    then finds out. Only the exit code is used: what the answer says of the account is not read or kept."""
    if time.time() - _SIGNED_IN.get(exe, 0.0) < SIGNED_IN_FOR_S:
        return True
    try:
        r = subprocess.run([exe, "auth", "status"], capture_output=True, text=True, timeout=SIGNIN_TIMEOUT_S,
                           cwd=tempfile.gettempdir(), stdin=subprocess.DEVNULL)
        if not isinstance(json.loads(r.stdout), dict):       # not that command's answer: it cannot say
            return None
    except (OSError, ValueError, subprocess.TimeoutExpired):
        return None
    if r.returncode == 0:
        _SIGNED_IN[exe] = time.time()
        return True
    return False if r.returncode == 1 else None


def providers() -> list:
    """What on this machine can answer: Claude Code if installed (``configured`` unless it says it is not signed in),
    and each local model server that answers, with its models. Read each time (a server started later is found)."""
    out = []
    exe = shutil.which("claude")
    if exe:
        signed = signed_in(exe)
        out.append({"id": "claude-code", "name": "Claude Code", "configured": signed is not False, "signed_in": signed,
                    "models": CLAUDE_MODELS, "default": True})          # default: may answer with no model picked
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
    unsigned = any(p.get("signed_in") is False for p in ps)
    return {"standalone": True, "available": bool(first),
            "reason": None if first else NOT_SIGNED_IN if unsigned else NOTHING_FOUND,
            "how": None if first else SIGN_IN if unsigned else SET_UP,
            "providers": ps,
            "selected": {"provider": first["id"], "model": None if first.get("default") else first["models"][0]} if first else None}


# --------------------------------------------------------------------------- #
# one turn
# --------------------------------------------------------------------------- #

def turn(h, body: dict):
    """One answer, as NDJSON frames (the workbench's: text-delta, tool-call, error, done). ``body``: the panel's
    ``prompt`` and ``messages`` (this chat's transcript, as the last ``done`` returned it), and ``provider`` /
    ``model`` when the person picked one. ``done`` says the ``model`` that answered, as it was reported (null if not)."""
    ps = {p["id"]: p for p in providers()}
    pid = body.get("provider") or next((p for p in ps if ps[p]["configured"]), None)
    p = ps.get(pid)
    if pid in (None, "claude-code") and (ps.get("claude-code") or {}).get("signed_in") is False:
        yield {"type": "error", "error": f"{NOT_SIGNED_IN}. {SIGN_IN}"}
        return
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
        yield from _claude_code(h, prompt, history, body.get("model") if body.get("model") in p["models"] else None)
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
    new_session, failed, answered = session, None, None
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
                said = (ev.get("message") or {}).get("model")
                if said and not said.startswith("<"):           # "<synthetic>": Claude Code's own words, no model's
                    answered = said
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
        if signin:                           # its own words name a command the chat box cannot run: said in ours
            _SIGNED_IN.clear()
        yield {"type": "error", "error": f"{NOT_SIGNED_IN}. {SIGN_IN}" if signin else failed}
        return
    yield {"type": "done", "messages": [{"claude_session": new_session}] if new_session else [], "model": answered}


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
            yield {"type": "done", "messages": msgs[1:], "model": model}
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
