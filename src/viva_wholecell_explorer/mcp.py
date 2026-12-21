"""The Explorer's read-only tools over MCP, at ``POST /mcp`` on the Explorer's own address.

So the Explorer can be asked about without the workbench: an assistant the user already runs (Claude Code,
Claude Desktop, any MCP client) connects to it by URL, e.g.::

    claude mcp add --transport http wholecell-explorer http://127.0.0.1:8334/mcp

The tools are the ones the workbench chat gets through the v2ecoli plugin -- the same answers, refusals,
citations and RULES (:data:`viva_wholecell_explorer.ask.TOOLS`) -- including ``check_answer``, which checks a written
answer's numbers against what they cite. Nothing here changes a run or a file.

The transport is MCP's Streamable HTTP in its plain form: each POST carries JSON-RPC and is answered with JSON
(no event stream, no sessions). Requests from a web page on another site are refused (the Origin header), so a
page the user visits cannot read the Explorer through this endpoint.
"""
from __future__ import annotations

import json
from urllib.parse import urlparse

from viva_wholecell_explorer import ask, ask_routes

PROTOCOL_VERSIONS = ("2025-06-18", "2025-03-26", "2024-11-05")     # newest first
# the server's own name; an assistant names it as it was registered (``claude mcp add <name> ...``), so one
# registered under an earlier name (v2ecoli-explorer) keeps working
SERVER_INFO = {"name": "wholecell-explorer", "title": "Whole-Cell Explorer", "version": "1"}
LOCAL_HOSTS = {"localhost", "127.0.0.1", "::1", "[::1]"}
#: host names this Explorer also answers to: the --host it was started on, and each --allow-host (server.main)
EXTRA_HOSTS: set = set()


def own_host(h) -> bool:
    """Whether a request is addressed to this computer (its Host header names a local host, or one the Explorer was
    told to answer to). A page whose own name was pointed at this computer (DNS rebinding) is addressed to that
    name, so it is refused; the workbench's forwarder addresses 127.0.0.1."""
    host = urlparse(f"//{h.headers.get('Host') or ''}").hostname or ""
    return host in LOCAL_HOSTS or host in EXTRA_HOSTS


def own_page(h) -> bool:
    """Whether a POST may have come from the Explorer's own page. A browser always says which page sent a POST
    (Origin): it must be this Explorer, on this port. A request with no Origin did not come from a browser page
    (a script on this computer, an MCP client, the workbench's forwarder, which drops it)."""
    origin = h.headers.get("Origin")
    if not origin:
        return True
    o = urlparse(origin)
    host = o.hostname or ""
    return (host in LOCAL_HOSTS or host in EXTRA_HOSTS) and o.port == h.server.server_address[1]

_TYPES = {"t0": "number", "t1": "number", "limit": "integer"}
_PARAM_DOC = dict(ask.PARAMS, run_a=ask.PARAMS["run"], run_b=ask.PARAMS["run"])

INSTRUCTIONS = ("Read-only tools for the Whole-Cell Explorer's recorded simulation data. Find a run with runs, its "
                "fields with signals, then summarize, compare, source or checks. Use focus for 'this' or 'here' "
                "(what the Explorer page shows). Asked why a molecule differs between two runs, or between the "
                "variants of a saved comparison (groups), use contributions; about one of the model's own numbers, "
                "parameter. " + ask.RULES)


def tools() -> list:
    out = []
    for name, (summary, description, params, required) in ask.TOOLS.items():
        out.append({
            "name": name,
            "title": f"Whole-Cell Explorer: {summary}",
            "description": f"{description} {ask.RULES}",
            "inputSchema": {"type": "object",
                            "properties": {p: {"type": _TYPES.get(p, "string"), "description": _PARAM_DOC[p]}
                                           for p in params},
                            "required": list(required)},
            "annotations": {"readOnlyHint": True, "openWorldHint": False},
        })
    return out


def _call(h, name: str, args: dict) -> dict:
    """A tools/call result: the tool's answer as text and as structured content."""
    if name in ask.TOOLS:
        qs = {k: str(v) for k, v in (args or {}).items() if v is not None and k in ask.TOOLS[name][2]}
        result, code = ask_routes.answer(h, name, qs)
    else:
        return {"content": [{"type": "text", "text": f"unknown tool: {name}"}], "isError": True}
    from viva_wholecell_explorer.server import _finite        # JSON has no NaN: the page's own replies send null
    result = _finite(result)
    return {"content": [{"type": "text", "text": json.dumps(result, default=str)}],
            "structuredContent": result, "isError": code != 200}


def _one(h, msg) -> "dict | None":
    """One JSON-RPC message's reply (None for a notification)."""
    if not isinstance(msg, dict) or msg.get("jsonrpc") != "2.0" or not isinstance(msg.get("method"), str):
        return {"jsonrpc": "2.0", "id": msg.get("id") if isinstance(msg, dict) else None,
                "error": {"code": -32600, "message": "invalid request"}}
    if "id" not in msg:                                   # notifications/initialized and the like
        return None
    method, params, rid = msg["method"], msg.get("params") or {}, msg["id"]
    if method == "initialize":
        asked = params.get("protocolVersion")
        result = {"protocolVersion": asked if asked in PROTOCOL_VERSIONS else PROTOCOL_VERSIONS[0],
                  "capabilities": {"tools": {"listChanged": False}},
                  "serverInfo": SERVER_INFO, "instructions": INSTRUCTIONS}
    elif method == "ping":
        result = {}
    elif method == "tools/list":
        result = {"tools": tools()}
    elif method == "tools/call":
        try:
            result = _call(h, str(params.get("name") or ""), params.get("arguments") or {})
        except ValueError as e:
            result = {"content": [{"type": "text", "text": json.dumps({"refused": str(e)})}], "isError": True}
    else:
        return {"jsonrpc": "2.0", "id": rid, "error": {"code": -32601, "message": f"method not found: {method}"}}
    return {"jsonrpc": "2.0", "id": rid, "result": result}


def foreign_origin(origin: "str | None") -> bool:
    """True for a request a web page on another site sent (browsers set Origin; MCP clients do not)."""
    if not origin:
        return False
    host = urlparse(origin).hostname
    return host not in LOCAL_HOSTS


def handle(h, raw: bytes) -> None:
    """Answer one POST /mcp."""
    if foreign_origin(h.headers.get("Origin")):
        return h._json({"error": "requests from other sites are refused"}, 403)
    try:
        body = json.loads(raw or b"null")
    except ValueError:
        return h._json({"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}}, 400)
    replies = [r for r in (_one(h, m) for m in (body if isinstance(body, list) else [body])) if r is not None]
    if not replies:                                       # only notifications: accepted, nothing to say
        h.send_response(202)
        h.send_header("Content-Length", "0")
        h.end_headers()
        return None
    return h._json(replies if isinstance(body, list) else replies[0])
