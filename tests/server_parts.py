"""Stand-ins for the tests of the server's answers: a request handler holding only what the answer under test reads."""
from __future__ import annotations

import io

from viva_wholecell_explorer import mcp, run_view, server


def handler(**attrs):
    """A request handler that answers no connection, with what it remembers between requests (class-wide in the
    Explorer) empty, so that no test reads another's; ``sent`` collects what it replies, as (status, body)."""
    h = object.__new__(server.Handler)
    h.__dict__.update({k: {} for k, v in vars(server.Handler).items() if isinstance(v, dict) and k[0] == "_" != k[1]})
    h.sent = []
    h._json = lambda body, code=200: h.sent.append((code, body))
    h.__dict__.update(attrs)
    return h


def get(h, path):
    """(status, body) of a page's request."""
    h.path = path
    h._route()
    return h.sent[-1]


def post(monkeypatch, h, path, body=b"", said_length=True):
    monkeypatch.setattr(mcp, "own_host", lambda h: True)
    monkeypatch.setattr(mcp, "own_page", lambda h: True)
    h.path, h.rfile, h.headers = path, io.BytesIO(body), {"Content-Length": str(len(body))} if said_length else {}
    h.do_POST()
    return h.sent[-1]


def recorded(monkeypatch, columns: dict):
    """Every run's own output is this table: column -> one value a time step."""
    import pyarrow as pa
    t = pa.table(columns)
    monkeypatch.setattr(run_view, "history_table", lambda run, cols: t.select([c for c in cols if c in t.column_names]))
    monkeypatch.setattr(run_view, "history_schema", lambda run: t.schema)
