"""Who may use an Explorer server: a request must be addressed to this computer (a page whose own name was pointed
at it, DNS rebinding, reads nothing), and a POST from a browser must come from the Explorer's own page (a page on
another site, or another program's page on this computer, can start no recording, replay, chat turn or saved
comparison). A request with no Origin is not a browser page's: a script here, an MCP client, the workbench's
forwarder. /mcp only reads: an assistant's page on this computer may use it. Run on a real server (port 0)."""
from __future__ import annotations

import json
import threading
import urllib.error
import urllib.request
from pathlib import Path

import pytest

from viva_wholecell_explorer import mcp, replays, server


class _Index:
    meta = {"cache_dir": "", "sim_data_sha256": None}
    entries: dict = {}

    def search(self, q, limit=12):
        return []


@pytest.fixture
def base(monkeypatch):
    monkeypatch.setattr(server, "LINEAGE_ROOTS", [])
    srv = server.make_server(port=0, runs={}, index=_Index())
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{srv.server_address[1]}", srv.server_address[1]
    srv.shutdown()


def _call(url, method="GET", headers=None, body=None):
    req = urllib.request.Request(url, method=method, headers=headers or {},
                                 data=json.dumps(body).encode() if body is not None else None)
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            return r.status
    except urllib.error.HTTPError as e:
        return e.code


def test_a_request_addressed_to_another_name_is_refused(base):
    url, port = base
    assert _call(f"{url}/api/meta") == 200
    assert _call(f"{url}/api/meta", headers={"Host": f"localhost:{port}"}) == 200
    assert _call(f"{url}/api/meta", headers={"Host": f"rebound.example:{port}"}) == 403
    assert _call(f"{url}/api/record", "POST", {"Host": f"rebound.example:{port}"}, {}) == 403


@pytest.mark.parametrize("path", ["/api/record", "/api/replay", "/api/replay-delete", "/api/replay-unqueue",
                                  "/api/ask/focus", "/api/ask/check", "/api/comparison-delete", "/api/chat/turn"])
def test_a_post_from_another_page_is_refused_and_from_the_explorers_own_is_not(base, path):
    url, port = base
    for other in ("https://some-site.example", "http://localhost:8888", "http://127.0.0.1:1"):
        assert _call(url + path, "POST", {"Origin": other, "Content-Type": "text/plain"}, {}) == 403, other
    assert _call(url + path, "POST", {"Origin": f"http://127.0.0.1:{port}"}, {}) != 403
    # no Origin (a script on this computer, or the page inside the workbench, whose forwarder drops it): accepted, except a
    # chat turn, which runs the AI of this computer at its owner's cost and so needs the Explorer's own page
    assert (_call(url + path, "POST", {}, {}) == 403) == (path == "/api/chat/turn")


def test_the_read_only_tools_take_an_assistants_page_on_this_computer_but_not_another_sites(base):
    url, _ = base
    rpc = {"jsonrpc": "2.0", "id": 1, "method": "tools/list"}
    assert _call(f"{url}/mcp", "POST", {"Origin": "http://localhost:6274"}, rpc) == 200
    assert _call(f"{url}/mcp", "POST", {"Origin": "https://some-site.example"}, rpc) == 403


def test_another_name_the_explorer_was_told_to_answer_to_is_accepted(base, monkeypatch):
    url, port = base
    monkeypatch.setattr(mcp, "EXTRA_HOSTS", {"lab-box.local"})
    assert _call(f"{url}/api/meta", headers={"Host": f"lab-box.local:{port}"}) == 200
    assert _call(f"{url}/api/record", "POST", {"Host": f"lab-box.local:{port}", "Origin": f"http://lab-box.local:{port}"}, {}) != 403


def test_a_replays_folder_is_directly_in_the_runs_folder_whatever_the_run_recorded(tmp_path):
    jobs = replays.ReplayJobs.__new__(replays.ReplayJobs)
    jobs.runs_dir = tmp_path / "runs"
    for wb in ({"study": "../../elsewhere", "run_id": "r1"}, {"study": "a/b", "run_id": "x/../../y"}, {"study": "..", "run_id": ".."}):
        out = jobs.out_dir(Path("/lin"), 3, workbench=wb)
        assert out.parent == jobs.runs_dir and not out.name.startswith("."), (wb, out)
    assert jobs.out_dir(Path("/x/main_s0"), 2) == jobs.runs_dir / "main_s0_g2"                 # names as before
    assert jobs.out_dir(Path("/lin"), 1, workbench={"study": "dnaa", "run_id": "st:run 1"}).name == "dnaa_st:run 1_g1"
