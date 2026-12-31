"""The Explorer as a workbench card, end to end: a vivarium workbench serving a model's workspace lists the
Explorer's card, the card starts the Explorer and the workbench serves it under its own address (its proxy),
and the card's run picker opens it in the workbench's panel and in a new tab, with no error in the
Explorer's page.

CI runs it on viva-mgen's workspace (its card comes from viva-mgen's ``get_viewers()``) with the workbench
installed from its ``main``, so a workbench change that breaks the card shows on the next Explorer pull
request. ``VIVA_MGEN_REPO`` names a viva-mgen checkout whose ``.venv`` has the workbench and this Explorer
(skipped otherwise). The workbench runs with a home folder of its own, so it adds nothing to the user's
list of workspaces.

Only the Explorer's own errors fail it: a script error in its page (in the panel or a tab), or a server
error from its address or the card's API. Another viewer's error on the workbench page is printed, not
failed: it is that viewer's to fix.
"""
from __future__ import annotations

import json
import os
import signal
import socket
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pytest

pw_api = pytest.importorskip("playwright.sync_api", reason="needs Playwright (pip install playwright)")

from test_browser_walk import launch_browser  # noqa: E402
from viva_wholecell_explorer.workbench_viewers import VIEWER_ID  # noqa: E402

MGEN = Path(os.environ["VIVA_MGEN_REPO"]).expanduser().resolve() if os.environ.get("VIVA_MGEN_REPO") else None
MGEN_PY = MGEN / ".venv" / "bin" / "python" if MGEN else None


def _has_workbench() -> bool:
    return bool(MGEN_PY and MGEN_PY.exists()) and subprocess.run(
        [str(MGEN_PY), "-c", "import vivarium_workbench, viva_wholecell_explorer"], capture_output=True).returncode == 0


pytestmark = pytest.mark.skipif(not _has_workbench(), reason="set VIVA_MGEN_REPO to a viva-mgen checkout whose .venv "
                                                             "has vivarium-workbench and this Explorer")

BRIDGE = "/api/plugins/viewers-bridge"
#: how long the Explorer may take to start behind the card (the first start builds the model's views)
START_MS = 300_000


def _get(url, data=None, timeout=300):
    req = urllib.request.Request(url, data=json.dumps(data).encode() if data is not None else None,
                                 headers={"Content-Type": "application/json"} if data is not None else {})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read()
    except urllib.error.HTTPError as e:
        return e.code, e.read()
    except OSError as e:                              # refused, timed out
        return None, str(e).encode()


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


@pytest.fixture(scope="module")
def workbench(tmp_path_factory):
    """The workbench serving viva-mgen's workspace, on a free port; on leaving, the Explorer its card started
    is stopped (only if it serves this workspace) and then the workbench."""
    port = _free_port()
    base = f"http://127.0.0.1:{port}"
    home = tmp_path_factory.mktemp("workbench-home")
    log = open(home / "workbench.log", "wb")
    wb = subprocess.Popen([str(MGEN_PY), "-m", "vivarium_workbench.cli", "serve", "--workspace", str(MGEN),
                           "--port", str(port)], cwd=MGEN, stdout=log, stderr=subprocess.STDOUT,
                          env=dict(os.environ, HOME=str(home), PYTHONUNBUFFERED="1"))
    try:
        for _ in range(240):
            if _get(base + "/", timeout=2)[0] == 200:
                break
            if wb.poll() is not None:
                pytest.fail("the workbench exited:\n" + (home / "workbench.log").read_text(errors="replace")[-3000:])
            time.sleep(0.5)
        else:
            pytest.fail("the workbench did not start")
        yield base
    finally:
        _stop_card_explorer(base)
        wb.terminate()
        try:
            wb.wait(15)
        except subprocess.TimeoutExpired:
            wb.kill()
        log.close()


def _stop_card_explorer(base):
    """The card starts the Explorer in its own session, so it outlives the workbench: stop it, by the pid its
    /api/meta gives, if it serves this workspace (never another one, as an Explorer the user runs)."""
    entry = _card(base)
    if entry is None:
        return
    code, body = _get(base + f"{BRIDGE}/launch", {"id": entry["uid"]}, timeout=60)     # running: its address
    if code != 200:
        return
    code, meta = _get(base + json.loads(body)["url"].split("#")[0] + "api/meta", timeout=10)
    meta = json.loads(meta) if code == 200 else {}
    pid = (meta.get("started") or {}).get("pid")
    if pid and Path(str(meta.get("serves_workspace") or "")).resolve() == MGEN:
        os.kill(int(pid), signal.SIGTERM)


def _card(base) -> "dict | None":
    code, body = _get(base + f"{BRIDGE}/viewers", timeout=30)
    if code != 200:
        return None
    return next((v for v in json.loads(body) if v.get("id") == VIEWER_ID), None)


# --------------------------------------------------------------------------- #
# the card, through the workbench's API
# --------------------------------------------------------------------------- #

def test_the_workbench_lists_the_explorers_card(workbench):
    code, body = _get(workbench + f"{BRIDGE}/viewers", timeout=30)
    assert code == 200, f"{BRIDGE}/viewers: {code} {body[:300]!r} (is viewers-bridge in the workspace's plugins?)"
    entry = _card(workbench)
    assert entry, f"no {VIEWER_ID!r} among {[v.get('id') for v in json.loads(body)]}"
    assert entry.get("title"), entry


def test_the_card_starts_the_explorer_under_the_workbenchs_address(workbench):
    entry = _card(workbench)
    assert entry
    code, body = _get(workbench + f"{BRIDGE}/launch", {"id": entry["uid"]}, timeout=START_MS / 1000)
    assert code == 200, f"launch: {code} {body[:500]!r}"
    url = json.loads(body).get("url") or ""
    assert url.startswith("/"), f"the Explorer is not served under the workbench's address: {url!r}"
    code, meta = _get(workbench + url.split("#")[0] + "api/meta", timeout=60)
    assert code == 200, f"{url}api/meta through the workbench: {code}"
    assert Path(json.loads(meta).get("serves_workspace") or "").resolve() == MGEN, "it serves another workspace"
    code, page = _get(workbench + url, timeout=60)
    assert code == 200 and b"<html" in page.lower(), f"{url}: {code}"


# --------------------------------------------------------------------------- #
# the card, as a person uses it in the workbench's page
# --------------------------------------------------------------------------- #

class WorkbenchPage:
    """The workbench's page in the browser, keeping the Explorer's own errors (``errors``: they fail the test)
    apart from anything else that went wrong on the page (``other``: printed)."""

    def __init__(self, browser, base, uid):
        self.base = base
        self.prefix = "/api/analysis-viewer/" + urllib.parse.quote(uid, safe="")
        self.errors: list = []
        self.other: list = []
        self.ctx = browser.new_context(viewport={"width": 1500, "height": 950})
        self.ctx.on("page", self._watch)
        self.pg = self.ctx.new_page()

    def _ours(self, url: str) -> bool:
        path = urllib.parse.urlsplit(url).path
        return path.startswith(self.prefix) or path.startswith(BRIDGE)

    def _watch(self, p):
        def script_error(e):
            stack = e.stack or str(e)
            (self.errors if self._ours(p.url) or self.prefix in stack else self.other).append(
                f"{urllib.parse.urlsplit(p.url).path[:80]}: {stack[:400]}")

        def response(r):
            if r.status >= 500 or (r.status >= 400 and urllib.parse.urlsplit(r.url).path.startswith(BRIDGE)):
                (self.errors if self._ours(r.url) else self.other).append(f"{r.status} from {r.url.replace(self.base, '')[:120]}")
        p.on("pageerror", script_error)
        p.on("response", response)

    def open_card(self):
        self.pg.goto(self.base + "/", wait_until="domcontentloaded")
        # the card, by the title the workbench was given for it
        link = self.pg.get_by_text(_card(self.base)["title"], exact=True).first
        link.wait_for(state="visible", timeout=60_000)
        box = self.pg.locator(".viv-viewer-picker-search")
        # The workbench front page keeps reflowing while its viewers load their models, so the
        # rail link is intermittently not "stable" for a single Playwright click (the click's
        # 30s visible/enabled/stable wait times out on a slow CI runner). Drive it by the
        # outcome instead of one click landing on a stable frame: retry the click until the
        # viewer picker actually opens.
        deadline = time.time() + 60
        while True:
            try:
                link.click(timeout=5_000)
            except pw_api.Error:
                pass
            try:
                box.first.wait_for(timeout=5_000)
                break
            except pw_api.Error:
                if time.time() >= deadline:
                    raise
        return box.locator("xpath=ancestor::*[.//button[normalize-space()='Open in panel']][1]")

    def explorer_frame(self):
        """The Explorer in the workbench's panel, once its front page is up."""
        deadline = time.time() + START_MS / 1000
        while time.time() < deadline:
            for f in self.pg.frames:
                if f != self.pg.main_frame and urllib.parse.urlsplit(f.url).path.startswith(self.prefix):
                    try:
                        if f.locator(".bcard").count():
                            return f
                    except pw_api.Error:              # the frame is still loading
                        pass
            self.pg.wait_for_timeout(1000)
        raise AssertionError("the Explorer's front page did not appear in the workbench's panel")

    def close(self):
        if self.other:
            print("\nnot the Explorer's (not failed):\n  " + "\n  ".join(self.other))
        self.ctx.close()
        assert not self.errors, "errors in the Explorer behind the card:\n" + "\n".join(self.errors)


@pytest.fixture
def browser():
    """A browser for each test. The workbench's page also loads a 3D viewer, which a machine without a graphics card
    draws slowly; in a shared browser that work goes on after its page is closed, and the next test's page is hardly
    ever drawn, so nothing on it is seen to appear or can be clicked."""
    with pw_api.sync_playwright() as pw:
        b = launch_browser(pw)
        try:
            yield b
        finally:
            b.close()


@pytest.fixture
def wb_page(browser, workbench):
    entry = _card(workbench)
    assert entry, "the workbench does not list the Explorer's card"
    p = WorkbenchPage(browser, workbench, entry["uid"])
    yield p
    p.close()


def test_the_card_opens_the_explorer_in_the_workbenchs_panel(wb_page):
    picker = wb_page.open_card()
    picker.get_by_role("button", name="Open in panel").click()
    wb_page.explorer_frame()
    # the workbench may draw its panel again as its own page finishes loading, replacing the frame: the
    # Explorer is looked for again once the page has settled
    wb_page.pg.wait_for_timeout(3000)
    frame = wb_page.explorer_frame()
    assert frame.locator(".bcard").count() > 0
    assert frame.locator("#q").count(), "the Explorer's search is not on its page"


def test_the_card_opens_the_explorer_in_a_new_tab(wb_page):
    picker = wb_page.open_card()
    with wb_page.ctx.expect_page(timeout=START_MS) as opened:
        picker.get_by_role("button", name="Open in new tab").click()
    tab = opened.value
    tab.locator(".bcard").first.wait_for(timeout=START_MS)
    tab.wait_for_timeout(2000)
    assert urllib.parse.urlsplit(tab.url).path.startswith(wb_page.prefix), \
        f"the new tab is not the Explorer under the workbench's address: {tab.url}"
    assert tab.locator(".bcard").count() > 0
