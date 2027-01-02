"""Click through the Explorer's pages in a headless browser, on a real model, and fail on any page error.

The other tests check what the server answers; this checks that the page draws it. It starts the Explorer
on a model, opens the pages a person would (the front page and each of its cards, the first row of each
table, a search, All runs), then records a short run and opens it (the run bar, the whole cell, the process
map, a molecule's run chart, the Measurements pages). Every page must open without a script error, a server
error or an error in the console.

What it opens comes from the model's own pages (the front page's cards, the first row of a table), never
from a name typed here, so it walks any model. CI walks viva-mgen, the public model the Explorer reads:
``VIVA_MGEN_REPO`` names a viva-mgen checkout with its ``.venv`` (skipped otherwise). It needs Playwright and
a browser: Playwright's Chromium (``playwright install chromium``), else the installed Chrome.
"""
from __future__ import annotations

import json
import math
import os
import re
import subprocess
import tempfile
import urllib.parse
import urllib.request
from pathlib import Path

import pytest

from viva_wholecell_explorer import conformance as cf
from viva_wholecell_explorer import contribution_steps as steps

pw_api = pytest.importorskip("playwright.sync_api", reason="needs Playwright (pip install playwright)")

MGEN = Path(os.environ["VIVA_MGEN_REPO"]).expanduser() if os.environ.get("VIVA_MGEN_REPO") else None
MGEN_PY = MGEN / ".venv" / "bin" / "python" if MGEN else None
pytestmark = pytest.mark.skipif(MGEN is None or not MGEN_PY.exists(),
                                reason="set VIVA_MGEN_REPO to a viva-mgen checkout with its .venv")

#: the recorded run's name and how much cell time it covers (short: the pages, not the biology, are checked)
RUN = "walk-run"
RUN_SECONDS = 1200
#: how long a page may take to show what it is waiting for (the first one builds the model's views)
FIRST_WAIT_MS = 300_000
WAIT_MS = 60_000


# --------------------------------------------------------------------------- #
# the browser, the Explorer, and a page that keeps its errors
# --------------------------------------------------------------------------- #

def launch_browser(pw):
    why = []
    for channel in (None, "chrome"):                # Playwright's Chromium (CI), else the installed Chrome
        try:
            return pw.chromium.launch(channel=channel, headless=True)
        except Exception as e:                      # noqa: BLE001 -- try the next, then say why neither started
            why.append(f"{channel or 'chromium'}: {str(e).splitlines()[0][:120]}")
    pytest.skip("no browser: " + "; ".join(why) + " (playwright install chromium)")


@pytest.fixture(scope="module")
def browser():
    with pw_api.sync_playwright() as pw:
        b = launch_browser(pw)
        try:
            yield b
        finally:
            b.close()


@pytest.fixture(scope="module")
def index_dir(tmp_path_factory):
    return tmp_path_factory.mktemp("walk-index")      # shared: the model's views are built once


@pytest.fixture(scope="module")
def no_run(index_dir, tmp_path_factory):
    """An Explorer with no recorded runs, as a new user's starts."""
    with cf.explorer_server(MGEN, MGEN / "datasets", runs_dir=tmp_path_factory.mktemp("walk-no-runs"),
                            index_dir=index_dir) as base:
        yield base


def _record(out: Path, seconds: int):
    src = Path(cf.__file__).resolve().parents[1]
    subprocess.run([str(MGEN_PY), "-W", "ignore", "-m", "viva_wholecell_explorer.ledger_mgen",
                    "--cache", str(MGEN / "datasets"), "--out", str(out), "--duration", str(seconds)],
                   cwd=MGEN, env=dict(os.environ, PYTHONPATH=os.pathsep.join([str(MGEN), str(src)])),
                   check=True, capture_output=True)


@pytest.fixture(scope="module")
def two_runs(index_dir, tmp_path_factory):
    """An Explorer with two runs that differ: the same cell, recorded for a longer and a shorter time."""
    runs = tmp_path_factory.mktemp("walk-two-runs")
    _record(runs / "longer", RUN_SECONDS)
    _record(runs / "shorter", RUN_SECONDS // 2)
    with cf.explorer_server(MGEN, MGEN / "datasets", runs_dir=runs, index_dir=index_dir) as base:
        yield base


@pytest.fixture(scope="module")
def with_run(index_dir, tmp_path_factory):
    """An Explorer with one short run of the model, recorded by the model's own recorder."""
    runs = tmp_path_factory.mktemp("walk-runs")
    _record(runs / RUN, RUN_SECONDS)
    with cf.explorer_server(MGEN, MGEN / "datasets", runs_dir=runs, index_dir=index_dir) as base:
        yield base


class Page:
    """A browser page on one Explorer that keeps every error it meets: a script error, a server error
    (5xx), or an error in the console. A 4xx is not one: the server answers "not found" on purpose (the
    whole cell with no run open, say) and the page shows why; the browser still logs it, so that line is
    left out."""

    def __init__(self, browser, base):
        self.base = base
        self.errors: list = []
        self.pg = browser.new_page(viewport={"width": 1440, "height": 900})
        # never a real chat turn (the AI on this computer, at its owner's cost): a test that wants an answer stands one in
        self.pg.route(re.compile(r"/api/chat/turn(\?|$)"), lambda r: r.fulfill(status=403, json={"error": "no real chat turn in tests"}))
        where = lambda: urllib.parse.unquote(self.pg.url.split(base, 1)[-1])[:80]      # noqa: E731
        self.pg.on("pageerror", lambda e: self.errors.append(f"{where()}: {str(e)[:200]}"))
        self.pg.on("response", lambda r: r.status >= 500 and self.errors.append(
            f"{where()}: {r.status} from {r.url.split(base, 1)[-1][:100]}"))
        self.pg.on("console", lambda m: m.type == "error" and not m.text.startswith("Failed to load resource")
                   and self.errors.append(f"{where()}: console: {m.text[:200]}"))

    def wait(self, sel, timeout=WAIT_MS):
        """Wait for ``sel`` to show; if it never does, keep a screenshot of the page (CI attaches the folder
        ``EXPLORER_WALK_SHOTS`` names to a failed run) and say where it is."""
        try:
            self.pg.locator(f"{sel} >> visible=true").first.wait_for(timeout=timeout)
        except pw_api.TimeoutError:
            shots = Path(os.environ.get("EXPLORER_WALK_SHOTS") or Path(tempfile.gettempdir()) / "explorer-walk-shots")
            shots.mkdir(parents=True, exist_ok=True)
            shot = shots / (re.sub(r"[^\w.-]+", "_", f"{self.pg.url.split(self.base, 1)[-1]}__{sel}")[:120] + ".png")
            self.pg.screenshot(path=str(shot), full_page=True)
            raise AssertionError(f"{sel!r} never showed on {self.pg.url.split(self.base, 1)[-1]!r} "
                                 f"(screenshot: {shot.resolve()})") from None

    def open(self, path, wait, timeout=WAIT_MS):
        self.pg.goto(self.base + path, wait_until="commit")
        self.wait(wait, timeout)
        self.pg.wait_for_timeout(1000)               # what the page draws after its first answer

    def to(self, hash_, wait=None, timeout=WAIT_MS):
        self.pg.evaluate(f"location.hash = {hash_!r}")
        if wait:
            self.wait(wait, timeout)
        self.pg.wait_for_timeout(1000)

    def text(self, sel) -> str:
        loc = self.pg.locator(sel)
        return loc.first.inner_text().strip() if loc.count() else ""

    def open_first_row(self, table) -> str:
        """Open the first entry a table links to, as a click does; wait until its page is up (the address is
        the link's and the title has changed) and return the entry's id."""
        self.to(table, ".btab tbody tr")
        link = self.pg.locator(".btab tbody tr a[href^='#id=']").first
        assert link.count(), f"{table}: no row links to a page"
        href = link.get_attribute("href")
        before = self.text("#side h1")
        link.click()
        try:
            self.pg.wait_for_function("([h, b]) => location.hash === h && (document.querySelector('#side h1')"
                                      " || {}).innerText?.trim() && document.querySelector('#side h1').innerText.trim() !== b",
                                      arg=[href, before], timeout=WAIT_MS)
        except pw_api.TimeoutError:
            raise AssertionError(f"{table}: the first row's page ({href}) did not open; the title is still "
                                 f"{self.text('#side h1')!r}") from None
        self.pg.wait_for_timeout(1000)
        return urllib.parse.unquote(href[len("#id="):])

    def cards(self) -> list:
        """The front page's cards: (where it leads, what it says)."""
        return self.pg.evaluate("""[...document.querySelectorAll('.bcard')].map((c) => [
            c.getAttribute('href') || '', c.innerText.replace(/\\s+/g, ' ').trim()])""")

    def close(self):
        errors = self.errors
        self.pg.close()
        assert not errors, "errors on the page:\n" + "\n".join(errors)


@pytest.fixture
def page(browser):
    opened = []

    def make(base):
        p = Page(browser, base)
        opened.append(p)
        return p
    yield make
    for p in opened:
        p.close()                                    # fails the test on any error the page met


def _count(card_text: str) -> "int | None":
    """The number a card shows (how many entries it leads to), or None when it shows none."""
    m = re.search(r"(\d[\d,]*)\s*$", card_text)
    return int(m.group(1).replace(",", "")) if m else None


# --------------------------------------------------------------------------- #
# with no run
# --------------------------------------------------------------------------- #

def test_the_front_page_shows_the_models_cards_and_each_opens(page, no_run):
    p = page(no_run)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    cards = p.cards()
    assert cards, "the front page shows no cards"
    for href, label in cards:
        assert href.startswith("#"), f"the card {label!r} leads nowhere ({href!r})"
        n = _count(label)
        if href.startswith("#browse="):
            p.to(href, ".btab tbody tr")
            assert p.pg.locator(".btab tbody tr").count() > 0, f"{label}: the table is empty"
        elif href.startswith("#measure="):
            p.to(href, ".mtab tbody tr")
            assert p.pg.locator(".mtab tbody tr").count() > 0, f"{label}: no measurements listed"
        else:
            # a page with no table of its own (the whole cell, the process map): it says something, even
            # when that is that it needs a run
            p.to(href, ":is(#side, #content) p")
            assert p.text("#side"), f"{label}: the page is blank"
        assert n is None or n > 0 or p.text("#side, #content"), f"{label}: shows nothing"


def test_the_first_row_of_each_table_opens_its_page(page, no_run):
    p = page(no_run)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    tables = [href for href, _ in p.cards() if href.startswith("#browse=")]
    assert tables, "the front page lists no tables"
    for href in tables:
        p.open_first_row(href)


def test_a_page_is_named_in_its_tab_and_a_column_sorts_from_the_keyboard(page, no_run):
    p = page(no_run)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    home = p.pg.title()
    table = next(h for h, _ in p.cards() if h.startswith("#browse="))
    p.to(table, "th[data-sort]")
    assert p.pg.title() == f"{p.text('#side h1')} \u00b7 {home}" and p.text("#side h1")
    rows = "[...document.querySelectorAll('.btab tbody tr')].slice(0, 30).map((r) => r.innerText).join('|')"
    seen = {p.pg.evaluate(rows)}
    head = p.pg.locator("th[data-sort]").first
    assert head.get_attribute("tabindex") == "0"
    for key in ("Enter", " "):                       # as a click does: sorted, then the other way
        p.pg.locator("th[data-sort]").first.focus()
        p.pg.keyboard.press(key)
        p.pg.wait_for_timeout(1500)
        seen.add(p.pg.evaluate(rows))
    assert len(seen) > 1, "a sortable column did not sort from the keyboard"
    p.pg.locator("#home").focus()
    p.pg.keyboard.press("Enter")
    p.wait(".bcard")
    p.pg.wait_for_function("(t) => document.title === t", arg=home, timeout=WAIT_MS)      # set once the page has drawn


def test_search_finds_an_entry_by_its_name_and_opens_it(page, no_run):
    p = page(no_run)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    # the entry to search for: the one the first table's first row leads to, by the name the model gives it
    eid = p.open_first_row(next(href for href, _ in p.cards() if href.startswith("#browse=")))
    code, entity = cf._get(no_run, f"/api/entity?id={urllib.parse.quote(eid)}")
    assert code == 200 and entity.get("name"), (code, entity)
    name = entity["name"]
    s = page(no_run)                                # a new page: the front page as a person first sees it
    s.open("/", ".bcard")
    s.pg.locator("#q").fill(name)
    s.wait(".dropdown:not([hidden]) .row")
    assert name.lower() in s.text(".dropdown:not([hidden])").lower(), f"searching {name!r} does not list it"
    s.pg.keyboard.press("Enter")
    s.pg.wait_for_function("location.hash.startsWith('#id=')", timeout=WAIT_MS)
    s.wait("#side h1")
    assert s.text("#side h1"), "the search's first result opened a page with no title"


def test_compartments_lists_each_one_and_a_number_opens_its_list_filtered_to_it(page, no_run):
    """Every compartment the model names is a row, and a number in it opens its list with that compartment's
    filter on, showing as many as the number said."""
    code, d = cf._get(no_run, "/api/compartments")
    assert code == 200 and d["compartments"], (code, d)
    p = page(no_run)
    p.open("/#compartments", "#comp-table tbody tr", timeout=FIRST_WAIT_MS)
    tags = p.pg.evaluate("[...document.querySelectorAll('#comp-table tbody tr')].map((r) => r.dataset.tag)")
    assert tags == [c["tag"] for c in d["compartments"]], tags
    link = p.pg.locator("#comp-table tbody a[href*='browse=']").first
    assert link.count(), "no compartment links to a list"
    href, n = link.get_attribute("href"), int(link.inner_text().replace(",", ""))
    want = urllib.parse.unquote(href.split("&f=", 1)[1])
    link.click()
    p.wait(".btab tbody tr")
    p.pg.wait_for_function("(f) => [...document.querySelectorAll('input[data-f]')].some((b) => b.checked && b.dataset.f === f)",
                           arg=want, timeout=WAIT_MS)
    said = re.search(r"([\d,]+) match", p.text("#content"))
    assert said and int(said.group(1).replace(",", "")) == n, f"{href}: the list does not show the {n} the page said"


def test_all_runs_opens_with_no_runs(page, no_run):
    p = page(no_run)
    p.open("/#runs", "#content")
    p.pg.wait_for_timeout(2000)
    assert p.text("#content"), "All runs is blank"


# --------------------------------------------------------------------------- #
# with a recorded run
# --------------------------------------------------------------------------- #

def test_a_recorded_run_opens_and_no_data_check_fails(page, with_run):
    p = page(with_run)
    p.open(f"/?run={RUN}", ".bcard", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_timeout(2500)
    assert RUN in p.text("#linbar"), "the run bar does not name the run"
    # the run's pill: its text names a problem; its title lists the data checks. A check a model's run
    # cannot be tested by is said, with why: not tested is not passed, and not failed either
    chip = p.pg.locator("#linbar .lbstat").first
    assert chip.count(), "the run bar has no status pill"
    pill, title = chip.inner_text().strip(), chip.get_attribute("title") or ""
    # what the pill says when the run or the Explorer's reading of it is wrong (a short run that does not
    # divide is warned of too, rightly: that is the run, not a fault)
    for problem in ("data check failed", "not verified", "replay ≠ original"):
        assert problem not in pill, f"the run's pill says {pill!r}:\n{title}"
    # and it says each thing once (a run that did not divide was "did not divide · ⚠ did not divide")
    parts = [x.strip(" ⚠") for x in pill.split("·")]
    assert len(parts) == len(set(parts)), f"the run's pill repeats itself: {pill!r}"
    assert "✗" not in title, f"a data check failed:\n{title}"
    m = re.search(r"Data checks (\d+)/(\d+)", title)
    assert not m or m.group(1) == m.group(2), f"data checks {m.group(0)}:\n{title}"
    for line in title.splitlines():
        if "cannot be tested" in line:
            assert line.split("cannot be tested", 1)[1].split(":", 1)[-1].strip(" ."), f"no reason given: {line!r}"


def test_with_the_run_every_card_opens(page, with_run):
    p = page(with_run)
    p.open(f"/?run={RUN}", ".bcard", timeout=FIRST_WAIT_MS)
    cards = p.cards()
    for href, label in cards:
        if href.startswith("#browse="):
            p.to(href, ".btab tbody tr")
        elif href.startswith("#measure="):
            p.to(href, ".mtab tbody tr")
        else:
            # with a run, the whole cell and the process map draw it
            p.to(href, "#content :is(svg, canvas)")
            assert p.pg.locator("#content :is(svg, canvas)").count() > 0, f"{label}: nothing drawn with the run"


def test_compare_groups_opens_and_offers_the_run_as_a_sample(page, with_run):
    p = page(with_run)
    p.open("/#groups", "#g-run", timeout=FIRST_WAIT_MS)
    offered = p.pg.eval_on_selector('select[data-add="0"]', "el => [...el.options].map((o) => o.value)")
    assert f"run:{RUN}" in offered, f"the recorded run is not offered as a sample: {offered}"
    p.pg.select_option('select[data-add="0"]', f"run:{RUN}")
    p.wait(".gsamples li span[title]")
    assert RUN in p.text(".gcards"), "the run picked is not listed in its group"


def test_the_reference_is_marked_on_its_variants_card_and_stays_with_it(page, with_run):
    p = page(with_run)
    p.open("/#groups", "#g-run", timeout=FIRST_WAIT_MS)
    marked = "[...document.querySelectorAll('.gcard')].map((c) => c.classList.contains('gref'))"
    p.pg.locator("#g-addg").click()
    for i, name in enumerate("abc"):
        p.pg.locator(f"[data-gname='{i}']").fill(name)
    assert p.pg.evaluate(marked) == [True, False, False]
    p.pg.locator(".grefpick").nth(2).click()
    assert p.pg.evaluate(marked) == [False, False, True] and p.text("#g-dir") == "Fold change = each other variant ÷ c"
    p.pg.locator("[data-rmg='0']").click()                          # another variant removed: the reference does not change
    assert p.pg.evaluate(marked) == [False, True] and p.text("#g-dir") == "Fold change = b ÷ c"
    p.pg.locator("[name=g-preset][value=trend]").check()
    assert not any(p.pg.evaluate(marked)) and "no reference" in p.text("#g-dir")


def test_the_cell_player_plays_the_recorded_run(page, with_run):
    p = page(with_run)
    p.open(f"/?run={RUN}#player", "#pl-range", timeout=FIRST_WAIT_MS)
    n = int(p.pg.eval_on_selector("#pl-range", "el => +el.max")) + 1
    assert n > 1, "the player has a single tick"
    p.pg.evaluate("plSeek(Math.floor(PLAYER.meta.time.length / 2))")
    p.pg.wait_for_timeout(1500)
    assert "time step" in p.text("#pl-time")
    # the clock says the run's time in hours, minutes and seconds (not minutes:seconds), and its last
    said = p.text("#pl-time")
    assert said == p.pg.evaluate("tickTime(PLAYER.meta.time, PLAYER.i, PLAYER.meta.start_s, PLAYER.lin).say") and " of " in said
    assert not re.search(r"\d:\d\d", said), f"the clock reads as minutes:seconds: {said!r}"
    assert p.pg.locator("#pl-cellcounts").inner_text().strip(), "the cell's numbers, under its title, are empty"
    assert p.pg.locator("#pl-cellleg").text_content().strip(), "the cell's key (behind its Key button) is empty"
    assert p.pg.locator("#pl-strip svg").count() > 0, "the strip under the drawings shows no chart"
    assert all(p.pg.evaluate("[...document.querySelectorAll('#pl-strip .plax')].map((x) => x.innerText.trim())")), "a chart without its scale"
    p.pg.evaluate("plPlay()")
    p.pg.wait_for_timeout(2000)
    assert p.pg.evaluate("PLAYER.i") > n // 2, "playing did not move the timeline on"
    p.pg.evaluate("plStop()")


#: what on the page stops short of the room it has because of a fixed width, given the selectors of what is meant to
STOPS_SHORT = """(but) => { const out = [], main = document.querySelector('.main'); if (!main) return ['no page'];
  const m = main.getBoundingClientRect(), pad = parseFloat(getComputedStyle(main).paddingRight), px = (v) => parseFloat(v) || 0;
  for (const e of main.querySelectorAll('*')) {
    const c = getComputedStyle(e), b = e.getBoundingClientRect();
    if (e.style.maxWidth || b.width < 40 || b.height < 8 || c.display.startsWith('inline') || /absolute|fixed/.test(c.position) || e.closest('svg') && e.tagName !== 'svg' || e.closest(but)) continue;
    const q = e.parentElement, k = getComputedStyle(q), room = q.getBoundingClientRect().right - px(k.paddingRight) - b.right;
    if (/px$/.test(c.maxWidth) && b.width >= px(c.maxWidth) - 1 && room > 120 && e.tagName !== 'svg' && !e.querySelector(':scope > svg')) out.push([e.id || e.className || e.tagName, c.maxWidth, Math.round(room)]); }
  for (const g of main.querySelectorAll('.grid')) {
    const ends = [...g.children].filter((x) => x.offsetWidth && x.matches('.panel')).map((x) => x.getBoundingClientRect().right);
    if (ends.length && m.right - pad - Math.max(...ends) > 24) out.push(['grid', Math.round(Math.max(...ends)), Math.round(m.right)]); }
  if (document.documentElement.scrollWidth > innerWidth + 1) out.push(['wider than the window', document.documentElement.scrollWidth]);
  return out; }"""


def test_every_page_fills_a_window_of_any_width(page, with_run):
    """At a laptop's, a monitor's and a television's width: no words, card, table or drawing stops short of the room it has
    because of a fixed width (but the few test_page_width.py lists, which also covers those set on an element), each row of cards ends where the page does, and nothing is wider than the window."""
    from test_page_width import DELIBERATE
    p = page(with_run)
    p.open(f"/?run={RUN}#browse=proteins", ".btab tbody tr a[href^='#id=']", timeout=FIRST_WAIT_MS)
    first = p.pg.locator(".btab tbody tr a[href^='#id=']").first.get_attribute("href")
    # the page itself is up (not the home page) and has stopped growing
    drawn = """() => { const m = document.querySelector('.main'), home = document.querySelector('#landing'), n = m && !(home && home.offsetWidth) ? m.querySelectorAll('*').length : 0;
      const same = n > 5 && n === window.__n && ![...m.querySelectorAll('p')].some((x) => x.offsetWidth && /^loading/i.test(x.innerText));
      window.__still = same ? (window.__still || 0) + 1 : 0; window.__n = n; return window.__still >= 4; }"""
    for hash_ in ("#browse=proteins", first, "#cell", "#recorded", "#map", "#media", "#how", "#measure", "#player", "#genome", "#metabolism"):
        p.pg.goto("about:blank")
        p.pg.goto(f"{p.base}/?run={RUN}{hash_}", wait_until="commit")
        p.pg.wait_for_function(drawn, timeout=WAIT_MS, polling=150)
        for width in (1366, 1920, 3840):
            p.pg.set_viewport_size({"width": width, "height": 1000})
            p.pg.wait_for_timeout(250)
            assert p.pg.evaluate(STOPS_SHORT, ", ".join(DELIBERATE)) == [], (hash_, width)


def test_the_cards_of_every_view_stand_as_far_below_its_bar(page, with_run):
    p = page(with_run)
    gaps = {}
    for view, bar, card in (("player", ".plhead .plbar", ".plcell, .plchrom, .plstrip"), ("genome", ".gnbar", ".gnwrap .panel"), ("metabolism", ".mmbar", ".mmmap"), ("network", ".mmbar", ".mmmap")):
        p.open(f"/?run={RUN}#{view}", f"{bar}, #landing", timeout=FIRST_WAIT_MS)
        gap = p.pg.evaluate("""([bar, card]) => { const b = document.querySelector(bar), c = [...document.querySelectorAll(card)].filter((x) => x.offsetWidth);
          return b && c.length ? Math.round(Math.min(...c.map((x) => x.getBoundingClientRect().top)) - b.getBoundingClientRect().bottom) : null; }""", [bar, card])
        if gap is not None:                          # a view this model has
            gaps[view] = gap
    assert len(gaps) > 1 and len(set(gaps.values())) == 1 and min(gaps.values()) > 0, gaps


def test_a_comparisons_results_fill_a_window_of_any_width(page, two_runs):
    """The same on the results of a comparison of two variants, with a molecule's row open."""
    from test_page_width import DELIBERATE
    p = page(two_runs)
    _compared(p)
    p.pg.locator(".gtable tr[data-i] td:last-child").first.click()
    p.pg.wait_for_selector(".ctr", timeout=WAIT_MS)
    for width in (1366, 1920, 3840):
        p.pg.set_viewport_size({"width": width, "height": 1000})
        p.pg.wait_for_timeout(400)
        assert p.pg.evaluate(STOPS_SHORT, ", ".join(DELIBERATE)) == [], width


def test_what_a_run_did_not_record_is_said_in_words(page, with_run):
    """The player opens and a chart's gap and a listener's missing field are named, where the run lacks them: the run's
    own answers, with a value or a column taken out on the way to the page."""
    p = page(with_run)

    def without(path, change):
        def go(route):
            r = route.fetch()
            d = r.json()
            change(d)
            route.fulfill(response=r, json=d)
        p.pg.route(path, go)

    def no_volume(d):
        d["series"].pop(d["cell"]["volume"])

    def no_mass(d):
        d["series"].pop("dry_mass")
        d["not_kept"] = ["dry mass (in Mass)"]
        for e in d["events"]:
            e.pop("dry_mass_per_oric", None)
        v = d["series"]["volume"]
        v[len(v) // 3: 2 * len(v) // 3] = [None] * (2 * len(v) // 3 - len(v) // 3)

    without(re.compile(r"/api/player(\?|$)"), no_volume)
    p.open(f"/?run={RUN}#player", "#pl-range", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("document.querySelector('#pl-cellcounts') && document.body.innerText.includes('not recorded in this run')")
    # fork positions missing: not known, unless the run's own count of forks is 0 then; a model that declares none has none to miss
    said = p.pg.evaluate("""() => { const m = {chromosome: {forks: "forks"}, cell: {slice: {forks: "n"}}, series: {n: [2, 0, null]}}, f = {layers: {}};
      return [plNoForks(m, f, 0), plNoForks(m, f, 1), plNoForks(m, f, 2), plNoForks(m, {...f, forks: {c: []}}, 0), plNoForks({...m, chromosome: {}}, f, 0)]; }""")
    assert said == [True, False, True, False, False]
    without(re.compile(r"/api/cell(\?|$)"), no_mass)
    p.open(f"/?run={RUN}#cell", "#cell-notkept", timeout=FIRST_WAIT_MS)
    assert "dry mass (in Mass)" in p.text("#cell-notkept")
    assert "NaN" not in p.text("#content")
    i = p.pg.evaluate("""() => { const c = [...document.querySelectorAll('#content section.panel')].find((x) => x.querySelector('h2').textContent.startsWith('Volume')).querySelector('.chart');
      const h = [c, ...c.querySelectorAll('*')].find((x) => x._hoverAt); const r = c.closest('section'); h._hoverAt(+CELL_T_MID); return r.innerText; }""".replace("CELL_T_MID", str(p.pg.evaluate("fetch('/api/cell').then((r) => r.json()).then((d) => d.time[Math.floor(d.time.length / 2)])"))))
    assert "no value recorded" in i and "— fL" not in i


def test_a_number_without_a_unit_says_so(page, with_run):
    """A recorded decimal the model gives no unit, on its listener's page, in the measurements and on the Plots page, and
    a parameter on its own page: the run's own answers, with the unit taken out on the way to the page."""
    p = page(with_run)
    code, rec = cf._get(with_run, f"/api/recorded?run={RUN}")
    assert code == 200, rec
    cols = [c for g in rec["groups"] for c in g["columns"] if c["column"].startswith("listeners__") and not c["constant"]]
    col = next(c["column"] for c in cols if any(v is not None and v % 1 for v in c["values"]))
    whole = next((c for c in cols if not c["unit"] and not c["no_unit"]), None)

    def bare(route):
        r = route.fetch()
        d = r.json()
        for g in d["groups"]:
            for c in g["columns"]:
                if c["column"] == col:
                    c.update(unit="", no_unit=True)
        route.fulfill(response=r, json=d)
    p.pg.route(re.compile(r"/api/recorded(\?|$)"), bare)
    p.open(f"/?run={RUN}#listener={col.split('__')[1]}", f'.rcchart[data-col="{col}"] svg', timeout=FIRST_WAIT_MS)
    assert "(no unit recorded)" in p.text(f'.rcchart[data-col="{col}"] .rch')
    p.open(f"/?run={RUN}#plots={col}", ".plotpanel svg", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("document.querySelector('.plotpanel .punit').textContent === '(no unit recorded)'")
    if whole:                                # a count is left alone
        p.open(f"/?run={RUN}#listener={whole['column'].split('__')[1]}", f'.rcchart[data-col="{whole["column"]}"] svg', timeout=FIRST_WAIT_MS)
        assert "no unit" not in p.text(f'.rcchart[data-col="{whole["column"]}"] .rch')
    said = p.pg.evaluate("[unitOr({unit: 'fg', no_unit: true}), unitOr({no_unit: true}), unitOr({}), paramUnit({units: 'g/L'}), paramUnit({no_unit: true}), paramUnit({})]")
    assert said == ["fg", "no unit recorded", "", "g/L", '<span class="cat">no unit given</span>', ""]
    # two series on one axis: neither is read in the other's unit
    said = p.pg.evaluate("[[{name: 'a', no_unit: true}, {name: 'b', unit: 'fg'}], [{name: 'a', unit: 'fg'}, {name: 'b', unit: 'fg'}], [{name: 'a', no_unit: true}], []].map(axisUnit)")
    assert said == [{"unit": "", "say": "a: no unit recorded; b: fg"}, {"unit": "fg", "say": "fg"}, {"unit": "", "say": "no unit recorded"}, {"unit": "", "say": ""}]


def test_the_media_page_says_its_concentrations_have_no_source(page, with_run):
    """Only where none is given. This model has no media page, so it is drawn here from a made answer."""
    p = page(with_run)
    p.open("/", "#landing", timeout=FIRST_WAIT_MS)
    said = "No source is given there for the concentrations."
    made = {}
    p.pg.route("**/api/media*", lambda route: route.fulfill(json=made))
    for source, shown in ((None, True), ({"file": "media.tsv"}, False)):
        row = {"id": "GLC", "name": "glucose", "mM": 11.1, "unlimited": False, "source": source}
        made.update({"medium": "minimal", "media_ids": ["minimal"], "condition": "basal", "conditions": [], "tf_conditions": [],
                "composition": [row], "exchange": None, "run": None, "run_media": None})
        p.pg.evaluate("showMedia(null)")
        assert (said in p.text("#side .provenance")) is shown


def test_a_run_that_is_gone_is_said(page, with_run):
    """The run opened last in this browser, once; and the second run of a comparison's link, beside the first one opened."""
    p = page(with_run)
    p.open("/", "#landing", timeout=FIRST_WAIT_MS)
    p.pg.evaluate("localStorage.setItem('v2e-run', 'a-run-since-deleted')")
    p.pg.reload()
    p.pg.wait_for_selector("#runbanner:not([hidden])", timeout=FIRST_WAIT_MS)
    assert "run opened last was not found" in p.text("#runbanner") and "a-run-since-deleted" in p.text("#runbanner")
    assert "moved or deleted" in p.text("#runbanner") and p.pg.evaluate("localStorage.getItem('v2e-run')") is None
    p.open(f"/?run={RUN}&compare=another-deleted#cell", "#runbanner:not([hidden])", timeout=FIRST_WAIT_MS)
    assert "Run to compare with not opened" in p.text("#runbanner") and "another-deleted" in p.text("#runbanner")
    assert p.pg.evaluate("[runState.run, runState.compare]") == [RUN, None]


def test_a_run_whose_output_changed_is_refused_once_with_the_reason(page, with_run):
    """In place of the page, not beside parts that say in their own words that nothing was recorded; the list of
    runs stays readable, to choose another from."""
    p = page(with_run)
    p.open(f"/?run={RUN}#cell", "#content h2", timeout=FIRST_WAIT_MS)
    assert p.pg.locator("#refused").is_hidden()
    body = json.dumps({"error": f"{RUN}: output modified since first read", "changed_output": True, "run": RUN})
    # what the server refuses of such a run on these pages; the list of runs is not about one
    p.pg.route(re.compile(r"/api/(catalog|cell|checks|differences|measurements|recorded)\?.*run="), lambda route: route.fulfill(status=409, content_type="application/json", body=body))
    p.open("/", "#landing")
    for at in ("measure", "plots=global_time", "cell"):
        p.open(f"/?run={RUN}#{at}", "#refused")
        assert "output modified since first read" in p.text("#refused")
        assert p.pg.locator("#content").is_hidden() and "output modified" in p.text(".lbstat")
        assert p.pg.evaluate("document.documentElement.scrollWidth <= innerWidth")       # a long file path wraps
    p.to("runs", "#content h1, #content h2")
    assert p.pg.locator("#refused").is_hidden() and RUN in p.text("#content")


def test_the_cell_players_cards_fit_a_large_window(page, with_run):
    """Loaded, with every line of words in: the drawings' column ends inside the window with nothing cut off, the charts'
    column ends with it, and the page has nothing to scroll to. A lower window keeps the charts' own height."""
    p = page(with_run)
    p.pg.set_viewport_size({"width": 1920, "height": 1080})
    p.open(f"/?run={RUN}#player", "#pl-cellcv", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("plFrameReady(PLAYER.i)", timeout=WAIT_MS)
    ends = """() => { const l = document.querySelector('.plleft'), r = document.querySelector('.plright'), foot = (e) => e.lastElementChild.getBoundingClientRect().bottom;
        return {left: foot(l), right: foot(r), cut: l.scrollHeight - l.clientHeight, page: document.documentElement.scrollHeight - innerHeight,
                chart: r.querySelector('.plstripcharts svg').getBoundingClientRect().height}; }"""
    p.pg.wait_for_function(f"() => {{ const e = ({ends})(); return e.cut <= 1 && e.page <= 0 && e.left <= innerHeight && e.left > innerHeight - 40; }}", timeout=WAIT_MS)
    big = p.pg.evaluate(ends)
    assert big["right"] <= 1080 and (big["left"] - big["right"] < 8 or big["chart"] >= 239), big       # as far as the charts may grow
    # the line between the two drawings: about equal at first, moved by a drag either way, equal again on a double click
    tall = "() => ['#pl-chrom', '#pl-cellcv'].map((q) => document.querySelector(q) ? document.querySelector(q).offsetHeight : 0)"
    chrom, cell = p.pg.evaluate(tall)
    if chrom:
        assert abs(chrom - cell) < 0.15 * cell, (chrom, cell)
        for by, more in ((-90, "h[1] > %d" % (cell + 50)), (150, "h[1] < %d" % (cell - 20))):
            box = p.pg.locator(".plsplit").bounding_box()
            x, y = box["x"] + box["width"] / 2, box["y"] + box["height"] / 2
            p.pg.mouse.move(x, y); p.pg.mouse.down(); p.pg.mouse.move(x, y + by, steps=5); p.pg.mouse.up()
            p.pg.wait_for_function(f"() => {{ const h = ({tall})(); return {more}; }}", timeout=WAIT_MS)
        p.pg.locator(".plsplit").dblclick()
        p.pg.wait_for_function(f"() => Math.abs(({tall})()[1] - {cell}) < 8", timeout=WAIT_MS)
    p.pg.set_viewport_size({"width": 1280, "height": 700})
    p.pg.wait_for_function(f"() => ({ends})().chart < 60 && ({ends})().cut <= 1", timeout=WAIT_MS)


def test_the_cell_player_draws_a_slice_of_the_cell_to_scale(page, with_run):
    """Where the model declares a slice, the cell is drawn as one, through its middle: each thing in it is its recorded
    count × the slice's share of the cell's volume, rounded, and exactly that many are drawn. The schematic, once
    chosen, draws one mark for many instead, and is remembered."""
    p = page(with_run)
    p.open(f"/?run={RUN}#player", "#pl-range", timeout=FIRST_WAIT_MS)
    m = p.pg.evaluate("PLAYER.meta")
    cell = m["cell"] or {}
    sl = cell.get("slice")
    if not sl or not p.pg.evaluate("plSliceCan(PLAYER.meta)"):
        pytest.skip("the model declares no slice of its cell")
    p.pg.evaluate("localStorage.removeItem('pl.look'); plSeek(Math.floor(PLAYER.meta.time.length / 2))")
    p.pg.wait_for_function("PLAYER.frames.has(PLAYER.i)", timeout=WAIT_MS)
    p.pg.evaluate("plCell()")
    i = p.pg.evaluate("PLAYER.i")
    S, w = m["series"], cell["shape"]["width_um"]
    vol = S[cell["volume"]][i]
    assert vol, "no volume recorded at the middle of the run"
    length = max(w, (vol - math.pi * w ** 3 / 6) / (math.pi * w * w / 4) + w)
    share = ((length - w) * w + math.pi * w * w / 4) * sl["thickness_nm"] / 1000 / vol
    hits = p.pg.evaluate("PL_HITS['pl-cellcv'].map((h) => h[3])")
    frame = p.pg.evaluate("PLAYER.frames.get(PLAYER.i)")
    nucleoids = S.get(sl.get("nucleoids"), [None] * (i + 1))[i]
    checked = 0
    for d in sl.get("cytoplasm", []) + sl.get("on_dna", []):
        if d.get("key"):
            x, name = S[d["key"]][i], m["labels"].get(d["key"], d["key"])
        else:
            layer = (frame.get("layers") or {}).get(d["layer"])
            x = len(layer["c"]) if layer and layer.get("c") is not None else None
            name = next((x2["label"] for x2 in m["chromosome"]["layers"] if x2["key"] == d["layer"]), d["layer"])
        if x is None or (d in sl.get("on_dna", []) and not nucleoids):
            continue
        want = math.floor(x * share + 0.5)
        got = sum(1 for t in hits if t.startswith(f"{name} · the slice holds {want:,} of the run's {round(x):,} "))
        assert got == want, f"{name}: {got} drawn, the slice holds {want} ({x} × {share:.4f})"
        checked += 1
    assert checked, "nothing the slice declares was recorded at the middle of the run"
    assert "in the slice" in p.text("#pl-cellcounts")
    p.pg.click("#pl-look [data-look=schematic]")
    p.pg.wait_for_timeout(300)
    assert "in the slice" not in p.text("#pl-cellcounts"), "the schematic, chosen, still draws the slice"
    p.open(f"/?run={RUN}#player", "#pl-range", timeout=FIRST_WAIT_MS)
    assert p.pg.get_attribute("#pl-look [data-look=schematic]", "aria-pressed") == "true", "the choice of the schematic is not remembered"
    p.pg.evaluate("localStorage.removeItem('pl.look')")


def test_the_slices_copies_of_a_place_part_as_the_forks_advance(page, with_run):
    """The slice's DNA on a synthetic chromosome of uneven replichores: a place not yet copied is one place whichever copy it
    is asked for on; copied, its two copies part further as the forks go on, without a jump from one step to the next, from the
    step the round begins (both forks at the origin) to the two nucleoids drawn once it is done; a round begun on a copy too.
    As on the Chromosome panel, the origins end up further apart than the places near the terminus, and those do not fly apart."""
    p = page(with_run)
    p.open(f"/?run={RUN}#player", "#pl-range", timeout=FIRST_WAIT_MS)
    d = p.pg.evaluate("""() => {
      const R0 = 1000, R1 = 800, m = {replichores: [R0, R1]}, tree = {1: 0, 2: 0, 3: 1, 4: 1}, L = {j: 0, cx: 0, cy: 0, rx: 220, ry: 60}, ends = {rx: 150, gap: 1.08, on: 0};
      const one = (c, d) => plSliceDna(m, {tree, forks: {c, d}, layers: {}}, [L], ends), far = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);
      const N = 400, x = 10, late = 940, apart = [], hop = [], lates = []; let last = null;
      for (let k = 0; k <= N; k++) { const D = one([R0 * k / N, -R1 * k / N], [0, 0]), at = [D.at(1, x), D.at(2, x)]; apart.push(far(...at)); lates.push(far(D.at(1, late), D.at(2, late))); if (last) hop.push(Math.max(far(at[0], last[0]), far(at[1], last[1]))); last = at; }
      const two = plSliceDna(m, {tree, forks: {c: [], d: [1, 2]}, layers: {}}, [-1, 1].map((s, j) => ({j, cx: 162 * s, cy: 0, rx: 150, ry: 60})), null);
      const half = one([500, -400], [0, 0]), nest = one([500, -400, 100, -80], [0, 0, 1, 1]);
      // the forks' places not recorded: the one chromosome counted, whole, with every copy's things on it
      const lost = plSliceDna({...m, chromosome: {forks: "forks"}}, {tree, layers: {rnap: {c: [x, x, x], d: [0, 1, 2]}}}, [L], ends);
      return {lost: [lost.roots.length, lost.rounds.length, lost.strands.length, far(lost.at(1, x), lost.at(2, x))], apart, lates, unknown: plSliceDna(m, null, [L], ends).strands.length, hop: Math.max(...hop), ends: [far(last[0], two.at(1, x)), far(last[1], two.at(2, x))],
        ahead: far(half.at(1, 700), half.at(2, 700)), fork: far(half.at(1, 500), half.at(2, 500)), nested: far(nest.at(3, x), nest.at(4, x)), unnested: far(nest.at(3, 300), nest.at(4, 300)),
        rounds: nest.rounds.length, strands: nest.strands.length, finite: nest.strands.every((z) => z.pts.every((q) => q.every(isFinite)))}; }""")
    apart = d["apart"]
    assert apart[0] < 0.01 and apart[-1] > apart[len(apart) // 2] > apart[len(apart) // 20] > 0, apart[::40]
    assert d["hop"] < apart[-1] / 20, d["hop"]
    assert max(d["ends"]) < 0.01, "the copies are not where the two chromosomes are drawn once replication is done"
    assert d["ahead"] < 0.01 and d["fork"] < 0.01 and d["unnested"] < 0.01 < d["nested"], {k: d[k] for k in ("ahead", "fork", "nested", "unnested")}
    lates = d["lates"]
    assert lates[370] < 0.01 < lates[-1] < apart[-1] / 2, "places near the terminus are further apart than the origins"
    assert max(b - a for a, b in zip(lates, lates[1:])) < apart[-1] / 20, "the copies of a place near the terminus fly apart"
    assert d["unknown"] == 1, "the nucleoid is not drawn at a time step whose places are not known"
    assert d["lost"] == [1, 0, 1, 0], "without the forks' places the slice draws more than the chromosomes counted"
    # two arms not yet copied; on one copy, a round of its own: its two arms and its two copies; the other copy whole
    assert (d["rounds"], d["strands"], d["finite"]) == (2, 7, True), d


def test_following_a_protein_in_the_slice_draws_every_copy(page, with_run):
    """Following keeps the slice, where the cell can be drawn as one: every recorded copy is drawn (one mark for as many as
    each mark says), not the slice's share, its gene is ringed on the DNA, and nothing is drawn at an unknown place."""
    p = page(with_run)
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    copies = [r for r in cat["rows"] if r.get("end") and not r.get("kept_as")]          # a gene's own: one it can follow
    if not copies:
        pytest.skip("the run recorded no protein copies")
    pid = max(copies, key=lambda r: r["end"])["id"]
    p.open(f"/?run={RUN}#player/{urllib.parse.quote(pid)}", ".plfollow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("typeof PLAYER !== 'undefined' && PLAYER.focus && PLAYER.focus.id", timeout=WAIT_MS)
    if not p.pg.evaluate("plSliceCan(PLAYER.meta)"):
        pytest.skip("the model declares no slice of its cell")
    p.pg.evaluate("localStorage.removeItem('pl.look'); plSeek(Math.floor(PLAYER.meta.time.length / 2))")
    p.pg.wait_for_function("PLAYER.frames.has(PLAYER.i)", timeout=WAIT_MS)
    p.pg.evaluate("plCell()")
    assert p.pg.get_attribute("#pl-look [data-look=slice]", "aria-pressed") == "true"
    assert p.pg.locator("#pl-look [data-look=slice]").is_enabled()
    d = p.pg.evaluate("""() => { const X = plFocus(), H = PL_HITS["pl-cellcv"], mine = H.filter((h) => /: one molecule, /.test(h[3]));
      const per = mine.length ? (mine[0][3].match(/1 mark = ([\\d,]+)/) || [0, "1"])[1].replace(/,/g, "") : null;
      return {recorded: X.at("protein"), marks: mine.length, per: per && +per, rings: H.filter((h) => /\\(followed: /.test(h[3])).length,
              units: X.spans.length, lost: H.filter((h) => !isFinite(h[0]) || !isFinite(h[1])).length}; }""")
    assert d["recorded"] and d["marks"] == math.floor(d["recorded"] / d["per"] + 0.5), d
    assert d["lost"] == 0, d
    assert d["units"] == 0 or d["rings"] > 0, d
    assert "every copy" in p.text("#pl-cellfoot")



def test_the_schematic_names_each_place_on_the_chromosome_once_at_a_size_to_read(page, with_run):
    """The schematic cell holds the Chromosome panel's drawing made small: it comes without its words, too small to read there,
    and the cell writes its own over it. A followed gene is ringed and named, as in the slice."""
    p = page(with_run)
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    copies = [r for r in cat["rows"] if r.get("end") and not r.get("kept_as")]          # a gene's own: one it can follow
    if not copies:
        pytest.skip("the run recorded no protein copies")
    pid = max(copies, key=lambda r: r["end"])["id"]
    p.open(f"/?run={RUN}#player/{urllib.parse.quote(pid)}", ".plfollow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("typeof PLAYER !== 'undefined' && PLAYER.focus && PLAYER.focus.id", timeout=WAIT_MS)
    p.pg.evaluate("localStorage.setItem('pl.look', 'schematic')")
    try:
        for at in (0, 0.5, 0.97):
            p.pg.evaluate("(at) => plSeek(Math.floor(PLAYER.meta.time.length * at))", at)
            p.pg.wait_for_function("plFrameReady(PLAYER.i)", timeout=WAIT_MS)
            # every word written while the two are drawn, by the canvas it is written on (one off the page has no id)
            d = p.pg.evaluate("""() => { const P = CanvasRenderingContext2D.prototype, was = P.fillText, copy = P.drawImage, said = [], from = [];
              P.fillText = function (t, ...r) { said.push([this.canvas.id, String(t), parseFloat(this.font.match(/([\\d.]+)px/)[1]) * plShrink(this.canvas, 620, 260)]); return was.call(this, t, ...r); };
              P.drawImage = function (src, ...r) { if (this.canvas.id === "pl-cellcv") from.push(src.id || ""); return copy.call(this, src, ...r); };
              try { plDrawChrom(); plCell(); } finally { P.fillText = was; P.drawImage = copy; }
              return {from, off: said.filter((s) => !s[0]), cell: said.filter((s) => s[0] === "pl-cellcv"), genes: plFocus().spans.flatMap((s) => s.genes), placed: !!PLAYER.spotsAt,
                      origin: PLAYER.meta.chromosome && PLAYER.meta.chromosome.origin, rings: PL_HITS["pl-cellcv"].filter((h) => /<br>followed: /.test(h[3])).length}; }""")
            if not d["placed"]:
                continue                                   # this run does not say where things are on its chromosome
            assert not d["off"], f"words on the small drawing, under the cell's own: {d['off']}"
            assert d["from"] and "pl-chrom" not in d["from"], "the cell copies the panel's own drawing, words and all"
            words = [t for _, t, _ in d["cell"]]
            assert d["origin"] in words, words
            assert all(px >= 8.4 for _, _, px in d["cell"]), d["cell"]
            if d["genes"]:
                assert d["rings"] > 0 and any(g in w for g in d["genes"] for w in words), d
    finally:
        p.pg.evaluate("localStorage.removeItem('pl.look')")


def test_what_is_faded_behind_the_followed_still_says_what_it_is(page, with_run):
    """Hovering the cell while something is followed: what is followed answers wherever it is, and what is faded behind it
    answers elsewhere, saying that it is the background."""
    p = page(with_run)
    p.open(f"/?run={RUN}#player", "#pl-cellcv", timeout=FIRST_WAIT_MS)
    d = p.pg.evaluate("""() => { const cv = document.getElementById("pl-cellcv"), b = cv.getBoundingClientRect(), tip = document.getElementById("pl-tip");
      PLAYER.playing && plStop(); PL_HITS[cv.id] = [[50, 50, 6, "followed"]]; PL_HITS_BACK[cv.id] = [[52, 50, 20, "behind"]];
      const at = (x, y) => { cv.dispatchEvent(new MouseEvent("mousemove", {clientX: b.left + x, clientY: b.top + y, bubbles: true})); return tip.hidden ? null : tip.textContent; };
      return [at(52, 50), at(62, 50), at(90, 50)]; }""")
    assert d == ["followed", "behind", None], d

#: notes the outline the cell is drawn with, as the canvas is told to draw it (the envelope's widest line is along it)
_NOTE_OUTLINE = """() => { const P = CanvasRenderingContext2D.prototype, cell = (c) => c.canvas.id === "pl-cellcv";
  for (const m of ["beginPath", "moveTo", "lineTo", "bezierCurveTo", "arc", "closePath"]) { const o = P[m];
    P[m] = function (...a) { if (cell(this)) { if (m === "beginPath") this._p = new Path2D(); else (this._p || (this._p = new Path2D()))[m](...a); } return o.apply(this, a); }; }
  const st = P.stroke; P.stroke = function (...a) { if (cell(this) && this.lineWidth > 8 && this._p && (!window._wall || this.lineWidth > window._wall.w))
    window._wall = {p: this._p, w: this.lineWidth, j: this.lineJoin}; return st.apply(this, a); }; }"""
#: draws the cell and counts the cytoplasm's marks, and those in the envelope or outside the cell
_MARKS = """() => { window._wall = null; plCellDraw(plFocus());
  const t = document.createElement("canvas").getContext("2d"), W = window._wall; if (!W) return null;
  t.lineWidth = W.w; t.lineJoin = W.j; let n = 0, out = [];
  for (const [x, y, , text] of PL_HITS["pl-cellcv"]) { if (!/one mark =|1 mark =|one molecule|ribosome translating|full-length/.test(text) || /nascent/.test(text)) continue;
    n++; if (!t.isPointInPath(W.p, x, y) || t.isPointInStroke(W.p, x, y)) out.push([Math.round(x), Math.round(y), text.slice(0, 60)]); }
  return {n, out}; }"""


def test_an_amount_that_is_no_one_genes_is_not_followed_and_says_why(page, with_run):
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    kept = next((r for r in cat["rows"] if r.get("kept_as") and r.get("end")), None)
    if kept is None:
        pytest.skip("the model keeps no such amount")
    code, got = cf._get(with_run, f"/api/player-focus?run={RUN}&id={urllib.parse.quote(kept['id'])}")
    assert code == 404 and kept["full"] in got["error"]
    p = page(with_run)
    p.open(f"/?run={RUN}#id={urllib.parse.quote(kept['id'])}", ".idtab", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_selector("#c-count", timeout=WAIT_MS)
    assert kept["full"] in p.pg.inner_text(".idtab") and not p.pg.query_selector("a.plgo")


def test_nothing_of_the_cytoplasm_is_drawn_in_the_envelope_as_the_septum_closes(page, with_run):
    """The furrow grows in through where the cytoplasm's molecules were: they are moved aside by it, so none is drawn in
    the periplasm or outside the cell, at any depth of the septum, nor while the daughters part."""
    p = page(with_run)
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    cytosolic = [r for r in cat["rows"] if r.get("end") and not r.get("kept_as") and "cytosol" in str(r.get("compartment") or r.get("where") or "cytosol")]
    if not cytosolic:
        pytest.skip("the run recorded no protein copies")
    pid = max(cytosolic, key=lambda r: r["end"])["id"]
    p.open(f"/?run={RUN}#player/{urllib.parse.quote(pid)}", ".plfollow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("typeof PLAYER !== 'undefined' && PLAYER.focus && PLAYER.focus.id", timeout=WAIT_MS)
    p.pg.evaluate(_NOTE_OUTLINE)
    p.pg.evaluate("plSeek(Math.floor(PLAYER.meta.time.length / 2))")
    p.pg.wait_for_timeout(1500)
    # an envelope, for a model that declares none (no molecule of it is put there), and the septum at set depths, whether
    # or not this run reaches them
    p.pg.evaluate("""() => { const c = PLAYER.meta.cell; if (!(c.envelope || []).some((e) => e.at === "inner"))
      c.envelope = ["outer", "between", "inner"].map((at) => ({tag: `test-${at}`, at, label: at})); c.division = "test_pinch"; }""")
    seen = {}
    for depth in (0, 0.2, 0.5, 0.7, 0.85, 0.95, 0.99, 1):
        p.pg.evaluate("(d) => { PLAYER.meta.series.test_pinch = PLAYER.meta.time.map(() => d); }", depth)
        seen[f"septum {depth}"] = p.pg.evaluate(_MARKS)
    p.pg.evaluate("PLAYER.meta.series.test_pinch = PLAYER.meta.time.map(() => 0)")
    for sp in (0.2, 0.5, 0.9, 1, 1.5):
        p.pg.evaluate("(sp) => { PLAYER.split = sp; }", sp)
        seen[f"dividing {sp}"] = p.pg.evaluate(_MARKS)
    p.pg.evaluate("PLAYER.split = null")
    assert all(x and x["n"] > 0 for x in seen.values()), {k: x and x["n"] for k, x in seen.items()}
    assert not any(x["out"] for x in seen.values()), {k: x["out"][:3] for k, x in seen.items() if x["out"]}


def test_the_metabolic_network_shows_the_runs_fluxes(page, with_run):
    """The run's recorder kept every reaction's flux: the whole network opens with them, its clock in the run's
    time, and says so where they never change."""
    p = page(with_run)
    p.open(f"/?run={RUN}#network", "#net-range", timeout=FIRST_WAIT_MS)
    d = p.pg.evaluate("({active: MN.d.active.length, ticks: MN.d.time.length, unit: MN.d.unit, why: MN.d.no_flux,"
                      " steady: MN.d.steady})")
    assert d["why"] is None and d["active"] > 0 and d["ticks"] > 1 and d["unit"], d
    assert not re.search(r"\d:\d\d", p.text("#net-time")) and " of " in p.text("#net-time")
    side = p.text("#net-side") if p.pg.locator("#net-side").count() else p.pg.locator("body").inner_text()
    assert ("All fluxes are constant over this run" in side) == bool(d["steady"]), "the unchanging-fluxes note does not match the run"


def test_the_genome_page_puts_every_gene_where_the_models_table_does(page, no_run):
    """No run needed. Each gene has the ends and strand the model's own table gives it (written 1 or 0 there). A gene searched
    for is picked, brought into the close-up and kept in the address with the view and the factor, so a reload shows the same."""
    import csv
    code, d = cf._get(no_run, "/api/genome")
    assert code == 200, d
    with open(MGEN / "datasets" / "karr_gene_expression.csv", newline="", encoding="utf-8") as fh:
        table = {r["gene_id"]: (int(r["start_coordinate"]), int(r["end_coordinate"]), r["direction"] == "1") for r in csv.DictReader(fh)}
    assert len(set(x[2] for x in table.values())) == 2 and {g["id"]: (g["from"], g["to"], g["forward"]) for g in d["genes"]} == table
    p = page(no_run)
    p.open("/#genome", "#gn-over", timeout=FIRST_WAIT_MS)
    on = next(u for u in d["units"] if u["tfs"])
    gene, tf = d["genes"][on["genes"][0]], d["tfs"][on["tfs"][0][0]]
    p.pg.fill("#gn-q", gene["id"])
    p.pg.keyboard.press("Enter")
    p.pg.wait_for_function("GN.sel && GN.hits.zoom.some((h) => h[4] === GN.sel)", timeout=WAIT_MS)
    info = p.text("#gn-info")
    first, last = (gene["from"], gene["to"]) if gene["forward"] else (gene["to"], gene["from"])
    assert f"{first:,} → {last:,} bp" in info and tf["name"] in info, info
    # no database is linked to this model: its ids are plain text
    assert not any(g["link"] for g in d["genes"]) and p.pg.locator("#gn-info a.ext").count() == 0 and gene["id"] in info
    p.pg.select_option("#gn-tf", label=tf["name"])
    p.pg.click("[data-gnview=rows]")
    state = "({gene: GN.sel && GN.sel.id, view: GN.view, tf: GN.tf, lit: GN.d.genes.filter(gnLit).length, inRows: new Set(GN.rows.rows.flatMap((r) => r.genes.map((q) => q[1]))).size})"
    was = p.pg.evaluate(state)
    regulated = {i for u in d["units"] if any(d["tfs"][t]["id"] == tf["id"] for t, _ in u["tfs"]) for i in u["genes"]}
    assert was == {"gene": gene["id"], "view": "rows", "tf": d["tfs"].index(tf), "lit": len(regulated), "inRows": len(table)}, was
    p.pg.reload()
    p.pg.wait_for_function("GN.d && GN.hits.over.length", timeout=FIRST_WAIT_MS)
    assert p.pg.evaluate(state) == was
    # shorter rows show more: every unit then stands in a row, the picked gene stays where it was, and what is on the screen is drawn
    where = "document.querySelector('.gnbox').getBoundingClientRect().top + GN.rows.rows[Math.floor(((GN.sel.from + GN.sel.to) / 2 - 1) / GN.rows.per)].mid"
    p.pg.evaluate("gnShowRow((GN.sel.from + GN.sel.to) / 2)")
    per, y = p.pg.evaluate("GN.rows.per"), p.pg.evaluate(where)
    while not p.pg.evaluate("GN.rows.units"):
        p.pg.click("[data-gnrow='1']")
    assert p.pg.evaluate("GN.rows.per") < per and abs(p.pg.evaluate(where) - y) < 2
    assert p.pg.evaluate("new Set(GN.rows.rows.flatMap((r) => r.units.map((q) => q[1]))).size") == len(d["units"])
    # where each unit starts is marked: pointing at a mark names every unit that starts there, and outlines their genes
    mark = p.pg.evaluate("""(() => { const b = document.querySelector('#gn-over').getBoundingClientRect();
        const h = GN.hits.over.find((h) => { const y = b.top + (h[1] + h[3]) / 2; return h[4].starts && y > 200 && y < innerHeight - 20; });
        return [b.left + (h[0] + h[2]) / 2, b.top + (h[1] + h[3]) / 2]; })()""")
    p.pg.mouse.move(*mark)
    hot = p.pg.evaluate("GN.hot.map((u) => [u.id, u.forward ? u.from : u.to])")
    assert hot and len({at for _, at in hot}) == 1 and all(u in p.text("#pl-tip") for u, _ in hot), hot
    p.pg.mouse.move(2, 2)
    assert p.pg.evaluate("GN.hot") is None
    # and longer again, by the button and by a pinch (a wheel with Ctrl held), which is not left to the browser
    shown = p.pg.evaluate("GN.rows.per")
    p.pg.click("[data-gnrow='-1']")
    assert p.pg.evaluate("GN.rows.per") > shown
    pinch = """(d) => [...Array(10)].every(() => { const e = new WheelEvent('wheel', {deltaY: d, ctrlKey: true, bubbles: true, cancelable: true});
                 document.querySelector('#gn-over').dispatchEvent(e); return e.defaultPrevented; })"""
    assert p.pg.evaluate(pinch, -4) and p.pg.evaluate("GN.rows.per") == shown
    assert p.pg.evaluate(pinch, 4) and p.pg.evaluate("GN.rows.per") > shown
    p.pg.click("[data-gnrow='1']")
    p.pg.evaluate("scrollTo(0, document.querySelector('.gnbox').getBoundingClientRect().bottom + scrollY - innerHeight)")
    p.pg.wait_for_function("GN.rows.end >= GN.rows.H - 1 && GN.hits.over.some((h) => h[4].tfs)", timeout=WAIT_MS)
    hit = p.pg.evaluate("(() => { const b = document.querySelector('#gn-over').getBoundingClientRect(), h = GN.hits.over.findLast((h) => gnIsGene(h[4]) && h[2] - h[0] > 9);"
                        " return [b.left + (h[0] + h[2]) / 2, b.top + (h[1] + h[3]) / 2, h[4].id]; })()")
    p.pg.mouse.click(hit[0], hit[1])
    assert p.pg.evaluate("GN.sel.id") == hit[2] and hit[2] in p.text("#pl-pin")


def test_the_genome_pages_box_finds_anything_with_a_place_on_the_genome(page, no_run):
    """A gene, a unit, a factor, the origin or a position: each is listed under its kind and shown where it is. A unit picked
    is kept in the address, and is picked by a click on its arrow too."""
    code, d = cf._get(no_run, "/api/genome")
    assert code == 200, d
    p = page(no_run)
    p.open("/#genome", "#gn-over", timeout=FIRST_WAIT_MS)

    def find(typed, kind):
        p.pg.fill("#gn-q", typed)
        at = p.pg.evaluate("""(kind) => { let k = null; for (const e of document.querySelector('#gn-res').children) {
            if (e.matches('.gnsec')) k = e.textContent.split(' · ')[0]; else if (k === kind && e.dataset.at) return e.dataset.at; } return null; }""", kind)
        assert at is not None, f"{typed!r} finds nothing under {kind}: {p.text('#gn-res')}"
        p.pg.click(f'#gn-res [data-at="{at}"]')
        p.pg.wait_for_timeout(60)
    shown = "[GN.c - GN.w / 2, GN.c + GN.w / 2]"
    unit = next(u for u in d["units"] if u["tfs"])
    find(unit["id"], "Transcription units")
    low, high = p.pg.evaluate(shown)
    info = p.text("#gn-info")
    assert low < unit["from"] and high > unit["to"] and unit["id"] in info and "transcription unit" in info, info
    assert all(d["genes"][g]["symbol"] in info for g in unit["genes"]) and all(d["tfs"][t]["name"] in info for t, _ in unit["tfs"]), info
    p.pg.reload()
    p.pg.wait_for_function("GN.d && GN.unit && GN.hits.zoom.length", timeout=FIRST_WAIT_MS)
    assert p.pg.evaluate("GN.unit.id") == unit["id"] and unit["id"] in p.text("#gn-info")
    box = lambda: p.pg.evaluate("document.querySelector('#gn-q').value")                       # noqa: E731
    assert box().startswith(p.pg.evaluate("GN.unit.name || GN.unit.id") + " · transcription unit")                  # the box says what is picked, also after a reload
    # its own gene also lists it, and a gene picked takes its place
    find(d["genes"][unit["genes"][0]]["id"], "Transcription units")
    find(d["genes"][unit["genes"][0]]["id"], "Genes")
    assert p.pg.evaluate("[GN.sel.id, GN.unit]") == [d["genes"][unit["genes"][0]]["id"], None]
    hit = p.pg.evaluate("(() => { const b = document.querySelector('#gn-zoom').getBoundingClientRect(), h = GN.hits.zoom.find((h) => h[4].tfs && h[0] > 20 && h[2] < b.width - 20);"
                        " return [b.left + (h[0] + h[2]) / 2, b.top + (h[1] + h[3]) / 2, h[4].id]; })()")
    p.pg.mouse.click(hit[0], hit[1])
    assert p.pg.evaluate("[GN.unit.id, GN.sel]") == [hit[2], None]
    assert box().startswith(p.pg.evaluate("GN.unit.name || GN.unit.id") + " · transcription unit")
    # a factor sets the menu
    tf = unit["tfs"][0][0]
    find(d["tfs"][tf]["id"], "Transcription factors")
    assert p.pg.evaluate("[GN.tf, +document.querySelector('#gn-tf').value]") == [tf, tf]
    assert p.pg.evaluate("GN.hits.zoom.some((h) => h[4].tfs && gnLit(h[4]))"), "nothing of the factor's in the close-up"
    assert box().startswith(d["tfs"][tf]["name"] + " · transcription factor") and p.pg.evaluate("GN.sel === null && gnLit(GN.unit)")
    # its units one after another, round the genome and back, by the buttons and by a click on their marks; the box still names it
    mine = {u["id"] for u in d["units"] if any(t == tf for t, _ in u["tfs"])}
    seen = [p.pg.evaluate("GN.unit.id")]
    for _ in range(len(mine)):
        p.pg.click(".gnbar [data-gnstep='1']")
        seen.append(p.pg.evaluate("GN.unit.id"))
        low, high = p.pg.evaluate(shown)
        assert low < p.pg.evaluate("GN.unit.from") and high > p.pg.evaluate("GN.unit.to")
    assert set(seen) == mine and seen[0] == seen[-1] and f"of {len(mine)} units" in p.text(".gnbar .gnstep")
    p.pg.click(".gnbar [data-gnstep='-1']")
    assert p.pg.evaluate("GN.unit.id") == seen[-2] and box().startswith(d["tfs"][tf]["name"] + " · transcription factor")
    x, y = p.pg.evaluate("""((id) => { const b = document.querySelector('#gn-over').getBoundingClientRect(), r = GN.ring, a = (gnMid(GN.d.unitById.get(id)) - r.top) / GN.d.length * 2 * Math.PI - Math.PI / 2;
        return [b.left + r.x + (r.R - 24) * Math.cos(a), b.top + r.y + (r.R - 24) * Math.sin(a)]; })""", seen[0])
    p.pg.mouse.click(x, y)
    assert p.pg.evaluate("GN.unit.id") in mine and p.pg.evaluate("GN.named.tf")
    was = p.pg.evaluate("[GN.unit.id, GN.tf]")
    p.pg.reload()
    p.pg.wait_for_function("GN.d && GN.unit && GN.hits.zoom.length", timeout=FIRST_WAIT_MS)
    assert p.pg.evaluate("[GN.unit.id, GN.tf]") == was and "transcription factor" in box()
    # each has a × that lets go of it: the box's of the factor it names and its unit, the menu's of the factor alone
    nothing = "[GN.sel, GN.unit, GN.tf, document.querySelector('#gn-q').value, location.hash]"
    p.pg.click("#gn-clear")
    assert p.pg.evaluate(nothing) == [None, None, -1, "", "#genome"]
    assert not p.pg.is_visible("#gn-clear") and not p.pg.is_visible("#gn-tfx") and not p.pg.is_visible(".gnbar .gnstep")
    p.pg.select_option("#gn-tf", str(tf))
    p.pg.click("#gn-tfx")
    assert p.pg.evaluate(nothing) == [None, None, -1, "", "#genome"]
    other = d["genes"][unit["genes"][0]]
    find(other["id"], "Genes")
    p.pg.select_option("#gn-tf", str(tf))
    p.pg.click("#gn-tfx")
    assert p.pg.evaluate("[GN.sel.id, GN.tf]") == [other["id"], -1]
    # the next search starts afresh: it is not faded by the factor of the last one, nor by one chosen in the menu
    gene = d["genes"][unit["genes"][0]]
    find(gene["id"], "Genes")
    called = " · ".join([gene["symbol"], "gene"] + [gene["name"]] * (gene["name"] not in (None, gene["symbol"])))
    menu = "[GN.tf, +document.querySelector('#gn-tf').value, /tf=/.test(location.hash)]"
    assert p.pg.evaluate(menu) == [-1, -1, False] and box() == called
    p.pg.select_option("#gn-tf", str(tf))
    assert box() == called and p.pg.evaluate("GN.sel.id") == gene["id"]        # the menu leaves what is picked
    find(d["sites"]["origin"]["name"], "Places")
    assert p.pg.evaluate(menu) == [-1, -1, False] and box().startswith(d["sites"]["origin"]["name"]) and p.pg.evaluate("GN.sel") is None
    # half a word left behind goes back to what is shown, and emptying the box lets go of it
    find(gene["id"], "Genes")
    p.pg.click("#gn-q")
    p.pg.keyboard.type("zz")
    assert box() == "zz"                                                          # typed over the name, not after it
    p.pg.mouse.click(5, 500)
    p.pg.wait_for_function("(s) => document.querySelector('#gn-q').value === s", arg=called, timeout=WAIT_MS)
    p.pg.fill("#gn-q", "")
    assert p.pg.evaluate("[GN.sel, /gene=/.test(location.hash)]") == [None, False]
    find(d["sites"]["origin"]["name"], "Places")
    assert abs(p.pg.evaluate("GN.c") - d["sites"]["origin"]["at"]) <= 1
    a, b = d["length"] // 4, d["length"] // 4 + 30000
    find(f"{a:,}-{b:,}", "Position")
    low, high = p.pg.evaluate(shown)
    assert abs(low - a) < 3 and abs(high - b) < 3
    say = lambda t: p.pg.evaluate("(t) => { const s = gnStretch(t); return s && (s.error ? 'off' : [s.from, s.to]); }", t)       # noqa: E731
    assert say("1,234") == [1234, 1234] and say("0.1 Mb") == [100000, 100000] and say("20–30 kb") == [20000, 30000]
    assert say(f"{d['length']} - 10") == [d["length"], d["length"] + 10]                       # over the genome's first base
    assert say(str(d["length"] + 1)) == "off" and say("0") == "off" and say("1.5") is None and say("abc") is None
    p.pg.fill("#gn-q", "no such thing <b>")
    assert "Nothing on the genome matches “no such thing <b>”" in p.text("#gn-res")


def test_the_whole_genome_and_the_close_up_share_their_width_by_a_handle(page, no_run):
    """Dragging the handle widens one card and narrows the other, neither past its least width, and both drawings are made
    again to fit; the share is kept over a reload, and a double click gives the fitted width back. No handle beside the rows."""
    p = page(no_run)
    size = """() => ['#gn-over', '#gn-zoom'].map((q) => { const c = document.querySelector(q), w = c.getBoundingClientRect().width;
        return [Math.round(w), Math.abs(c.width / devicePixelRatio - w) < 2]; })"""

    def drawn():
        p.pg.wait_for_function(f"() => GN.d && ({size})().every((x) => x[1])", timeout=WAIT_MS)
        return [w for w, _ in p.pg.evaluate(size)]

    def drag(dx):
        b = p.pg.locator(".gngrip").bounding_box()
        x, y = b["x"] + b["width"] / 2, b["y"] + 120
        p.pg.mouse.move(x, y)
        p.pg.mouse.down()
        p.pg.mouse.move(x + dx, y, steps=6)
        p.pg.mouse.up()
        return drawn()
    p.open("/#genome", "#gn-info", timeout=FIRST_WAIT_MS)
    over, zoom = drawn()
    wider = drag(120)
    assert abs(wider[0] - over - 120) <= 2 and abs(zoom - wider[1] - 120) <= 2, (over, zoom, wider)
    ring = p.pg.evaluate("GN.ring.R")
    p.pg.reload()
    p.wait("#gn-info", timeout=FIRST_WAIT_MS)
    assert drawn() == wider and p.pg.evaluate("GN.ring.R") == ring
    least, most = drag(-3000), drag(3000)
    assert 250 < least[0] < over and 300 < most[1] < zoom, (least, most)
    p.pg.locator(".gngrip").dblclick()
    fitted = drawn()                            # the bar above may have settled since the first drawing, by a pixel or two
    assert abs(fitted[0] - over) <= 2 and sum(fitted) == over + zoom, (over, zoom, fitted)
    # less room, after the page was drawn (the run bar grew): the card is fitted again by itself, as a double click would
    p.pg.evaluate("() => { const b = document.querySelector('#linbar'); b.style.minHeight = `${b.offsetHeight + 20}px`; }")
    p.pg.wait_for_function(f"() => ({size})()[0][0] === {fitted[0] - 20}", timeout=WAIT_MS)
    smaller = drawn()
    p.pg.locator(".gngrip").dblclick()
    assert drawn() == smaller
    p.pg.evaluate("document.querySelector('#linbar').style.minHeight = ''")
    p.pg.wait_for_function(f"() => ({size})()[0][0] === {fitted[0]}", timeout=WAIT_MS)
    p.pg.set_viewport_size({"width": 1920, "height": 1080})           # a larger screen: a larger ring, all of it and its key in sight
    p.pg.wait_for_function(f"() => ({size})()[0][0] > {over + 40}", timeout=WAIT_MS)
    drawn()
    foot = p.pg.evaluate("[document.querySelector('#gn-key').getBoundingClientRect().bottom, document.querySelector('.gnwrap').getBoundingClientRect().bottom]")
    assert foot[0] < 1080 and 1000 < foot[1] <= 1080, foot
    for w, h in ((1440, 900), (1920, 1080), (3840, 2160)):            # the ring takes its card's height: its key ends just above the card's foot
        p.pg.set_viewport_size({"width": w, "height": h})
        p.pg.wait_for_function("""() => { const k = document.querySelector('#gn-key').getBoundingClientRect().bottom, c = document.querySelector('.gnwrap').getBoundingClientRect().bottom;
            return c - k >= 12 && c - k <= 48; }""", timeout=WAIT_MS)
    p.pg.locator("[data-gnview=rows]").click()
    p.pg.wait_for_function("GN.view === 'rows'")
    assert not p.pg.locator(".gngrip").is_visible()


def test_a_page_left_before_it_loaded_does_not_draw_over_the_next_one(page, no_run):
    """A molecule's, a reaction's and a process's page wait for the server. Back before the answer comes: the page returned to stays."""
    code, d = cf._get(no_run, "/api/genome")
    assert code == 200, d
    p = page(no_run)
    p.open("/#genome", "#gn-over", timeout=FIRST_WAIT_MS)
    for hash_, api in ((f"id={next(u['page'] for u in d['units'] if u['page'])}", "entity"), ("id=reaction:none", "reaction"), ("id=process:none", "process")):
        held = []
        p.pg.route(f"**/api/{api}?*", lambda route: held.append(route))
        p.pg.evaluate("(h) => { location.hash = h; }", hash_)
        for _ in range(100):
            if held:
                break
            p.pg.wait_for_timeout(50)
        assert held, f"{api} was not asked for"
        p.pg.go_back()
        p.pg.wait_for_function("GN.d && !!document.querySelector('#gn-over') && document.querySelector('#gn-info')", timeout=WAIT_MS)
        with p.pg.expect_response(f"**/api/{api}?*"):
            held[0].fulfill(status=200, content_type="application/json", body='{"id": "late", "name": "late"}') if api != "entity" else held[0].continue_()
        p.pg.wait_for_timeout(300)
        assert p.pg.locator("#gn-over").count() == 1 and p.pg.evaluate("side.hidden"), f"a late {api} page drew over the Genome page"
        p.pg.unroute(f"**/api/{api}?*")


def test_a_second_click_on_the_genome_page_opens_what_the_first_one_picked(page, no_run):
    """A gene, a unit's arrow and a factor's name over it: one click fills the card, the next opens the page, for the factor at
    its own row there. A double click only picks, and Back returns to what was picked, in the same close-up."""
    code, d = cf._get(no_run, "/api/genome")
    assert code == 200, d
    unit = next(u for u in d["units"] if u["tfs"] and u["page"] and d["genes"][u["genes"][0]]["page"])
    tf = d["tfs"][unit["tfs"][0][0]]
    p = page(no_run)
    p.open(f"/#genome&unit={unit['id']}", "#gn-info dl", timeout=FIRST_WAIT_MS)

    def spot(what):
        p.pg.wait_for_function(f"GN.d && document.querySelector('#gn-zoom') && GN.hits.zoom.some((h) => ({what})(h[4]))", timeout=WAIT_MS)
        return p.pg.evaluate(f"""(() => {{ const b = document.querySelector('#gn-zoom').getBoundingClientRect(), h = GN.hits.zoom.find((h) => ({what})(h[4]));
            return [b.left + (Math.max(h[0], 0) + Math.min(h[2], b.width)) / 2, b.top + (h[1] * .3 + h[3] * .7)]; }})()""")
    here = lambda: p.pg.evaluate("[location.hash, GN.c, GN.w]")                                # noqa: E731
    name, arrow, gene = f"(o) => o.unit && o.unit.id === '{unit['id']}'", f"(o) => o.tfs && o.id === '{unit['id']}'", f"(o) => o.symbol && o.id === '{d['genes'][unit['genes'][0]]['id']}'"
    for what, opens in ((gene, d["genes"][unit["genes"][0]]["page"]), (arrow, unit["page"]), (name, unit["page"])):
        p.pg.evaluate("gnSet(GN.d.genes.find((g) => g.units.length && !GN.hits.zoom.some((h) => h[4] === g)))")           # something else first
        x, y = spot(what)
        p.pg.mouse.dblclick(x, y)
        p.pg.wait_for_timeout(500)
        was = here()
        assert was[0].startswith("#genome"), "a double click left the page"
        p.pg.mouse.move(x + 1, y)
        assert "Click to open" in p.text("#pl-tip")
        if what is name:
            assert tf["name"] in p.text("#gn-info .gnreg")
        p.pg.mouse.click(x, y)
        p.pg.wait_for_function("(id) => hashParams().get('id') === id", arg=opens, timeout=WAIT_MS)
        if what is name:
            p.pg.wait_for_selector(f"#content [data-at='tf_effects:{tf['id']}'].athere", timeout=FIRST_WAIT_MS)
        p.pg.go_back()
        p.pg.wait_for_function("/^#genome/.test(location.hash) && !!document.querySelector('#gn-info dl')", timeout=WAIT_MS)
        assert here() == was
    assert p.pg.locator(f"#gn-info a.gneff[href*='{tf['id']}']").count() == 1


def test_a_unit_on_the_genome_page_opens_its_genes_in_the_cell_player(page, with_run, no_run):
    """With a run open, a unit's genes are followed as a gene is, three at most; with none there is nothing to follow."""
    code, d = cf._get(with_run, f"/api/genome?run={RUN}")
    assert code == 200, d
    unit = next(u for u in d["units"] if u["genes"] and d["genes"][u["genes"][0]]["kind"] == "mRNA" and d["genes"][u["genes"][0]]["follow"])
    want = d["genes"][unit["genes"][0]]["follow"]
    p = page(with_run)
    p.open(f"/?run={RUN}#genome&unit={unit['id']}", "#gn-info a[href^='#player/']", timeout=FIRST_WAIT_MS)
    # a longer unit, whichever model this is: the first three transcribed, and each on its own
    got = p.pg.evaluate("""(() => { const all = GN.d.genes.filter((g) => g.follow && g.start != null).slice(0, 5).sort((a, b) => a.start - b.start), e = document.createElement('div');
        const at = (forward) => { e.innerHTML = gnUnitCard({...GN.unit, genes: all.map((g) => GN.d.genes.indexOf(g)), forward}); return [...e.querySelectorAll("a[href^='#player/']")].map((a) => a.getAttribute('href').slice(8).split(',').map(decodeURIComponent)); };
        return {ids: all.map((g) => g.follow), forward: at(true), reverse: at(false)}; })()""")
    ids = got["ids"]
    assert got["forward"][0] == ids[:3] and got["reverse"][0] == ids[::-1][:3] and sorted(map(str, got["forward"][1:])) == sorted(str([i]) for i in ids)
    p.pg.click("#gn-info a[href^='#player/']")
    p.pg.wait_for_function("(id) => PLAYER.followIds.includes(id) && PLAYER.focuses.length && PLAYER.focuses.every((f) => f && !f.error)", arg=want, timeout=FIRST_WAIT_MS)
    p = page(no_run)
    p.open(f"/#genome&unit={unit['id']}", "#gn-info dl", timeout=FIRST_WAIT_MS)
    assert p.pg.locator("#gn-info a[href^='#player/']").count() == 0


def test_the_genome_page_colours_genes_by_mrna_and_by_the_difference_between_two_runs(page, with_run):
    """With a run open its genes can take the colour of their mRNA; with another beside it, of either run or of the difference.
    What was not counted has no colour, and a ratio of next to nothing is not drawn as a change."""
    code, d = cf._get(with_run, f"/api/genome-values?run={RUN}")
    assert code == 200 and d.get("mrna"), d
    p = page(with_run)
    p.open(f"/?run={RUN}#genome", "#gn-by", timeout=FIRST_WAIT_MS)
    assert p.pg.evaluate("GN.by") == "kind"
    p.pg.select_option("#gn-by", "mrna")
    p.pg.wait_for_function("GN.by === 'mrna' && GN.hits.zoom.length", timeout=FIRST_WAIT_MS)
    assert "by=mrna" in p.pg.evaluate("location.hash") and p.pg.evaluate("Object.keys(GN.vals[GN.run].mrna).length") == len(d["mrna"])
    p.pg.reload()
    p.pg.wait_for_function("GN.d && GN.by === 'mrna' && GN.hits.zoom.length", timeout=FIRST_WAIT_MS)
    # a second run beside it, whichever runs there are: five genes with known values
    got = p.pg.evaluate("""(() => { const g = GN.d.genes.filter((g) => g.simulated).slice(0, 6), v = (xs) => ({mrna: Object.fromEntries(xs.map((x, i) => [g[i].id, x]).filter((x) => x[1] != null))});
        GN.cmp = 'other'; GN.side = 'diff'; GN.vals = {[GN.run]: v([1, 8, .01, 0, 2, null]), other: v([4, 8, .09, 3, null, 1])};
        const low = gnLow(); return g.map((x) => { const p = gnPair(x), c = gnPaint(x); return [p.lr === Infinity ? 'inf' : p.lr, p.few, c == null ? null : c === low ? 'low' : c === gnShift(9) ? 'more' : 'other', gnTimes(p)]; }); })()""")
    assert [x[:3] for x in got] == [[2, False, "more"], [0, False, "low"], [got[2][0], True, "low"], ["inf", False, "more"], [None, False, None], [None, False, None]], got
    assert got[0][3].startswith("4× higher in") and "under 0.1 in both" in got[2][3] and got[3][3].startswith("only in") and got[4][3] == "", got


def test_genes_that_share_a_unit_are_grouped_on_the_genome_page(page, no_run):
    """Genes joined by the units they share, one through another, are one group with the stretch those units cover; a gene
    alone is none; and a group across the genome's first base is whole."""
    p = page(no_run)
    p.open("/#genome", "#gn-over", timeout=FIRST_WAIT_MS)
    got = p.pg.evaluate("""(() => { const u = (genes, from, to, forward) => ({genes, from, to, forward});
        return gnGroups({length: 100, units: [u([0, 1], 10, 20, true), u([5], 60, 65, false), u([2, 3], 26, 40, true), u([1, 2], 15, 30, true),
                                              u([7, 8], 95, 104, false), u([6, 7], 2, 9, false), u([], 50, 51, true)]})
          .map((g) => [g.genes.sort((a, b) => a - b), g.from, g.to, g.forward, g.units.length]); })()""")
    assert sorted(got) == [[[0, 1, 2, 3], 10, 40, True, 3], [[6, 7, 8], 95, 109, False, 2]]


def test_a_molecule_named_on_a_process_card_opens_its_page_and_back_returns_to_the_time_step(page, with_run):
    """One the Explorer has a page for is a link; one it has none for is written as it is."""
    p = page(with_run)
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=1&run={RUN}")
    assert code == 200 and cat["rows"], cat
    pid = cat["rows"][0]["id"]
    p.open(f"/?run={RUN}#player", "#pl-follow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("PLAYER.meta && plFrameReady(PLAYER.i)", timeout=WAIT_MS)
    assert p.pg.evaluate("plMol({id: 'x', name: 'x', has_page: false}, 'a <b>')") == "a &lt;b&gt;"
    p.pg.evaluate("""(id) => { plSeek(3); const d = document.createElement("p"); d.id = "t-mol";
        d.innerHTML = plMol({id, name: "its name", has_page: true}, "short"); document.querySelector(".plright").prepend(d); }""", pid)
    assert p.pg.get_attribute("#t-mol a.plink", "title") == f"its name ({pid}): open its page"
    p.pg.click("#t-mol a.plink")
    p.pg.wait_for_function("(id) => new URLSearchParams(location.hash.slice(1)).get('id') === id && !document.querySelector('#pl-follow')", arg=pid, timeout=WAIT_MS)
    p.pg.go_back()
    p.pg.wait_for_selector("#pl-follow", timeout=WAIT_MS)
    assert p.pg.evaluate("PLAYER.i") == 3


def test_metabolism_is_in_the_process_order_where_it_makes_and_uses_a_molecule_without_changing_its_count(page, with_run):
    p = page(with_run)
    p.open(f"/?run={RUN}#browse=proteins", ".btab", timeout=FIRST_WAIT_MS)
    draw = """(over) => { let box = document.getElementById("c-order");
      if (!box) { box = document.createElement("div"); box.id = "c-order"; document.body.append(box); }
      runState.entity = {name: "x", compartments: []};
      const m = {writer: 2, reactions: [{made: 30, used: 0}, {made: 10, used: 25}], others: {made: 0, used: 15}, exchange: null, remainder: null, ...over.m};
      drawFlow(box, {n_ticks: 10, ticks_with_this_order: 10, steps: [{writer: 1, label: "one", path: "a/one", kind: "process"}, {writer: 2, label: "two", path: "a/two", kind: "process"}]},
        {species: "X[c]", initial: 0, final: 0, writers: over.writers || [], partition: [], metabolism: over.none ? null : m});
      return [box.innerText, box.querySelectorAll("line[stroke-dasharray]").length]; }"""
    text, dashed = p.pg.evaluate(draw, {})
    assert "two" in text and "+4.0" in text and "−4.0" in text and "no change in count" in text and dashed == 3        # both arrows, and the key's
    text, _ = p.pg.evaluate(draw, {"m": {"exchange": {"taken_up": 60, "released": 0}}})
    assert "+10" in text                                               # what came in from the medium counts too
    for over in ({"none": True}, {"m": {"reactions": [], "others": {"made": 0, "used": 0}}}, {"m": {"writer": None}}, {"m": {"error": "x"}}):
        text, dashed = p.pg.evaluate(draw, over)
        assert "No process changed this molecule's count or requested it" in text and dashed == 0, over
    text, dashed = p.pg.evaluate(draw, {"writers": [{"writer": 2, "made": 20, "used": 0}]})
    assert "no change in count" not in text and dashed == 0            # it did change the count: its usual arrow
    # its card is beside the process order's, or as wide as the page where there is none (a run opened from its lineage)
    wide = """(alone) => { const d = document.createElement("div"); d.innerHTML = passThroughPanel({initial: 0, time: [0, 9], metabolism:
      {writer: 2, n_reactions: 1, reactions: [{reaction: "r", made: 4, used: 4, net: 0}], others: {n: 0, made: 0, used: 0}, exchange: null, remainder: null}}, alone);
      return d.querySelector("section").classList.contains("span-2"); }"""
    assert [p.pg.evaluate(wide, x) for x in (False, True)] == [False, True]


def test_one_box_follows_a_process_or_molecules_and_each_replaces_the_other(page, with_run):
    """One box finds everything that can be followed. What is picked is what is named in the bar: a molecule takes a process's
    place and a process the molecules', also when a page is opened on a molecule with a process remembered."""
    p = page(with_run)
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    pid = next((r["id"] for r in cat["rows"] if r.get("end")), None)
    if not pid:
        pytest.skip("the run recorded no protein copies")
    p.open(f"/?run={RUN}#player", "#pl-follow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("PLAYER.meta && plFrameReady(PLAYER.i)", timeout=WAIT_MS)
    # two processes by name, whichever model this is: the box needs their names only
    p.pg.evaluate("() => { PLAYER.meta.processes = [{key: 'test-a', label: 'Alpha making'}, {key: 'test-b', label: 'Beta binding'}]; plRender(); }")
    state = lambda: p.pg.evaluate("({ids: PLAYER.followIds, proc: plProcKey(), chips: document.querySelectorAll('.plfollow .plchip').length, hash: location.hash})")
    box, options = p.pg.locator("#pl-follow"), p.pg.locator("#pl-followres [role=option]")
    assert p.pg.locator(".plfollow select").count() == 0, "a second control to follow with"
    box.click()
    assert options.all_inner_texts() == ["Alpha making", "Beta binding"]
    p.pg.keyboard.press("Enter")
    assert state()["proc"] is None, "Enter picked a process nobody pointed at"
    box.fill("beta")
    p.pg.keyboard.press("Enter")
    p.pg.wait_for_function("plProcKey() === 'test-b'", timeout=WAIT_MS)
    assert (state()["ids"], state()["chips"]) == ([], 1)
    box.fill(pid)
    mine = p.pg.locator(f'#pl-followres [data-id="{pid}"]')
    mine.wait_for(timeout=WAIT_MS)
    assert "instead of Beta binding" in p.text("#pl-followres")
    mine.click()
    p.pg.wait_for_function("PLAYER.focuses.length === 1 && document.querySelector('.plfollow [data-unf]')", timeout=WAIT_MS)
    s = state()
    assert (s["ids"], s["proc"], s["chips"]) == ([pid], None, 1), s
    box.click()
    options.first.click()
    p.pg.wait_for_function("plProcKey() === 'test-a' && document.querySelector('.plfollow [data-unproc]')", timeout=WAIT_MS)
    s = state()
    assert (s["ids"], s["chips"], s["hash"]) == ([], 1, "#player"), s
    # a molecule still being read when a process is picked does not come back
    p.pg.evaluate("async (id) => { PLAYER.focusCache.clear(); const a = plFollow(id), b = plProcChoose('test-b'); await Promise.all([a, b]); }", pid)
    s = state()
    assert (s["ids"], s["proc"], s["chips"], p.pg.evaluate("PLAYER.focuses.length")) == ([], "test-b", 1, 0), s
    p.pg.evaluate("(id) => { location.hash = `#player/${encodeURIComponent(id)}`; }", pid)
    p.pg.wait_for_function("PLAYER.followIds.length === 1 && PLAYER.focuses.length === 1", timeout=WAIT_MS)
    assert p.pg.evaluate("[PL_PROC.key, localStorage.getItem('pl.process')]") == [None, None]


def test_a_reaction_followed_marks_its_proteins_genes_on_the_chromosome(page, with_run):
    """A reaction picked in a process (here one made up of the run's own proteins, so that any model can stand in): the
    genes of its proteins are marked as when each is followed itself, each in the colour the card gives it; a protein
    without a gene is said in the key, a small molecule is not. The lines under the drawings are whole at any width."""
    p = page(with_run)
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    genes = {}
    for row in cat["rows"]:
        if row.get("end") is None:
            continue
        code, F = cf._get(with_run, f"/api/player-focus?run={RUN}&id={urllib.parse.quote(row['id'])}")
        if code == 200 and F.get("units"):
            genes[row["id"]] = {(u["index"], u["coordinate"], u["gene"]) for u in F["units"]}
        if len(genes) == 2:
            break
    if len(genes) < 2:
        pytest.skip("the run has no two proteins with a gene to follow")
    p.open(f"/?run={RUN}#player", "#pl-follow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("PLAYER.meta && plFrameReady(PLAYER.i)", timeout=WAIT_MS)
    n = p.pg.evaluate("PLAYER.meta.time.length")
    part = lambda pid, name, k, **kw: {"id": pid, "species": pid, "name": name, "short": name, "coeff": 1, "role": "used",
                                       "count": [k] * n, "small": False, **kw}
    first, second = genes
    # the fewest is named first on the card, so has its first colour
    parts = [part(first, "Many", 9), part(second, "Few", 3), part("no-such-id", "Lone", 6), part("tiny", "Tiny", 1e6, small=True),
             part("whole", "Whole", 2, role="made")]

    def answer(route):
        q = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query)
        head = {"key": "test", "label": "Testing", "picture": "assembly"}
        body = {**head, "id": "r", "parts": parts, "events": [0] * n, "rest": None, "rest_of": [], "others": [], "check": None, "counted": True} \
            if "id" in q else {**head, "ticks": n, "ticks_recorded": n, "reactions": [{"id": "r", "made": "Whole", "of": "", "formed": 0}]}
        route.fulfill(status=200, content_type="application/json", body=json.dumps(body))

    def no_gene(route):
        route.fulfill(status=200, content_type="application/json", body=json.dumps({"error": "Lone is not a gene product"}))
    p.pg.route("**/api/player-process?*", answer)
    p.pg.route("**/api/player-focus?*id=no-such-id*", no_gene)
    p.pg.evaluate("() => { PLAYER.meta.processes = [{key: 'test', label: 'Testing', picture: 'assembly'}]; return plProcChoose('test'); }")
    p.pg.wait_for_function("plProcLens() && plProcLens().genes", timeout=WAIT_MS)
    got = p.pg.evaluate("plPartsFx(plProcLens()).map((X) => [X.F.name, X.colorVar, X.spans.flatMap((s) => s.genes.map((g) => [s.index, s.prom, g]))])")
    assert {name: {tuple(x) for x in at} for name, _, at in got} == {"Many": genes[first], "Few": genes[second]}
    named = p.pg.evaluate("(() => { const D = plProcLens(), u = D.parts.filter((x) => x.role === 'used'); return Object.fromEntries(plLensFixed(D).named.map((k, q) => [u[k].name, `--s${q + 1}`])); })()")
    assert {name: col for name, col, _ in got} == {k: v for k, v in named.items() if k in ("Many", "Few")}
    if p.pg.locator("#pl-chrom").count():
        p.pg.evaluate("plDrawChrom()")
        key = p.text("#pl-chleg")
        assert "Lone: no gene to mark" in key and "Tiny" not in key, key
        assert all(g in key for at in genes.values() for _, _, g in at), key
    # hovering over a gene says its own place; over the origin or the terminus, its ends where the model gives them, else its
    # place, else only what it is. Both are marked on every copy, in the chromosome and in the cell
    said = p.pg.evaluate("(() => { const G = PL_PROC.data.genes.filter((g) => g.F.units), g = {origin: 500, length: 9000, before: -1, sites: {origin: {at: 500, from: 480, to: 520}, terminus: {at: 77}}}, was = PLAYER.meta.genome;"
                         " PLAYER.meta.genome = g; const own = plPartsFx(plProcLens()).flatMap((X) => X.spans.map((sp) => plGenesSay(sp))), of = G.flatMap((x) => x.F.units.map((u) => u.gene_at && plGenomeSpan(u.gene_at.start, u.gene_at.forward, u.gene_at.length).map(fmt)));"
                         " const ends = [plEndSay('origin'), plEndSay('terminus')]; PLAYER.meta.genome = null; const bare = plEndSay('origin'); PLAYER.meta.genome = was; return {own: own.join(' '), of, ends, bare}; })()")
    assert "480 → 520 bp (41 bp long)" in said["ends"][0] and "genome position 77 bp" in said["ends"][1], said["ends"]
    assert "genome position" not in said["bare"], said["bare"]
    for at in filter(None, said["of"]):
        assert " → ".join(at) in said["own"], (at, said["own"])
    marked = p.pg.evaluate("['pl-chrom', 'pl-cellcv'].map((k) => (PL_HITS[k] || []).filter((h) => h[3].startsWith(plEndSay('origin')) && /chromosome copy index/.test(h[3])).length)")
    copies = p.pg.evaluate("PLAYER.spotsAt ? PLAYER.spotsAt(0).filter((q) => q.d != null).length : 0")
    assert marked[0] == copies and marked[1] in (0, copies), (marked, copies)
    # in the slice, the reaction's genes are ringed on the DNA, and the caption says which places are the model's
    ringed = p.pg.evaluate("(() => { const r = plCellDraw(null).ringed; plCell(); return {r, own: plPartsFx(plProcLens()).flatMap((X) => X.spans.flatMap((s) => s.genes)), said: (PL_HITS['pl-cellcv'] || []).map((h) => h[3]).filter((t) => /<br>encodes /.test(t)).join(' '), note: document.querySelector('.plcell .plnote').textContent}; })()")
    assert ("Genes: at their place" in ringed["note"]) == ringed["r"], ringed["note"]
    if ringed["r"]:
        assert all(f"<b>{g}</b>" in ringed["said"] for g in ringed["own"]), ringed
    for w in (0.15, 0.6):
        p.pg.evaluate("(w) => { PL_LAYOUT.w = w; if ($('#pl-chrom')) plDrawChrom(); plCell(); }", w)
        assert p.pg.evaluate("[...document.querySelectorAll('.plcap1, #pl-chscale')].every((e) => e.scrollWidth <= e.clientWidth + 1 && getComputedStyle(e).position === 'static')"), \
            f"a line under a drawing is cut off or over it with the divider at {w}"


@pytest.mark.parametrize("kind", ["proteins", "complexes", "rnas"])
def test_the_cell_player_follows_a_recorded_protein_or_complex(page, with_run, kind):
    """Following a protein (or a complex, through its subunits, or an RNA a gene makes) the run recorded: the player shows its gene-to-
    protein steps (the cell drawn, its charts over the run), or says in words why the model cannot be followed so;
    never a blank or an error on the page."""
    p = page(with_run)
    if kind == "rnas":
        # an RNA a gene makes (not an mRNA): the first one on a transcription unit of the model's list
        code, cat = cf._get(with_run, f"/api/catalog?kind=tus&size=400&run={RUN}")
        assert code == 200, cat
        recorded = []
        for row in cat.get("rows") or []:
            code, ex = cf._get(with_run, f"/api/expression?id={urllib.parse.quote(row['id'])}&run={RUN}")
            recorded = [c["id"] for c in (ex.get("cistrons") or []) if code == 200 and not c.get("is_mRNA")]
            if recorded:
                break
        if not recorded:
            pytest.skip("no transcription unit in the list carries an RNA gene that is not an mRNA")
    else:
        code, cat = cf._get(with_run, f"/api/catalog?kind={kind}&size=100000&run={RUN}")
        assert code == 200, cat
        recorded = [r["id"] for r in cat.get("rows") or [] if r.get("end") is not None]
    if not recorded and kind == "complexes":
        pytest.skip("the run recorded no complex the list can show")
    assert recorded, f"the run recorded no {kind} the list can show"
    pid = recorded[0]
    p.open(f"/?run={RUN}#player/{urllib.parse.quote(pid)}", ".plfollow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("typeof PLAYER !== 'undefined' && PLAYER.focus && PLAYER.focus.id", timeout=WAIT_MS)
    focus = p.pg.evaluate("PLAYER.focus")
    if focus.get("error"):
        assert p.text(".plfollow .gerr"), f"{pid}: following failed and the page did not say why"
        return
    if not focus.get("steps"):
        # a run that recorded none of its steps: the page says so where its charts would be
        p.wait("#pl-strip .plnone")
        return
    p.wait("#pl-strip svg")
    assert p.pg.locator("#pl-strip svg").count() == len(p.pg.evaluate(
        "(() => { const FX = plFocus(); return plFocusPanelDefs(FX).filter((x) => x.keys.some((k) => FX.step[k])); })()")), \
        f"{pid}: a recorded step has no chart"
    p.pg.evaluate("plSeek(Math.floor(PLAYER.meta.time.length / 2))")
    p.pg.wait_for_timeout(1500)
    assert p.pg.locator("#pl-cellcv").count() == 1, "the cell is not drawn"
    assert p.text("#pl-cellcounts"), f"{pid}: the cell's numbers are empty"
    assert p.pg.locator("#pl-cellleg").text_content().strip(), f"{pid}: the cell's key is empty"


def test_the_cell_player_follows_several_side_by_side(page, with_run):
    """Following two proteins the run recorded at once: a chip each, their charts side by side in the strip (one line
    each), and a tab each below that picks the one shown in detail; never an error on the page."""
    p = page(with_run)
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    recorded = [r["id"] for r in cat.get("rows") or [] if r.get("end") is not None][:2]
    if len(recorded) < 2:
        pytest.skip("the run recorded fewer than two proteins the list can show")
    p.open(f"/?run={RUN}#player/{','.join(urllib.parse.quote(x) for x in recorded)}", ".plfollow", timeout=FIRST_WAIT_MS)
    p.pg.wait_for_function("typeof PLAYER !== 'undefined' && PLAYER.focuses.length === 2", timeout=WAIT_MS)
    assert p.pg.locator(".plfollow .plchip").count() == 2, "not a chip for each one followed"
    if any(f.get("error") or not f.get("steps") for f in p.pg.evaluate("PLAYER.focuses")):
        return                                          # what a model cannot follow is said by the single-follow test
    p.wait("#pl-strip svg")
    lines = p.pg.evaluate("[...document.querySelectorAll('#pl-strip [data-cv]')].map((el) => el.dataset.cv.split(',').length)")
    assert lines and max(lines) == 2, "the strip does not put the two side by side"
    tabs = p.pg.locator("#pl-cellrest [data-tab]")
    assert tabs.count() == 2, "not a tab for each one followed"
    tabs.nth(1).click()
    p.pg.wait_for_function("PLAYER.primary === 1", timeout=WAIT_MS)


def test_a_recorded_molecule_shows_its_run_chart(page, with_run):
    p = page(with_run)
    p.open(f"/?run={RUN}", ".bcard", timeout=FIRST_WAIT_MS)
    # a molecule the run recorded: the first row with the run's counts in a table that has run columns
    code, cat = cf._get(with_run, f"/api/catalog?kind=proteins&size=100000&run={RUN}")
    assert code == 200, cat
    recorded = [r["id"] for r in cat.get("rows") or [] if r.get("end") is not None]
    assert recorded, "the run recorded no protein the list can show"
    p.to(f"#id={urllib.parse.quote(recorded[0])}", "#side h1")
    p.pg.locator("#run svg").first.wait_for(timeout=WAIT_MS)
    assert p.pg.locator("#run svg").count() > 0, f"{recorded[0]}: no run chart"


# --------------------------------------------------------------------------- #
# contributions to a difference: the summary, a molecule's split, the level below a process
# --------------------------------------------------------------------------- #

def _compared(p):
    """The two runs compared in Compare variants, nothing saved."""
    p.open("/#groups", "#g-run", timeout=FIRST_WAIT_MS)
    for i, run in enumerate(("longer", "shorter")):
        p.pg.select_option(f'select[data-add="{i}"]', f"run:{run}")
    p.pg.locator("#g-run").click()
    p.wait("#g-csm .csmrow", FIRST_WAIT_MS)


#: a drawn split's numbers: each part's, "... smaller" included, and the difference's; and the two values it is between
_SPLIT = """(el) => { const num = (s) => { const t = s.replace(/[, ]/g, '').replace('\u2212', '-').replace('+', '');
    return t.includes('\u2248') ? 0 : parseFloat(t) * (/M$/.test(t) ? 1e6 : 1); };
  const rows = [...el.querySelectorAll('.ctrrow')].map((r) => [r.classList.contains('ctrtot'), num(r.lastElementChild.innerText)]);
  return {parts: rows.filter((r) => !r[0]).map((r) => r[1]), difference: rows.find((r) => r[0])[1],
          ends: [...el.querySelectorAll('.ctrsum b')].map((b) => num(b.innerText))}; }"""


def _adds_up(split):
    """What is shown adds up, within the rounding of the numbers shown (three figures each)."""
    size = max(map(abs, split["parts"] + split["ends"] + [split["difference"]]))
    off = 0.01 * size * (len(split["parts"]) + 1)
    assert split["parts"] and size > 0, split
    assert abs(sum(split["parts"]) - split["difference"]) <= off, split
    assert abs(split["ends"][1] - split["ends"][0] - split["difference"]) <= off, split


def test_the_largest_contributions_count_the_changed_molecules_and_filter_to_them(page, two_runs):
    p = page(two_runs)
    _compared(p)
    rows = p.pg.eval_on_selector_all("#g-csm .csmrow", "els => els.map((b) => [b.title, b.dataset.by])")
    sizes = [sum(int(x.replace(",", "")) for x in re.match(r"([\d,]+) increased, ([\d,]+) decreased", t).groups()) for t, _ in rows]
    heads = [int(x.replace(",", "")) for x in re.findall(r"([\d,]+) changed", p.text("#g-csm"))]
    assert all(sizes) and sum(sizes) == sum(heads), (sizes, heads)          # each changed molecule under one part
    everything = p.text("#gf-count")
    for k in sorted({0, len(rows) - 1}):
        p.pg.locator("#g-csm .csmrow").nth(k).click()
        shown = re.match(r"([\d,]+) of", p.text("#gf-count"))
        assert shown and int(shown[1].replace(",", "")) == sizes[k], (rows[k], p.text("#gf-count"))
        assert p.pg.locator("#g-csm .csmrow[aria-pressed=true]").count() == 1
        p.pg.locator("#g-csm .csmrow").nth(k).click()                       # again: every molecule
        assert p.text("#gf-count") == everything


def test_a_molecules_contributions_add_up_in_compare_variants_and_in_compare_with(page, two_runs):
    p = page(two_runs)
    _compared(p)
    p.pg.locator("#g-csm .csmrow").first.click()
    p.pg.locator(".gtable tr[data-i] td:last-child").first.click()
    p.wait("#g-selctr .ctrrow.ctrtot")
    card = p.pg.eval_on_selector("#g-selctr", _SPLIT)
    _adds_up(card)
    where = p.pg.locator("#g-selp .gselh a").get_attribute("href")
    # the same two runs in Compare with: on the molecule's own page
    p.open(f"/?run=longer&compare=shorter{where}", "#contrib-panel .ctrrow.ctrtot", timeout=FIRST_WAIT_MS)
    assert "Not tested: one run on each side" in p.text("#contrib-panel .ctrnt")              # one run each: said
    for el in p.pg.locator("#contrib-panel .ctr").element_handles():
        if el.query_selector(".ctrtot"):
            _adds_up(el.evaluate(_SPLIT))


_WHAT = {"from": "ref", "to": "other", "species": "x", "process": "p"}


def _expression(**other):
    x = {"copies": 2.0, "initiations": 40.0, "minutes": 2.0, "mrna": 5.0, "made": 600.0, "share": 300.0}
    return steps.compare_chain([x], [x | other])


#: each answer the level below can give, made by the server's own code where it computes one, and what must be shown
BELOW = {
    "steps": (lambda: {"kind": "expression", **_expression(copies=4.0, made=300.0, share=90.0), "upstream": {
        "initiation": [{"key": "t", "label": "A factor bound per promoter", "unit": "", "id": "T0", "from": 0.25, "to": 0.5}]}},
        ["gene copies", "initiations per gene copy", "weight of each copy", "A factor bound per promoter", "all steps, multiplied", "\u00d70.300"]),
    "few initiations": (lambda: {"kind": "expression", **_expression(initiations=5.0)}, ["Only 5 initiations", "mostly chance"]),
    "nothing to divide by": (lambda: {"kind": "expression", **_expression(initiations=0.0)},
                             ["proteins made", "No initiation in other", "no rates to compare"]),
    "subunits": (lambda: {"kind": "subunits", "rna": False, "itself": {"from": 9.9, "to": 4.0}, "rows": [
        {"id": "A", "name": "subunit A", "n": 2.0, "from": 10.0, "to": 20.0, "limits_from": True},
        {"id": "B", "name": "subunit B", "n": 1.0, "from": 50.0, "to": 12.0}]},
        ["complexes present", "subunit A", "subunit B", "used up: it limits the complex"]),
    "reactions": (lambda: {"kind": "reactions", "target": {"from": 1.0, "to": 2.0, "unit": "mM"}, "rows": [
        {"key": f"r{i}", "from": 10.0 + i, "to": 30.0 - i} for i in range(9)] + [{"key": "exchange", "from": 0.0, "to": 3.0}]},
        ["Target concentration held by the model", "\u00d72.00", "2 more", "Net made (+) or used"]),
    "a reason": (lambda: {"kind": "expression", "why": "the steps were not recorded in every replicate"},
                 ["Not split further: the steps were not recorded in every replicate."]),
    "none": (lambda: {"none": True}, ["No steps recorded."]),
    "an error": (lambda: {"error": "it went wrong"}, ["it went wrong"]),
}


def test_each_answer_the_level_below_a_process_can_give_is_drawn(page, two_runs):
    """A short run of one model has not every level below a process, so the page is given each answer the server has."""
    p = page(two_runs)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    for name, (answer, shown) in BELOW.items():
        html = p.pg.evaluate("(d) => ctrBelow(d, 'cell')", _WHAT | answer())
        text = p.pg.evaluate("(h) => { const x = document.createElement('div'); x.innerHTML = h; return x.innerText; }", html)
        assert all(s in text for s in shown), f"{name}: {text!r}"
        assert not re.search(r"undefined|NaN|Infinity|\[object", html), f"{name}: {html}"


def test_the_replicate_plot_shows_every_variants_name_in_full(page, two_runs):
    p = page(two_runs)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    names = ["wild type", "a variant with a long name", "succinate", "x"]
    for room in (None, 298):                            # a whole panel's width, and the selected molecule's card
        svg = p.pg.evaluate("""([names, room]) => { const x = document.createElement("div"); document.body.prepend(x);
          x.innerHTML = gStrip({molecule: "M", contrasts: [], groups: names.map((n, j) => ({name: n, mean: 10 + j, samples: [{label: "s", value: 10 + j}]}))}, "counts", room);
          const t = [...x.querySelectorAll("svg text")].map((e) => e.textContent); x.remove(); return t; }""", [names, room])
        shown = " ".join(svg).replace(" ", "")
        assert "\u2026" not in shown and all(n.replace(" ", "") in shown for n in names), (room, svg)


def test_a_process_opens_to_the_level_below_and_closes(page, two_runs):
    p = page(two_runs)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    p.pg.evaluate("""(below) => { const x = document.createElement("div"); x.id = "t-ctr"; document.body.prepend(x); window.asked = [];
      const term = (key, value, below) => ({key, label: key, value, below});
      const c = (name, terms) => ({name, differs: true, from: {name: "a", value: 10}, to: {name: "b", value: 25}, difference: 15, terms, notes: []});
      ctrDraw(x, {per: "cell", contrasts: [c("first", [{...term("making", 20, true), dilution: {ratio: 2.07, made: 0.94}}, {...term("using", -5, false), dilution: {ratio: 0.5, made: 0.9}}]), c("second", [term("joining", 15, true), {...term("moves", 2, undefined), parts: [term("on", -900), term("off", 902)]}])]},
        async (process, contrast) => { asked.push([process, contrast]); return below; }); }""", _WHAT | BELOW["steps"][0]())
    assert p.pg.locator("#t-ctr .ctrtog").count() == 1                     # only where there is a level below
    toggle, box = p.pg.locator("#t-ctr .ctrtog"), p.pg.locator("#t-ctr .ctrbelow")
    assert p.pg.locator("#t-ctr .ctrdil").all_inner_texts() == ["mostly less dilution (each copy counts \u00d72.07)",
                                                                 "mostly more dilution (each copy counts \u00d70.500)"]
    toggle.click()
    p.wait("#t-ctr .ctrbelow table")
    assert toggle.get_attribute("aria-expanded") == "true"
    toggle.click()
    assert not box.is_visible() and toggle.get_attribute("aria-expanded") == "false"
    toggle.click()
    assert box.is_visible() and p.pg.evaluate("asked") == [["making", "first"]]        # kept, not asked again
    p.pg.locator("#t-ctr select").select_option("1")
    p.pg.locator("#t-ctr .ctrtog").first.click()
    p.wait("#t-ctr .ctrbelow table")
    assert p.pg.evaluate("asked") == [["making", "first"], ["joining", "second"]]
    p.pg.locator("#t-ctr .ctrtog[data-net]").click()                        # a net part: its own parts, nothing asked
    net = p.pg.locator("#t-ctr .ctrbelow").last.inner_text()
    assert "on" in net and "\u2212900" in net and "+902" in net and len(p.pg.evaluate("asked")) == 2


def test_a_cited_split_opens_at_its_contrast_with_its_process_open_and_marked(page, two_runs):
    p = page(two_runs)
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    p.pg.evaluate("""(below) => { const x = document.createElement("div"); x.id = "t-cited"; document.body.prepend(x); window.asked = [];
      const term = (key, value, below) => ({key, label: key, value, below});
      const c = (name, terms) => ({name, differs: true, from: {name: "a", value: 10}, to: {name: "b", value: 25}, difference: 15, terms, notes: []});
      ctrDraw(x, {per: "cell", contrasts: [c("first", [term("making", 20, true), term("using", -5, false)]), c("second", [term("joining", 12, true), term("making", 3, true)])]},
        async (process, contrast) => { asked.push([process, contrast]); return below; }, {contrast: "second", process: "joining"}); }""", _WHAT | BELOW["steps"][0]())
    p.wait("#t-cited .ctrbelow table")
    assert p.pg.locator("#t-cited select").input_value() == "1"            # the contrast cited, not the first
    assert p.pg.evaluate("asked") == [["joining", "second"]]
    assert [x.strip() for x in p.pg.locator("#t-cited .ctrcited").all_inner_texts()][0].startswith("\u25b8joining")
    assert p.pg.locator("#t-cited .ctrcited").count() == 1


def _ask(base, name, **q):
    with urllib.request.urlopen(f"{base}/api/ask/{name}?{urllib.parse.urlencode(q)}", timeout=FIRST_WAIT_MS / 1000) as r:
        return json.load(r)


def _split_adds_up(c):
    size = max(abs(c["difference"]), *(abs(x["contribution"]) for x in c["parts"]))
    assert c["parts"] and c["parts_not_listed"] is None and size > 0, c
    assert abs(sum(x["contribution"] for x in c["parts"]) - c["difference"]) <= 1e-4 * size, c
    assert abs(c["other"]["mean"] - c["reference"]["mean"] - c["difference"]) <= 1e-4 * max(size, abs(c["other"]["mean"])), c


def _chat_says(p, text):
    """The chat panel answering ``text``: the AI is stood in for, the Explorer checks and cites as it does."""
    line = lambda x: json.dumps(x) + "\n"                                  # noqa: E731
    p.pg.route(re.compile(r"/api/ai/status(\?|$)"), lambda r: r.fulfill(json={"standalone": True, "available": True,
               "selected": {"provider": "claude-code", "model": None},
               "providers": [{"id": "claude-code", "name": "Claude Code", "configured": True, "models": []}]}))
    p.pg.route(re.compile(r"/api/chat/turn(\?|$)"), lambda r: r.fulfill(content_type="application/x-ndjson",
               body=line({"type": "text-delta", "text": text}) + line({"type": "done", "messages": []})))
    if not p.pg.locator(".askcompose textarea").count():
        p.pg.locator("#asklink").click()
    p.wait(".askcompose textarea")
    p.pg.locator(".askcompose button:not([disabled])").first.wait_for(timeout=WAIT_MS)
    p.pg.locator(".askcompose textarea").fill("why does it differ?")
    p.pg.locator(".askcompose textarea").press("Enter")
    p.wait(".askgo button")


def test_a_list_says_a_comparison_of_one_run_per_side_was_not_tested(page, two_runs):
    """No "0 significant" and no "significant in" box where nothing was tested; a link that still asks for that filter
    shows the whole list, since there is no box to take the filter off with."""
    p = page(two_runs)
    p.open("/?run=longer#browse=proteins", ".btab tbody tr", timeout=FIRST_WAIT_MS)
    slug = p.pg.evaluate("""async () => (await (await fetch("/api/comparison", {method: "POST", headers: {"Content-Type": "application/json"},
      body: JSON.stringify({save: true, spec: {name: "one a side", groups: [{name: "short", samples: [{run: "shorter"}]}, {name: "long", samples: [{run: "longer"}]}]}})})).json()).slug""")
    try:
        p.open(f"/?run=longer#browse=proteins&comparison={slug}&f=cmpg", ".btab tbody tr", timeout=FIRST_WAIT_MS)
        (said,) = [t for t in p.pg.locator(".fact").all_inner_texts() if "in comparison" in t]
        assert "not tested in comparison" in said and "one replicate per variant" in said and "significant in comparison" not in said
        assert p.pg.locator("[data-f]").count() and not p.pg.locator("[data-f=cmpg]").count()
    finally:
        p.pg.evaluate("""(name) => fetch("/api/comparison-delete", {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify({name})})""", slug)


def test_the_chat_reads_a_difference_split_by_process_and_its_buttons_open_it(page, two_runs):
    """The contributions tool, between two runs and in a saved comparison: its parts add up to the difference it
    states, an answer's numbers are checked against it, and the button under the answer opens the split it cites."""
    p = page(two_runs)
    _compared(p)
    p.pg.locator("#g-csm .csmrow").first.click()
    p.pg.locator(".gtable tr[data-i] td:last-child").first.click()
    p.wait("#g-selctr .ctrrow.ctrtot")
    species = p.text("#g-selp .mono")
    # two runs, as Compare with compares them
    got = _ask(two_runs, "contributions", run="longer", compare_with="shorter", molecule=species)
    (c,) = got["contrasts"]
    _split_adds_up(c)
    assert c["reference"]["variant"] == "shorter" and got["unit"] in ("counts/\u00b5m\u00b3", "counts per cell")
    assert "not its cause" in got["how_to_use"] and "not what made" in got["meaning"]
    ref = got["cite"]["ref"]
    chk = _ask(two_runs, "check_answer", text=f"The difference is {c['difference']} {ref}. It is not 987654.25 {ref}.")
    assert (chk["matched"], chk["mismatches"], chk["ok"]) == (1, 1, False), chk
    # what cannot be answered is refused, with what can
    assert "refused" in _ask(two_runs, "contributions", molecule=species)
    assert _ask(two_runs, "contributions", run="longer", compare_with="longer", molecule=species)["refused"]
    assert _ask(two_runs, "contributions", run="longer", compare_with="shorter", molecule="NOT-A-MOLECULE[c]")["refused"]
    none = _ask(two_runs, "contributions", run="longer", compare_with="shorter", molecule=species, process="not-a-process")
    assert "refused" in none and "not-a-process" in none["refused"]
    # the same two runs as a saved comparison
    slug = p.pg.evaluate("""async () => (await (await fetch("/api/comparison", {method: "POST", headers: {"Content-Type": "application/json"},
      body: JSON.stringify({save: true, spec: {name: "cited by the chat", groups: [{name: "short", samples: [{run: "shorter"}]}, {name: "long", samples: [{run: "longer"}]}]}})})).json()).slug""")
    try:
        saved = _ask(two_runs, "contributions", comparison=slug, molecule=species)
        assert saved["comparison"] == slug and "refused" not in saved, saved
        (k,) = saved["contrasts"]
        _split_adds_up(k)
        assert _ask(two_runs, "contributions", comparison=slug, molecule=species, contrast="no such")["candidates"] == [k["contrast"]]
        one = _ask(two_runs, "groups", comparison=slug, molecule=species)
        text = f"It differs by {c['difference']} {ref}. In the saved comparison by {k['difference']} {saved['cite']['ref']}; see {one['cite']['ref']}."
        # the buttons under an answer: one for each place cited
        p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
        _chat_says(p, text)
        labels = p.pg.locator(".askgo button").all_inner_texts()
        # each under the number its citation has in the text (1, 2, 3 in order of first use)
        assert p.pg.locator(".askgoi .askgon").all_inner_texts() == ["1", "2", "3"]
        assert [len(g.query_selector_all("button")) for g in p.pg.query_selector_all(".askgoi")] == [1, 1, 1]
        assert len(labels) == 3 and labels[0].startswith("Contributions to ") and labels[0].endswith("longer vs shorter"), labels
        assert labels[1].startswith("Contributions to ") and labels[1].endswith(slug) and labels[2].endswith(slug), labels
        p.pg.locator(".askgo button").nth(0).click()                        # the molecule's page, the two runs compared
        p.wait("#contrib-panel .ctrrow.ctrtot", FIRST_WAIT_MS)
        assert "run=longer" in p.pg.url and "compare=shorter" in p.pg.url
        assert p.pg.locator(f'#contrib-panel .ctr[data-species="{species}"] .ctrtot').count() == 1
        assert "Cited: contributions to the difference" in p.text("#runbanner")
        p.pg.locator(".askgo button").nth(1).click()                        # Compare variants, the molecule selected
        p.wait("#g-selctr .ctrrow.ctrtot", FIRST_WAIT_MS)
        assert p.text("#g-selp .mono") == species and urllib.parse.unquote(p.pg.url).endswith(f"#groups={slug}&mol={species}")
        assert species in p.text(".gtable tr.gsel")                         # and its row, on the page it is on
        p.pg.locator("#g-unsel").click()
        p.pg.locator(".askgo button").nth(2).click()                        # the same molecule cited again: selected again
        p.wait("#g-selp .gselh")
        assert p.text("#g-selp .mono") == species
    finally:
        p.pg.evaluate("""(name) => fetch("/api/comparison-delete", {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify({name})})""", slug)


def test_the_chat_reads_a_parameter_and_its_buttons_open_its_page_and_where_it_is_used(page, two_runs):
    """The parameter tool on the model's own scalar parameters: a name gives the value, cited and checked, and the
    processes it reaches; a vague one gives candidates; an unknown one is refused. Under an answer citing it: a button
    for its page and one for each process, which opens at the setting it feeds."""
    p = page(two_runs)
    rows = json.load(urllib.request.urlopen(f"{two_runs}/api/catalog?kind=parameters&sub=scalars", timeout=FIRST_WAIT_MS / 1000))["rows"]
    if not rows:
        pytest.skip("this model has no scalar parameters")
    used = next((r for r in rows if r.get("used")), rows[0])
    got = _ask(two_runs, "parameter", parameter=used["name"])
    assert (got["parameter"], got["value"]) == (f"scalars:{used['id']}", used["value"]), got
    assert [u["path"] for u in got["used_by"]] == [u["path"] for u in used.get("used") or []][:len(got["used_by"])]
    ref = got["cite"]["ref"]
    chk = _ask(two_runs, "check_answer", text=f"It is {used['value']} {ref}. It is not 987654.25 {ref}.")
    assert (chk["matched"], chk["mismatches"]) == (1, 1), chk
    assert "refused" in _ask(two_runs, "parameter", parameter="no such parameter at all")
    assert "refused" in _ask(two_runs, "parameter", parameter="")
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    _chat_says(p, f"It is {used['value']} {ref}.")
    labels = p.pg.locator(".askgo button").all_inner_texts()
    assert labels[0] == f"Parameter {got['name']}" and len(labels) == 1 + min(3, len(got["used_by"])), labels
    p.pg.locator(".askgo button").nth(0).click()
    p.pg.wait_for_function("(h) => decodeURIComponent(location.hash) === h", arg=f"#param=scalars:{used['id']}")
    if got["used_by"]:
        u = got["used_by"][0]
        p.pg.locator(".askgo button").nth(1).click()
        want = f"#id=process:{u['path']}" + (f"&at=settings:{u['settings'][0]}" if u["settings"] else "")
        p.pg.wait_for_function("(h) => decodeURIComponent(location.hash) === h", arg=want)


def test_an_answer_citing_which_processes_changed_a_molecule_opens_each_of_them(page, two_runs):
    """changed_by on a recorded run: under an answer citing it, the button for the molecule's panel, then one for each of
    the (up to three) processes that changed it most, which opens that process's page."""
    p = page(two_runs)
    _compared(p)
    p.pg.locator(".gtable tr[data-i] td:last-child").first.click()
    p.wait("#g-selp .gselh")
    species = p.text("#g-selp .mono").removesuffix("[total]")
    if not species.endswith("]"):
        species += "[c]"
    got = _ask(two_runs, "changed_by", run="longer", molecule=species)
    assert "refused" not in got, got
    top = sorted(got["processes"], key=lambda r: -abs(r["net"]))
    want = [r for r in top if r["net"]][:3]
    assert want and all(r["path"] for r in got["processes"]), got["processes"]
    p.open("/?run=longer", ".bcard", timeout=FIRST_WAIT_MS)
    _chat_says(p, f"It changed by {got['change']} {got['cite']['ref']}.")
    labels = p.pg.locator(".askgo button").all_inner_texts()
    assert p.pg.locator(".askgoi .askgon").all_inner_texts() == ["1"]                  # one citation: its buttons together
    assert labels[0].startswith("Production and consumption of") and labels[1:] == [r["process"] for r in want], labels
    p.pg.locator(".askgo button").nth(1).click()
    p.pg.wait_for_function("(h) => decodeURIComponent(location.hash) === h", arg=f"#id=process:{want[0]['path']}")


def test_the_chat_says_when_two_runs_are_compared_and_the_page_is_redrawn_beside_it(page, two_runs):
    """The panel names both runs, tells the chat's tools both and which of them the page draws, and follows when the
    comparison stops. What the page draws to fit is drawn again at the width the panel leaves it, and when it closes."""
    p = page(two_runs)
    p.pg.route(re.compile(r"/api/ai/status(\?|$)"), lambda r: r.fulfill(json={"standalone": True, "available": True,
               "selected": {"provider": "claude-code", "model": None},
               "providers": [{"id": "claude-code", "name": "Claude Code", "configured": True, "models": []}]}))
    p.open("/?run=longer&compare=shorter&side=diff#genome", "#gn-info", timeout=FIRST_WAIT_MS)
    fits = "() => { const c = document.querySelector('#gn-zoom'); return Math.abs(c.width / devicePixelRatio - c.getBoundingClientRect().width) < 2; }"
    p.pg.wait_for_function(fits, timeout=WAIT_MS)
    wide = p.pg.evaluate("document.querySelector('#gn-zoom').getBoundingClientRect().width")
    p.pg.locator("#asklink").click()
    p.wait(".askex button")
    assert p.pg.evaluate("document.querySelector('#gn-zoom').getBoundingClientRect().width") < wide
    p.pg.wait_for_function(fits, timeout=WAIT_MS)
    assert p.text(".askctx") == "Asking about longer compared with shorter"
    assert p.text(".askhello b").startswith("Hello") and "on the Genome page, comparing longer with shorter" in p.text(".askhello span")
    assert "two runs" in p.text(".askex")
    p.pg.evaluate("gnSet(GN.d.genes.find((g) => g.simulated && g.units.length))")          # something picked: its own question
    symbol = p.pg.evaluate("GN.sel.symbol")
    p.pg.wait_for_function("(s) => document.querySelector('.askex').textContent.includes(`What regulates ${s}?`)", arg=symbol, timeout=WAIT_MS)
    assert f"with {symbol} selected" in p.text(".askhello span") and p.pg.locator(".askex button").count() == 3
    assert "Claude Code" in p.text(".askbar") and not p.pg.locator(".askai").count()       # one AI: named, no menu
    want = {"run": "longer", "compare_with": "shorter", "showing": "difference"}
    for _ in range(40):                                     # the page says what it shows a moment after it changes
        f = cf._get(two_runs, "/api/ask/focus")[1]["focus"] or {}
        if {k: f.get(k) for k in want} == want:
            break
        p.pg.wait_for_timeout(250)
    assert {k: f.get(k) for k in want} == want, f
    sent = []                                               # and every question says so, one that needs no look at the page too
    p.pg.route(re.compile(r"/api/chat/turn(\?|$)"), lambda r: (sent.append(r.request.post_data_json["prompt"]), r.fulfill(
        content_type="application/x-ndjson", body=json.dumps({"type": "done", "messages": []}) + "\n")))
    p.pg.locator(".askcompose textarea").fill("Hello")
    p.pg.locator(".askcompose textarea").press("Enter")
    p.pg.wait_for_function("document.querySelector('.askmsg.bot .txt:not(.live)') && !document.querySelector('.asksend').disabled", timeout=WAIT_MS)
    assert "run longer compared with run shorter (the page draws the difference between them)" in sent[0], sent[0]
    p.pg.locator(".askdock .new").click()
    p.pg.evaluate("runState.compare = null")
    p.pg.wait_for_function("document.querySelector('.askctx').textContent === 'Asking about longer'", timeout=WAIT_MS)
    assert "run longer is open" in p.text(".askhello span") and "two runs" not in p.text(".askempty")
    p.pg.locator("#asklink").click()
    p.pg.wait_for_function(fits, timeout=WAIT_MS)


def test_the_chat_offers_the_models_and_says_which_one_answered(page, two_runs):
    """The menu starts on the default and sends what is picked; under an answer, the model reported with it, kept when
    the panel is opened again. An answer that comes with no model says none."""
    p = page(two_runs)
    p.pg.route(re.compile(r"/api/ai/status(\?|$)"), lambda r: r.fulfill(json={"standalone": True, "available": True,
               "selected": {"provider": "claude-code", "model": None},
               "providers": [{"id": "claude-code", "name": "Claude Code", "configured": True, "models": ["first", "second"], "default": True}]}))
    asked, reports = [], ["claude-family-7-3", None]

    def turn(r):
        asked.append(r.request.post_data_json)
        frames = {"type": "text-delta", "text": "It is so."}, {"type": "done", "messages": [], "model": reports[len(asked) - 1]}
        r.fulfill(content_type="application/x-ndjson", body="".join(json.dumps(f) + "\n" for f in frames))
    p.pg.route(re.compile(r"/api/chat/turn(\?|$)"), turn)

    def ask(n):
        p.pg.locator(".askcompose textarea").fill("what is this?")
        p.pg.locator(".askcompose textarea").press("Enter")
        p.pg.wait_for_function(f"document.querySelectorAll('.askmsg.bot .txt:not(.live)').length === {n} && !document.querySelector('.asksend').disabled", timeout=WAIT_MS)
    p.open("/?run=longer", ".bcard", timeout=FIRST_WAIT_MS)
    p.pg.locator("#asklink").click()
    p.wait(".askex button")
    assert p.pg.locator(".askai option").all_inner_texts() == ["Claude Code · Default", "Claude Code · First", "Claude Code · Second"]
    ask(1)
    assert asked[0]["model"] is None and p.text(".askby") == "Answered by Claude Family 7.3" and p.pg.locator(".askby").get_attribute("title") == "claude-family-7-3"
    p.pg.locator(".askai").select_option(label="Claude Code · Second")
    ask(2)
    assert asked[1]["model"] == "second" and p.pg.locator(".askby").count() == 1
    p.pg.locator("#asklink").click()
    p.pg.locator("#asklink").click()
    p.wait(".askby")
    assert p.pg.locator(".askby").all_inner_texts() == ["Answered by Claude Family 7.3"]
    assert p.pg.locator(".askai").evaluate("(s) => s.selectedOptions[0].textContent") == "Claude Code · Second"


def test_the_chat_says_what_to_set_up_when_this_computer_has_no_ai_for_it(page, two_runs):
    """An Explorer on its own whose chat cannot answer says why and what to do, in the server's words, beside the
    other way in (an assistant connected to its tools); its box only checks a pasted answer."""
    p = page(two_runs)
    why, how = "Claude Code is installed but not signed in", 'In a terminal, run "claude" and sign in. Then reload this page.'
    p.pg.route(re.compile(r"/api/ai/status(\?|$)"), lambda r: r.fulfill(json={"standalone": True, "available": False, "reason": why, "how": how,
               "selected": None, "providers": [{"id": "claude-code", "name": "Claude Code", "configured": False, "signed_in": False, "models": []}]}))
    p.open("/", ".bcard", timeout=FIRST_WAIT_MS)
    p.pg.locator("#asklink").click()
    p.wait(".askempty .askhello b")
    assert p.text(".askempty .askhello b") == why
    said = p.text(".askempty")
    assert how in said and "claude mcp add" in said and "Built-in chat requires" not in said, said      # said once
    assert p.pg.locator(".askcompose textarea").get_attribute("placeholder").startswith("Paste a response")


# --------------------------------------------------------------------------- #
# accessibility: every control named, every text readable
# --------------------------------------------------------------------------- #

#: on the page as drawn: the visible controls with no name a screen reader can read (aria-label, text, title, alt, a
#: label), and the visible texts whose contrast with their background is under WCAG AA (4.5:1, 3:1 for large text).
#: Decoration hidden from screen readers (aria-hidden) is left out.
_A11Y = """() => {
  const vis = (el) => { const r = el.getBoundingClientRect(), s = getComputedStyle(el);
    return r.width > 0 && r.height > 0 && s.visibility !== "hidden" && s.display !== "none" && !el.closest("[hidden],[aria-hidden=true]"); };
  const name = (el) => (el.getAttribute("aria-label") || el.getAttribute("aria-labelledby") && document.getElementById(el.getAttribute("aria-labelledby"))?.innerText
    || el.innerText || el.textContent || el.getAttribute("title") || el.getAttribute("alt") || el.value && el.type !== "text" && el.value
    || (el.id && document.querySelector(`label[for="${el.id}"]`)?.innerText) || el.closest("label")?.innerText || el.getAttribute("placeholder") || "").trim();
  const unnamed = [...document.querySelectorAll("button, a[href], input:not([type=hidden]), select, textarea, [role=button]")]
    .filter((el) => vis(el) && !name(el)).map((el) => el.outerHTML.slice(0, 120));
  const rgb = (c) => (c.match(/[\d.]+/g) || []).map(Number);
  const lum = ([r, g, b]) => { const f = (v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4; }; return 0.2126 * f(r) + 0.7152 * f(g) + 0.0722 * f(b); };
  const bg = (el) => { for (let e = el; e; e = e.parentElement) { const c = rgb(getComputedStyle(e).backgroundColor); if (c.length >= 3 && (c[3] === undefined || c[3] > 0.9)) return c; } return [255, 255, 255]; };
  const low = [];
  const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  const seen = new Set();
  for (let n = walker.nextNode(); n; n = walker.nextNode()) {
    const el = n.parentElement; if (!el || el.closest("[aria-hidden=true]") || seen.has(el) || !n.textContent.trim() || !vis(el)) continue; seen.add(el);
    const s = getComputedStyle(el), fg = rgb(s.color); if (fg[3] !== undefined && fg[3] < 0.9) continue;
    const a = lum(fg), b = lum(bg(el)), ratio = (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05);
    const big = parseFloat(s.fontSize) >= 24 || (parseFloat(s.fontSize) >= 18.66 && +s.fontWeight >= 700);
    if (ratio < (big ? 3 : 4.5)) low.push(`${ratio.toFixed(2)} ${s.color} on ${bg(el)} "${n.textContent.trim().slice(0, 40)}" <${el.tagName.toLowerCase()} class="${el.className}">`);
  }
  return {unnamed, low};
}"""


@pytest.mark.parametrize("where", ["front page", "a list", "a molecule", "Compare variants", "the cell player"])
def test_every_control_has_a_name_and_every_text_enough_contrast(page, two_runs, where):
    p = page(two_runs)
    lists = lambda: next(href for href, _ in p.cards() if href.startswith("#browse="))      # noqa: E731
    if where == "Compare variants":
        _compared(p)
    elif where == "the cell player":
        p.open("/?run=longer#player", "#pl-range", timeout=FIRST_WAIT_MS)
    else:
        p.open("/?run=longer" if where == "a molecule" else "/", ".bcard", timeout=FIRST_WAIT_MS)
        if where == "a list":
            p.to(lists(), ".btab tbody tr")
        elif where == "a molecule":
            p.open_first_row(lists())
    p.pg.wait_for_timeout(1500)
    got = p.pg.evaluate(_A11Y)
    assert not got["unnamed"], f"{where}: controls with no name: {got['unnamed'][:5]}"
    assert not got["low"], f"{where}: text under the contrast minimum: {got['low'][:5]}"


# --------------------------------------------------------------------------- #
# the page pinched
# --------------------------------------------------------------------------- #

#: a box's size on the screen, and whether it is all in view
_ON_SCREEN = """(sel) => { const b = document.querySelector(sel).getBoundingClientRect(), v = visualViewport, x = b.x - v.offsetLeft, y = b.y - v.offsetTop;
  return {w: Math.round(b.width * v.scale), in: x > -1 && y > -1 && x + b.width < v.width + 1 && y + b.height < v.height + 1}; }"""


def _pinch(p, scale):
    p.pg.context.new_cdp_session(p.pg).send("Emulation.setPageScaleFactor", {"pageScaleFactor": scale})
    p.pg.wait_for_timeout(600)
    assert round(p.pg.evaluate("visualViewport.scale"), 2) == scale


def test_a_card_opened_by_a_click_keeps_its_size_when_the_page_is_pinched(page, two_runs):
    p = page(two_runs)
    _compared(p)
    p.pg.locator(".gtable tr[data-i] td:last-child").first.click()
    p.wait("#g-selctr .ctrrow")
    before = p.pg.evaluate(_ON_SCREEN, "#g-selp")
    for scale in (2, 1):
        _pinch(p, scale)
        now = p.pg.evaluate(_ON_SCREEN, "#g-selp")
        assert now["in"] and abs(now["w"] - before["w"]) <= 2, (scale, before, now)


def test_the_players_and_the_networks_drawings_stay_sharp_when_the_page_is_pinched(page, with_run):
    p = page(with_run)
    for where, ready, canvas in (("player", "#pl-range", "#pl-cellcv"), ("network", "#net-range", "#net-cv")):
        p.open(f"/?run={RUN}#{where}", ready, timeout=FIRST_WAIT_MS)
        size = f"(() => {{ const c = document.querySelector('{canvas}'); return [c.width / c.clientWidth, c.clientWidth, c.clientHeight]; }})()"
        if where == "player":                        # its size settles over the first draws
            p.pg.evaluate("plSeek(PLAYER.i); plSeek(PLAYER.i)")
        was = p.pg.evaluate(size)
        _pinch(p, 2)
        now = p.pg.evaluate(size)
        assert now[0] == pytest.approx(2 * was[0], rel=0.05) and now[1:] == pytest.approx(was[1:], abs=4), (where, was, now)
        if where == "player":                        # the box a click pins keeps its usual size, in view
            p.pg.evaluate("plPin((b) => { b.textContent = 'what is here'; }, visualViewport.offsetLeft + 5, visualViewport.offsetTop + 40, visualViewport.offsetTop + 50)")
            pin = p.pg.evaluate(_ON_SCREEN, "#pl-pin")
            assert pin["in"], pin
            _pinch(p, 1)
            assert abs(p.pg.evaluate(_ON_SCREEN, "#pl-pin")["w"] - pin["w"]) <= 2
        _pinch(p, 1)
