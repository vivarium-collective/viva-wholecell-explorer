"""Walk the Whole-Cell Explorer in a real browser, the way a person clicks through it.

``viva_wholecell_explorer.check_server`` checks the Explorer's server answers; this checks what a person
sees: it starts the Explorer as a new user's would be (no runs, a fresh index, a free port),
records a short run while it is open, and walks the pages in Chrome (headless), checking each:

1. the front page: the run bar, the cards, it fits a laptop screen without scrolling, and the
   Measurements cards are not marked for a full recording;
2. the run bar stays pinned under the top bar when a page scrolls;
3. search, a molecule's page and its chart in the run; the category tables; Measurements, with
   the replication fork and bound transcription factor charts; the whole cell; the process map;
   All runs;
4. a transcription unit: an mRNA unit shows its transcripts ("mRNA of this unit"), never its
   always-zero bulk count; a tRNA unit keeps its count;
4b. what the listener fields are drawn as: a tRNA operon processed into mature RNAs, its genes
   made by maturation and degraded; complexation and equilibrium on reaction lines; a homeostatic
   metabolite held at a target; a kinetic reaction's bounds; import limits; listener-chart notes
   and zero reasons; Measurements tables fit their panels; no page scrolls sideways on a phone;
5. the run's data checks pass ("data checks N/N");
6. a recording has nothing new or missing compared with the local main branch (no amber line,
   no chip) when the checkout is main; on a branch, what the branch changes is reported, not failed;
7. the side panel resizes; chart tools show without hovering; + Plot and the Plots page (search,
   one pointer for every panel, Overlay with..., Fit all, Export all); a cited answer's links open
   Production and consumption by process, a protein's regulation, or add its panels to Plots; the regulation flow on a
   narrow page; the chat's tools over MCP;
8. with ``--workspace``: the first page appears promptly after start-up, a lineage opens, a
   generation opens, and Multigeneration, Multiseed and Compare with a variant where they apply;
9. no page error anywhere.

Exit status 1 if anything failed; what cannot be checked here (no workspace run, say) is a SKIP.
Needs Playwright. ``--browser`` picks the engine: ``chrome`` (the installed Chrome, the default),
``webkit`` (Safari's engine), ``firefox``, or ``chromium``; all but chrome are Playwright's own
(``uv run --with playwright playwright install webkit``, once). Run it in each before a PR:

    uv run --with playwright python -m viva_wholecell_explorer.check_browser [--browser webkit] [--workspace .]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

from viva_wholecell_explorer.check_server import RESULTS, check, free_port, get


def skip(name, why):
    print(f"  SKIP  {name}: {why}", flush=True)


def text(loc) -> str:
    return re.sub(r"\s+", " ", " ".join(loc.all_inner_texts())).strip()


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cache", default="out/cache")
    p.add_argument("--workspace", action="append", default=[], help="a workspace whose workbench runs to open")
    p.add_argument("--duration", type=float, default=120.0, help="seconds of cell time to record (the data "
                                                                 "checks need about two minutes)")
    p.add_argument("--browser", default="chrome", choices=("chrome", "webkit", "firefox", "chromium"),
                   help="chrome: the installed Chrome; webkit: Safari's engine; firefox; chromium")
    p.add_argument("--headed", action="store_true", help="show the browser")
    a = p.parse_args(argv)
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        print("Needs Playwright: uv run --with playwright python -m viva_wholecell_explorer.check_browser")
        return 1
    cache = Path(a.cache)
    if not (cache / "simData.cPickle").exists():
        print(f"No cache at {cache}. Build it first: .venv/bin/python scripts/build_cache.py")
        return 1
    tmp = Path(tempfile.mkdtemp(prefix="explorer-browser-"))
    runs_dir, index_dir = tmp / "runs", tmp / "index"
    runs_dir.mkdir()

    print(f"Recording a run ({a.duration:g} s of cell time)…", flush=True)
    rec = subprocess.run([sys.executable, "-m", "viva_wholecell_explorer.ledger", "--cache", str(cache),
                          "--out", str(runs_dir / "walk-run"), "--duration", str(a.duration)],
                         capture_output=True, text=True)
    if not check("a run records", rec.returncode == 0, "" if rec.returncode == 0 else (rec.stdout + rec.stderr)[-300:]):
        return 1

    port = free_port()
    base = f"http://127.0.0.1:{port}"
    cmd = [sys.executable, "-m", "viva_wholecell_explorer", "--cache", str(cache), "--port", str(port),
           "--runs-dir", str(runs_dir), "--index-dir", str(index_dir)]
    for w in a.workspace:
        cmd += ["--workspace", str(Path(w).resolve())]
    log = open(tmp / "explorer.log", "wb")
    started = time.time()
    srv = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, PYTHONUNBUFFERED="1"))
    try:
        for _ in range(600):
            if get(base, "/api/meta", timeout=2)[0] == 200:
                break
            if srv.poll() is not None:
                print((tmp / "explorer.log").read_text(encoding="utf-8")[-3000:])
                return check("the Explorer starts", False, "it exited") and 1
            time.sleep(0.5)
        if not check("the Explorer starts", get(base, "/api/meta")[0] == 200):
            return 1
        RUN = "walk-run"
        # the run is recorded with this checkout's code and compared with the local main branch:
        # on main they must agree; on a branch, what the branch changes may differ (said, not failed)
        def git(*args):
            r = subprocess.run(["git", *args], capture_output=True, text=True, errors="replace")
            return r.stdout.strip() if r.returncode == 0 else ""
        on_main = bool(git("rev-parse", "--verify", "--quiet", "refs/heads/main")) and \
            git("rev-parse", "HEAD") == git("rev-parse", "refs/heads/main") and not git("diff", "HEAD", "--", "v2ecoli")
        with sync_playwright() as pw:
            engine = {"chrome": pw.chromium, "chromium": pw.chromium, "webkit": pw.webkit, "firefox": pw.firefox}[a.browser]
            try:
                browser = engine.launch(channel="chrome" if a.browser == "chrome" else None, headless=not a.headed)
            except Exception as e:                # noqa: BLE001 -- say how to get the browser
                print(f"Could not start {a.browser}: {str(e).splitlines()[0][:160]}\n"
                      f"Install it once with: uv run --with playwright playwright install {a.browser}")
                return 1
            print(f"Browser: {a.browser} ({browser.version})", flush=True)
            errors: list = []

            def page(w=1440, h=900):
                pg = browser.new_page(viewport={"width": w, "height": h})
                pg.on("pageerror", lambda e: errors.append(f"{pg.url.split(str(port))[-1][:60]}: {str(e)[:160]}"))
                pg.on("console", lambda m: m.type == "error" and "favicon" not in m.text
                      and errors.append(f"{pg.url.split(str(port))[-1][:60]}: console: {m.text[:160]}"))
                return pg

            def go(pg, url, wait=None, t=120000):
                pg.goto(base + url, wait_until="commit")
                if wait:
                    pg.locator(wait).first.wait_for(timeout=t)
                pg.wait_for_timeout(1200)

            def hash_to(pg, h, wait=None, t=120000):
                pg.evaluate(f"location.hash = {h!r}")
                if wait:
                    pg.locator(wait).first.wait_for(timeout=t)
                pg.wait_for_timeout(1200)

            if a.workspace:
                print("\n0. Start-up with a workspace")
                pg = page()
                t0 = time.time()
                go(pg, f"/?run={RUN}#browse=proteins", ".btab tbody tr")
                check("a table appears promptly after start-up", time.time() - t0 < 15,
                      f"{time.time() - t0:.1f} s (Explorer started {time.time() - started:.0f} s ago)")
                pg.close()

            print("\n1. The front page (1440 x 820)")
            pg = page(1440, 820)
            go(pg, f"/?run={RUN}", ".bcard")
            pg.wait_for_timeout(2500)
            check("the run bar names the run", RUN in text(pg.locator("#linbar")))
            check("All runs link", pg.locator(".lb-all").count() == 1)
            n = pg.locator(".bcard").count()
            check("the category cards", n >= 15, f"{n} cards")
            h = pg.evaluate("document.documentElement.scrollHeight")
            check("it fits without scrolling", h <= 820, f"page {h} px tall")
            marked = pg.locator(".bgroup:has(h3:has-text('Measurements')) .bcard.hl").count()
            check("Measurements cards are not marked for a full recording", marked == 0, f"{marked} marked")
            pg.close()

            print("\n2. The run bar stays pinned")
            pg = page()
            go(pg, f"/?run={RUN}#browse=proteins", ".btab tbody tr")
            pg.mouse.wheel(0, 1500)
            pg.wait_for_timeout(600)
            top = pg.evaluate("Math.round(document.getElementById('linbar').getBoundingClientRect().top)")
            check("after scrolling, the run bar is under the top bar", top == 64, f"top at {top} px")
            side = pg.evaluate("Math.round(document.getElementById('side').getBoundingClientRect().top)")
            check("  and the left panel sits below it", side >= 100, f"top at {side} px")
            pg.close()

            print("\n3. Pages")
            pg = page()
            go(pg, f"/?run={RUN}", ".bcard")
            pg.locator("#q, #hero-search input").first.fill("dnaA")
            pg.wait_for_timeout(1500)
            n = pg.locator(".dropdown:not([hidden]) .row").count()
            check("search shows results", n > 0, f"{n} results")
            pg.keyboard.press("Enter")
            pg.locator("#side h1").first.wait_for(timeout=60000)
            pg.wait_for_timeout(4000)
            check("a molecule's page opens", "DnaA" in text(pg.locator("#side h1")), text(pg.locator("#side h1"))[:60])
            check("  its run chart draws", pg.locator("#run svg").count() > 0)
            # the run's status pill in the run bar lists the data checks on hover
            st = pg.locator("#linbar .lbstat").first
            chip = (st.get_attribute("title") or "") if st.count() else ""
            m = re.search(r"[Dd]ata checks (\d+)/(\d+)", chip)
            check("  the run's data checks pass", bool(m) and m.group(1) == m.group(2) and "failed" not in chip,
                  m.group(0) if m else chip[:120])
            for kind in ("metabolites", "proteins", "complexes", "tus", "tfs", "reactions", "processes", "unique",
                         "parameters"):
                hash_to(pg, f"#browse={kind}", ".btab tbody tr")
                rows = pg.locator(".btab tbody tr").count()
                line = text(pg.locator(".nmline"))
                check(f"the {kind} table", rows > 0 and not line, f"{rows} rows" + (f"; unexpected: {line[:80]}" if line else ""))
            hash_to(pg, "#measure=Replication", ".mtab")
            line = text(pg.locator("#content .nmline"))
            if on_main:
                check("Measurements: Replication (nothing new or missing: the checkout is main)",
                      pg.locator(".mtab tbody tr").count() > 5 and not line, line[:100])
            else:
                check("Measurements: Replication", pg.locator(".mtab tbody tr").count() > 5
                      and (not line or "compared with the baseline model (main at" in line), line[:120])
                if line:
                    print(f"  NOTE  this branch differs from main: {line}")
            # the fork positions' rows link to the chart, which is on the listener's charts page
            try:
                pg.locator('a[href="#listener=replication_data"]:has-text("fork chart")').first.wait_for(timeout=60000)
                fork_link = True
            except Exception:                     # noqa: BLE001 -- reported below
                fork_link = False
            check("  the fork positions link to their chart", fork_link)
            hash_to(pg, "#listener=replication_data", ".rcchart svg")
            try:
                pg.locator("#forkpanel:visible polyline").first.wait_for(timeout=30000)
            except Exception:                     # noqa: BLE001 -- reported below
                pass
            # drawn when the run recorded forks (which depends on the run, not the Explorer), else left out
            _, fk = get(base, f"/api/forks?run={RUN}")
            has_forks = bool(isinstance(fk, dict) and not fk.get("none") and fk.get("t"))
            check("  the replication fork chart", (pg.locator("#forkpanel:visible polyline").count() > 0) == has_forks,
                  f"{pg.locator('#forkpanel polyline').count()} fork lines" + ("" if has_forks else "; the run recorded no forks"))
            hash_to(pg, "#listener=rna_synth_prob", ".rcchart svg")
            try:
                pg.locator("#tfpanel:visible svg path").first.wait_for(timeout=30000)
            except Exception:                     # noqa: BLE001 -- reported below
                pass
            # one chip per TF the server lists for the run, and lines once there is any
            _, tb = get(base, f"/api/tf-bound?run={RUN}")
            listed = len(tb.get("tfs") or []) if isinstance(tb, dict) else 0
            n_tf = pg.locator("#tfpanel svg path").count()
            check("  the bound transcription factors chart", pg.locator(".tfgrid .tfchip").count() == listed
                  and (n_tf > 0) == (listed > 0), f"{n_tf} lines, {listed} TFs")
            if n_tf and pg.locator(".tfgrid .tfchip:not(.on)").count():
                # any TF can be plotted: clicking one that is off adds it (or, at four, replaces the earliest)
                off = pg.locator(".tfgrid .tfchip:not(.on)").last
                name = off.locator("b").inner_text()
                off.click()
                pg.wait_for_timeout(300)
                check("  a transcription factor picked from the list is plotted",
                      name in pg.locator("#tf-legend").inner_text() and pg.locator("#tfpanel svg path").count() >= 1,
                      name)
            try:
                pg.locator("#tfmappanel:visible canvas").first.wait_for(timeout=60000)
            except Exception:                     # noqa: BLE001 -- reported below
                pass
            # one option per TF the run bound somewhere, and the map once there is any
            _, tp = get(base, f"/api/tf-positions?run={RUN}")
            bound = tp.get("tfs") or [] if isinstance(tp, dict) and not tp.get("none") else []
            check("  the map of where TFs are bound", pg.locator("#tfmap-pick option").count() == len(bound)
                  and (pg.locator("#tfmappanel:visible canvas").count() == 1) == bool(bound), f"{len(bound)} TFs")
            # a TF's own page (LexA's) draws its map, with no picker, when the run bound it; else it
            # says it was never bound -- either is right, depending on the run
            lexa_bound = any(x.get("name", "").lower() == "lexa" for x in bound)
            if lexa_bound:
                hash_to(pg, "#id=PD00205", "#tfmap-own canvas")
                check("  a transcription factor's page maps where it is bound",
                      pg.locator("#tfmap-own canvas").count() == 1 and pg.locator("#tfmap-own select").count() == 0)
            else:
                hash_to(pg, "#id=PD00205", "#tfmap-own")
                check("  a transcription factor's page says when it was never bound",
                      "Never bound" in text(pg.locator("#tfmap-own")))
            # rnap_data's per-RNAP lists: the RNA polymerase map and the ribosome charts, on the
            # listener's page and on the active RNAP and active ribosome pages
            try:
                hash_to(pg, "#listener=rnap_data", "#rnapmappanel:visible canvas")
            except Exception:                     # noqa: BLE001 -- reported below
                pass
            check("  the map of where the active RNA polymerases are",
                  pg.locator("#rnapmappanel:visible canvas").count() == 1
                  and pg.locator("#rnapribpanel:visible svg").count() == 2)
            try:
                hash_to(pg, "#id=unique%3Aactive_RNAP", "#ulist-0:visible canvas")
            except Exception:                     # noqa: BLE001 -- reported below
                pass
            check("  the active RNA polymerase page draws the map and the ribosome charts",
                  pg.locator("#ulist-0:visible canvas").count() == 1 and pg.locator("#ulist-1:visible svg").count() == 2)
            try:
                hash_to(pg, "#id=unique%3Aactive_ribosome", "#ulist-0:visible svg")
                pg.locator("[id^=ulist-]:visible", has_text="nascent mRNA").locator("svg").first.wait_for(timeout=60000)
            except Exception:                     # noqa: BLE001 -- reported below
                pass

            def panel_svgs(title):                # a panel found by its title, not its place on the page
                return pg.locator("[id^=ulist-]:visible", has=pg.locator(".ptitle", has_text=title)).locator("svg").count()
            check("  the active ribosome page draws the ribosomes on unfinished mRNAs",
                  panel_svgs("Co-transcriptional translation: ribosomes on nascent mRNA") == 3)
            check("  and initiation/termination/removal, elongation, and ribosomes per mRNA",
                  panel_svgs("Ribosome initiation, termination and removal") >= 1 and panel_svgs("Translation elongation rate") == 2
                  and panel_svgs("Polysome size distribution") >= 1)
            # rna_counts: an mRNA unit drawn as full-length and still being made; an rRNA operon's
            # rRNA still being made
            try:
                hash_to(pg, "#id=TU00259", "#c-count svg")
            except Exception:                     # noqa: BLE001 -- reported below
                pass
            check("  an mRNA unit's transcripts, full-length and nascent",
                  "nascent" in pg.locator("#c-count").inner_text())
            try:
                hash_to(pg, "#id=TU0-1183", "#c-rrna svg")
            except Exception:                     # noqa: BLE001 -- reported below
                pass
            check("  an rRNA operon's rRNA still being made", pg.locator("#c-rrna svg").count() == 1)
            # a field that reads zero all run with no reason given (the model's zero_reasons, built by its code) is listed,
            # not failed: a short run can leave a field at zero for no deeper reason. A new one that
            # is zero for good is worth a reason; see tests/test_browser_zero_reasons.py.
            code, ms = get(base, "/api/measurements?lists=1", timeout=180)
            if code == 200:
                bare = [f["column"].split("__", 1)[-1] for a in ms.get("areas") or [] for L in a["listeners"]
                        for f in L["fields"] if f.get("recorded") and not f.get("why_zero")
                        and ((not f.get("array") and f.get("constant") and f.get("first") == 0)
                             or (f.get("per") or {}).get("kind") == "empty" or (f.get("per") or {}).get("all_zero"))]
                n_why = sum(1 for a in ms.get("areas") or [] for L in a["listeners"] for f in L["fields"] if f.get("why_zero"))
                check("measurements that read zero say why, where the reason is known", n_why > 0, f"{n_why} with a reason")
                if bare:
                    print(f"  NOTE  {len(bare)} read zero all run with no reason given: {', '.join(bare[:12])}"
                          + (" ..." if len(bare) > 12 else ""))
            hash_to(pg, "#listener=mass", ".rcchart svg")
            check("a listener's charts", pg.locator(".rcchart svg").count() > 3)
            hash_to(pg, "#cell", "#content svg")
            check("the whole cell", pg.locator("#content svg").count() > 3)
            hash_to(pg, "#map")
            pg.wait_for_timeout(4000)
            check("the process map", pg.locator("#content svg, #main svg").count() > 0)
            hash_to(pg, "#runs")
            pg.wait_for_timeout(4000)
            check("All runs", "Runs" in text(pg.locator("#side")))
            chip = text(pg.locator(".lbdiff-btn"))
            if on_main:
                check("no ≠ chip: the run is the baseline model", not chip, chip[:80])
            elif chip:
                check("the ≠ chip names the baseline model", "baseline" in chip, chip[:80])
            pg.close()

            print("\n4. Transcription units")
            pg = page()
            go(pg, f"/?run={RUN}#id=TU00259", "#run .ptitle")
            titles = pg.locator("#run .ptitle").all_inner_texts()
            check("an mRNA unit (dnaAN-recF) shows its transcripts", "mRNA count (this transcription unit)" in titles
                  and "Count per cell over time" not in titles, ", ".join(titles))
            go(pg, f"/?run={RUN}#id=TU0-1181", "#run .ptitle")
            titles = pg.locator("#run .ptitle").all_inner_texts()
            check("a tRNA unit keeps its count", "Count per cell over time" in titles, ", ".join(titles))
            pg.close()

            print("\n4b. What each listener field is drawn as (the walkthrough of #903)")
            pg = page()

            def find(h, wait, t=120000):
                try:
                    go(pg, f"/?run={RUN}{h}", wait, t)
                    return True
                except Exception:                 # noqa: BLE001 -- reported by the check that follows
                    return False
            # an rRNA operon: processed into mature RNAs (rna_maturation); its genes produced by maturation
            # and degraded (rna_degradation)
            find("#id=TU0-1181", "#run .txline")
            check("an rRNA operon: processed into mature RNAs", "processed into mature RNAs" in text(pg.locator("#run .txline")))
            labels = set(pg.locator("dt").all_inner_texts())
            check("  its genes: produced by RNA maturation, and degraded", {"produced by RNA maturation", "degraded"} <= labels)
            # a complex's formation reaction: how often it ran (complexation_events)
            find("#id=APORNAP-CPLX", ".rxk")
            check("a complexation reaction says how often it ran",
                  bool(re.search(r"[\d,]+ events", text(pg.locator(".rxk")))))
            jumps = pg.locator("#jumpnav button").all_inner_texts()
            check("  the Sections row names the page's own sections (a complex: Subunit composition)",
                  "Subunit composition" in jumps and "From regulation to protein" not in jumps, ", ".join(jumps))
            # equilibrium: a reaction's net change, or that its product is shared (reaction_rates)
            find("#id=CPLX0-7796", ".rxk")
            rxk = text(pg.locator(".rxk"))
            check("equilibrium reactions: a net change, or not attributable to one reaction",
                  bool(re.search(r"net [+−][\d,]+|no net change", rxk)) or "not attributable to this reaction alone" in rxk)
            # metabolism: a homeostatic metabolite held at its target; a kinetic reaction's bounds
            find("#id=GLT", "#run svg")
            check("a homeostatic metabolite: held at a target", "Homeostatic concentration target" in text(pg.locator("body")))
            find("#id=reaction%3ARXN0-5408", ".rxk")
            check("a kinetic reaction: its target bounds and time steps outside them", "outside the target range" in text(pg.locator(".rxk")))
            find("#media", "table")
            check("Media & conditions: each exchange's uptake bound", "uptake bound" in text(pg.locator("#content")))
            # a listener page: a note under a chart whose name does not say what it is
            find("#listener=rna_degradation_listener", ".rcchart svg")
            check("a listener's charts: notes", pg.locator(".rcnote").count() > 0)
            # and the reason beside a constant zero: on the first listener with a zero the server gives
            # a reason for (whichever the run has), every such reason is shown
            whys: dict = {}
            for area in (ms.get("areas") or []) if code == 200 else []:
                for L in area["listeners"]:
                    for f in L["fields"]:
                        if (f.get("why_zero") and f.get("recorded") and not f.get("array")
                                and f.get("constant") and f.get("first") == 0):
                            whys.setdefault(L["name"], []).append(f["why_zero"]["short"])
            if whys:
                name, shorts = next(iter(whys.items()))
                find(f"#listener={urllib.parse.quote(name)}", ".rcstill")
                shown = text(pg.locator(".rcstill"))
                missing = [w for w in shorts if w not in shown]
                check("a listener's constant zero: its reason beside it", not missing,
                      f"{name}: " + (f"missing {missing}" if missing else f"{len(shorts)} shown"))
            else:
                print("  SKIP  a listener's constant zero: its reason (no field reads zero for a known reason)")
            # every listener table fits its panel (a long description wraps instead of widening it)
            find("#measure=Translation", "table.mfields")
            wide = pg.evaluate("""() => [...document.querySelectorAll('table.mfields')].filter((t) =>
                t.getBoundingClientRect().width > t.closest('.panel').getBoundingClientRect().width + 1).length""")
            check("Measurements: every table fits its panel", wide == 0, f"{wide} wider than their panel")
            pg.close()
            # a phone: no page scrolls sideways
            pg = page(420, 900)
            for h in ("", "#measure=Translation", "#id=TU0-1181"):
                find(h, "#side h1" if h else "#linbar")
                w = pg.evaluate("document.documentElement.scrollWidth")
                check(f"a phone (420 px): {h or 'the front page'} fits the width", w <= 420, f"{w} px wide")
            # the Genome page: every gene, as a ring and in rows, where the model places its genes
            if pg.evaluate("supports('genome')"):
                find("#genome", "#gn-over")
                for view in ("ring", "rows"):
                    pg.click(f"[data-gnview={view}]")
                    w = pg.evaluate("document.documentElement.scrollWidth")
                    check(f"a phone (420 px): the Genome page as {view} fits the width", w <= 420, f"{w} px wide")
            # the Cell player: its bar, drawings and charts, with nothing followed and with each process followed
            find("#player", "#pl-chrom")
            pg.wait_for_function("PLAYER.meta && PLAYER.frames.get(PLAYER.i)", timeout=60000)
            # a process this run has nothing of answers 404 with why, and its card says so. The browser logs each 404 as an error:
            # those are not page errors, any other is
            wide, unsaid, before, missing = {}, [], len(errors), []
            pg.on("response", lambda r: r.status >= 400 and missing.append(r.url))
            for k in [None, *pg.evaluate("(PLAYER.meta.processes || []).map((p) => p.key)")]:
                pg.evaluate("(k) => plProcChoose(k)", k)
                if k:
                    pg.wait_for_function("(k) => PL_PROC.key === k && PL_PROC.list && !PL_PROC.asking", arg=k, timeout=60000)
                pg.wait_for_timeout(300)
                why = pg.evaluate("PL_PROC.key && PL_PROC.list && PL_PROC.list.error || ''")
                if why and why not in text(pg.locator("#pl-proc")):
                    unsaid.append(k)
                w = pg.evaluate("document.documentElement.scrollWidth")
                if w > 420:
                    wide[k or "nothing followed"] = w
            check("a phone (420 px): the Cell player fits the width, whatever is followed", not wide, f"wider: {wide}")
            check("  a process this run has nothing of: its card says why", not unsaid, f"not said: {unsaid}")
            if all("/api/player-process?" in u for u in missing):
                errors[before:] = [e for e in errors[before:] if "status of 404" not in e]
            pg.close()

            print("\n4c. The side panel, Plots, and links from the chat's answers")
            pg = page()
            # the side panel: dragged wider, kept, and reset by a double-click
            find("#id=PD03831", "#run svg")
            grip = pg.locator(".sidegrip")
            w0 = pg.evaluate("Math.round(document.getElementById('side').getBoundingClientRect().width)")
            if grip.count() and grip.is_visible():
                b = grip.bounding_box()
                pg.mouse.move(b["x"] + 4, b["y"] + 200)
                pg.mouse.down()
                pg.mouse.move(b["x"] + 84, b["y"] + 200, steps=6)
                pg.mouse.up()
                pg.wait_for_timeout(800)
                w1 = pg.evaluate("Math.round(document.getElementById('side').getBoundingClientRect().width)")
                kept = pg.evaluate("localStorage.getItem('v2e-side-w')")
                check("the side panel resizes by dragging its edge, and keeps its width", w1 > w0 + 40 and kept == str(w1),
                      f"{w0} -> {w1} px, kept {kept}")
                grip.dblclick()
                pg.wait_for_timeout(800)
                w2 = pg.evaluate("Math.round(document.getElementById('side').getBoundingClientRect().width)")
                check("  a double-click resets it", w2 == w0 and pg.evaluate("localStorage.getItem('v2e-side-w')") is None,
                      f"{w2} px")
            else:
                check("the side panel has a resize edge", False, "no visible .sidegrip")
            # a chart's tools show without hovering; + Plot adds the chart to the Plots page
            cnt = pg.locator("#c-count")
            check("a chart's tools show without hovering (+ Plot, CSV, PNG)",
                  cnt.locator(".chdl").count() == 1 and cnt.locator(".chdl").is_visible()
                  and [x.strip() for x in cnt.locator(".chdl button").all_inner_texts()] == ["+ Plot", "CSV", "PNG"],
                  ", ".join(cnt.locator(".chdl button").all_inner_texts()))
            cnt.locator(".addplot").click()
            pg.wait_for_timeout(400)
            check("  + Plot adds it: the button says so and the header counts it",
                  "In Plots" in cnt.locator(".addplot").inner_text() and text(pg.locator("#plotslink .pcount")) == "1",
                  f"{cnt.locator('.addplot').inner_text()} | {text(pg.locator('#plotslink .pcount'))}")

            # the Plots page
            hash_to(pg, "#plots", ".plotpanel svg")
            check("the Plots page draws the panel, with labelled axes",
                  pg.locator(".plotpanel").count() == 1 and "time (min)" in " ".join(pg.locator(".plotpanel .axtitle").all_text_contents()),   # SVG text: no innerText
                  text(pg.locator(".plotpanel .pph b")))

            def add_from_search(query, col):
                pg.locator("#plotq").fill(query)
                try:
                    pg.locator(f"#plotres button:has(.id:text-is('{col}'))").first.wait_for(timeout=30000)
                except Exception:                     # noqa: BLE001 -- reported by the caller's check
                    return False
                pg.locator(f"#plotres button:has(.id:text-is('{col}'))").first.click()
                pg.locator(".plotpanel svg").nth(pg.locator(".plotpanel").count() - 1).wait_for(timeout=60000)
                pg.wait_for_timeout(800)
                return True
            oric = "listeners__replication_data__number_of_oric"
            ok = add_from_search("number of oric", oric) and add_from_search("cell mass", "listeners__mass__cell_mass")
            check("  its search adds recorded fields as panels", ok and pg.locator(".plotpanel").count() == 3,
                  f"{pg.locator('.plotpanel').count()} panels")
            # one pointer, every panel
            first = pg.locator(".plotpanel svg .hit").first.bounding_box()
            pg.mouse.move(first["x"] + first["width"] * .5, first["y"] + first["height"] * .5)
            pg.wait_for_timeout(300)
            shown = pg.evaluate("[...document.querySelectorAll('.plotpanel svg .xh')].filter((l) => l.getAttribute('visibility') === 'visible').length")
            check("  hovering one panel shows the moment in every panel", shown == 3, f"{shown} of 3")
            pg.mouse.move(5, 5)
            # Overlay with...: a same-unit panel can join; different units cannot
            pg.locator(".plotpanel").first.locator("[data-a=ov]").click()
            menu = pg.locator(".plotpanel").first.locator(".ovmenu")
            verdicts = {text(b.locator(".nm")): b.get_attribute("class") for b in menu.locator("button").all()}
            # both counts: allowed (ok, or warn when this run's ranges are far apart); fg: refused
            check("  Overlay with...: the oriC count can share DnaA-ATP's axis, cell mass cannot",
                  verdicts.get("number of oric") in ("ok", "warn") and verdicts.get("cell mass") == "off", json.dumps(verdicts))
            try:
                menu.locator("button:not(.off)", has=pg.locator(".nm", has_text="number of oric")).first.click(timeout=10000)
                pg.locator(".plotpanel [data-a=split]").first.wait_for(timeout=60000)
            except Exception:                         # noqa: BLE001 -- reported by the check that follows
                pass
            pg.wait_for_timeout(800)
            check("  and overlaying draws both on one panel", pg.locator(".plotpanel").count() == 2
                  and " · " in text(pg.locator(".plotpanel .pph b").first), text(pg.locator(".plotpanel .pph b").first))
            if pg.locator(".plotpanel [data-a=split]").count():
                pg.locator(".plotpanel [data-a=split]").first.click()
            pg.wait_for_timeout(2500)
            check("  Separate splits them again", pg.locator(".plotpanel").count() == 3)
            # Fit all: every panel on screen
            pg.locator(".plotzoom [data-z=fit]").click()
            pg.wait_for_timeout(2500)
            bottom = pg.evaluate("Math.round(Math.max(...[...document.querySelectorAll('.plotpanel')].map((p) => p.getBoundingClientRect().bottom)))")
            check("  Fit all puts every panel on screen", bottom <= 900, f"last panel ends at {bottom} px of 900")
            # Export all: one table of every series, and one image
            with pg.expect_download() as dl:
                pg.locator(".plotexp [data-x=csv]").click()
            rows = Path(dl.value.path()).read_text(encoding="utf-8").splitlines()
            series = {tuple(r.split(",")[:2]) for r in rows[1:]}
            check("  Export all: a CSV of every series", rows[:1] == ["panel,series,time_s,value,unit"] and len(series) == 3,
                  f"{len(rows) - 1} rows, {len(series)} series")
            with pg.expect_download() as dl:
                pg.locator(".plotexp [data-x=png]").click()
            png = Path(dl.value.path()).read_bytes()
            check("  Export all: a PNG of the panels", png[:8] == b"\x89PNG\r\n\x1a\n" and len(png) > 5000, f"{len(png)} bytes")
            pg.close()

            # links from an answer: each citation opens where it was read. Made with the chat's own tools
            # (no assistant needed), then followed as a reader clicks one
            pg = page()
            find("", "#linbar")

            def follow(tool, qs):
                code, r = get(base, f"/api/ask/{tool}?run={RUN}&" + urllib.parse.urlencode(qs), timeout=180)
                ref = ((r or {}).get("cite") or {}).get("ref", "") if code == 200 else ""
                if ref:
                    pg.evaluate(f"location.hash = {('ask-ref=' + ref[5:-1])!r}")
                return code, r, ref
            code, r, ref = follow("changed_by", {"molecule": "MONOMER0-160[c]"})
            try:
                pg.locator("#c-writers svg").first.wait_for(timeout=120000)
            except Exception:                         # noqa: BLE001 -- reported below
                pass
            pg.wait_for_timeout(2500)
            top = pg.evaluate("(() => { const s = document.getElementById('c-writers'); return s ? Math.round(s.closest('section').getBoundingClientRect().top) : null; })()")
            check("a cited 'what changed it' opens that panel, in view", bool(ref) and top is not None and 0 <= top < 450,
                  f"{len((r or {}).get('processes') or [])} processes; panel top at {top} px")
            code, r, ref = follow("regulated_by", {"molecule": "PD03831"})
            try:
                pg.locator("#expr > *").first.wait_for(timeout=120000)
            except Exception:                         # noqa: BLE001 -- reported below
                pass
            pg.wait_for_timeout(2500)
            top = pg.evaluate("Math.round(document.getElementById('expr')?.getBoundingClientRect().top ?? -1)")
            check("a cited regulation opens the protein's regulation section, in view", bool(ref) and 0 <= top < 450,
                  f"{len((r or {}).get('units') or [])} units; section top at {top} px")
            pg.evaluate("PLOTS.clear()")
            code, r, ref = follow("plot", {"panels": f"bulk:MONOMER0-160[c],{oric};listeners__mass__cell_mass;unique:not_a_type"})
            try:
                pg.locator(".plotpanel svg").first.wait_for(timeout=120000)
            except Exception:                         # noqa: BLE001 -- reported below
                pass
            pg.wait_for_timeout(1500)
            check("an answer's Add to Plots adds its panels and opens Plots",
                  bool(ref) and pg.locator(".plotpanel").count() == 2 and "Added 3 items" in text(pg.locator("#runbanner")),
                  f"{pg.locator('.plotpanel').count()} panels | {text(pg.locator('#runbanner'))[:60]}")
            check("  the plot tool refuses what the run does not have, by name",
                  [x.get("item") for x in (r or {}).get("not_plotted") or []] == ["unique:not_a_type"])
            pg.wait_for_timeout(4500)
            check("  its note goes away by itself", pg.locator("#runbanner").is_hidden())
            pg.close()

            # the regulation flow beside a narrow page (a chat or a wide side panel): its cards stack, and
            # no number runs under its label or out of its card
            pg = page(1000, 900)
            find("#id=PD03831", "#expr .stage .kv")
            pg.wait_for_timeout(2500)
            cols = pg.evaluate("getComputedStyle(document.querySelector('#expr .lane')).gridTemplateColumns.split(' ').length")
            spill = pg.evaluate("""() => [...document.querySelectorAll('#expr .stage .kv dd, #expr .stage .cat')].filter((d) => {
                const s = d.closest('.stage').getBoundingClientRect(), r = d.getBoundingClientRect();
                return r.right > s.right + 1 || r.left < s.left - 1; }).length""")
            check("the regulation flow stacks on a narrow page, nothing outside its card", cols == 1 and spill == 0,
                  f"{cols} column(s), {spill} spilling")
            pg.close()

            # the same tools for an assistant the user already runs (MCP, plain JSON over HTTP)
            def mcp(method, params=None):
                body = json.dumps({"jsonrpc": "2.0", "id": 1, "method": method, "params": params or {}}).encode()
                req = urllib.request.Request(base + "/mcp", data=body, headers={"Content-Type": "application/json"})
                with urllib.request.urlopen(req, timeout=180) as resp:
                    return json.loads(resp.read())["result"]
            try:
                names = {t["name"] for t in mcp("tools/list")["tools"]}
                res = mcp("tools/call", {"name": "plot", "arguments": {"run": RUN, "panels": "listeners__mass__cell_mass"}})
                ok_mcp = {"changed_by", "regulated_by", "plot", "check_answer"} <= names and not res.get("isError") \
                    and res["structuredContent"]["panels"][0]["items"][0]["id"] == "listeners__mass__cell_mass"
                detail = f"{len(names)} tools"
            except Exception as e:                    # noqa: BLE001 -- reported below
                ok_mcp, detail = False, str(e)[:120]
            check("MCP: the new tools are listed, and plot answers", ok_mcp, detail)

            print("\n5. Workbench runs")
            if not a.workspace:
                skip("lineages", "no --workspace given")
            else:
                # the workspace's runs (the workbench registry behind All runs), once it has read them
                for _ in range(120):
                    code, st = get(base, "/api/studies")
                    if code == 200 and not st.get("reading"):
                        break
                    time.sleep(1)
                cands = [L for s_ in (st.get("studies") or [] if code == 200 else []) for v in s_.get("variants") or []
                         for r_ in v.get("runs") or [] if r_.get("data") == "opens"
                         for L in r_.get("lineages") or [] if (L.get("generations") or 0) >= 2]
                # prefer one with several seeds, so Multiseed and Compare with a variant are walked too
                lin = []
                for x in sorted(cands, key=lambda x: -(x.get("generations") or 0))[:25]:
                    c2, sd = get(base, "/api/lineage-seeds?dir=" + urllib.parse.quote(x["path"], safe=""))
                    if c2 == 200 and len(sd.get("seeds") or []) >= 2:
                        lin = [x]
                        break
                lin = lin or cands
                if not lin:
                    skip("lineages", "no lineage of two or more generations in the workspace has output here")
                else:
                    L = lin[0]
                    pg = page()
                    go(pg, "/#lineage=" + urllib.parse.quote(L["path"], safe=""), "#lin-open-rec", 180000)
                    check("a lineage's page", pg.locator("#lin-open-rec").count() == 1, L["name"])
                    pg.locator("#lin-open-rec").click()
                    try:                                  # the open run becomes that generation
                        pg.wait_for_function("runState.run && runState.run.startsWith('recorded:')", timeout=120000)
                        opened = pg.evaluate("runState.run")
                    except Exception:                     # noqa: BLE001
                        opened = None
                    try:                                  # and the run bar redraws for it
                        pg.wait_for_function(r"/gen \d+/.test(document.getElementById('linbar').innerText)", timeout=60000)
                    except Exception:                     # noqa: BLE001 -- reported by the check below
                        pass
                    pg.wait_for_timeout(1000)
                    check("  a generation opens in the run bar", bool(opened) and re.search(r"gen \d+", text(pg.locator("#linbar"))),
                          f"{opened} | {text(pg.locator('#linbar'))[:80]}")
                    # while one generation replays, another picked one ("Replay generation N" links) can
                    # still be opened, and says when it can be replayed: the replay's status is faked
                    # (GET /api/replay only), so no replay is started
                    c3, LI = get(base, "/api/lineage?dir=" + urllib.parse.quote(L["path"], safe=""))
                    gens = [x["gen"] for x in (LI.get("gens") or [])] if c3 == 200 else []
                    if len(gens) >= 2 and LI.get("kept_kind") and LI.get("kept_kind") != "saved states only":
                        busy_gen, want = gens[0], gens[1]
                        fake = json.dumps({"state": "running", "lineage": LI["path"], "experiment_id": LI.get("experiment_id"),
                                           "generation": busy_gen, "sim_s": 60, "expected_s": 600, "elapsed_s": 30,
                                           "phase": "simulating"})
                        pj = page()
                        # only the replay status (not /api/replay-plan or -diff): a replay "runs"
                        pj.route("**/api/replay*", lambda rt: rt.fulfill(status=200, content_type="application/json", body=fake)
                                 if rt.request.method == "GET" and urllib.parse.urlparse(rt.request.url).path.endswith("/api/replay")
                                 else rt.continue_())
                        go(pj, "/#lineage=" + urllib.parse.quote(L["path"], safe="") + f"&pick={want}", "#lin-open-rec", 180000)
                        job_txt = text(pj.locator("#lin-job"))
                        check("  while a replay runs, a picked generation is kept",
                              pj.locator(f".genchip[data-gen='{want}'][aria-pressed=true]").count() == 1, f"pick={want}")
                        check("    the running replay's progress stays", f"Replaying generation {busy_gen}" in job_txt, job_txt[:90])
                        check("    and the picked generation can still be opened",
                              f"Open generation {want}" in text(pj.locator("#lin-open-rec")), job_txt[:90])
                        if want in (LI.get("replayable") or []):
                            # a re-run is the run's own (its code, settings, cache): the model checkout's
                            # code is offered only when that is not possible, and said as such
                            rb, rt = pj.locator("#lin-replay"), pj.locator("#lin-replay-today")
                            check("    its replay can be queued, and says when it starts",
                                  rb.count() == 1 and f"Queue re-run of generation {want}" in text(rb)
                                  and f"starts after generation {busy_gen}" in job_txt, job_txt[-120:])
                            pj.wait_for_selector("#lin-plan li", timeout=60000)
                            check("    it lists what an exact replay checks", pj.locator("#lin-plan li").count() >= 4,
                                  text(pj.locator("#lin-plan"))[:120])
                            exact = text(pj.locator("#lin-plan .rp-h")).startswith("Exact reproduction:")
                            check("    other code is offered only when the run's own can't be used",
                                  (not rt.is_visible()) if exact else
                                  (rt.is_visible() and "not this run's code" in text(rt)), text(rt)[:90])
                        check("    the replaying generation is marked", pj.locator(f'.genchip.replaying[data-gen="{busy_gen}"]').count() == 1)
                        pj.close()
                    else:
                        skip("a picked generation while a replay runs", "the lineage keeps no per-generation output to open")
                    mg = pg.locator(".lbseg button[data-mode=multigen]:not([disabled])")
                    if mg.count():
                        mg.click()
                        hash_to(pg, "#cell")
                        pg.wait_for_timeout(10000)
                        check("  Multigeneration: the whole cell across generations", pg.locator("[id^=cell-lin-] svg").count() > 0)
                        chain = pg.locator(".lbchain")
                        if chain.count():                 # a run that continues from others
                            chain.click()
                            pg.wait_for_timeout(15000)
                            check("  whole lineage: drawn through every run it continues from",
                                  "chain=1" in pg.url and pg.locator("[id^=cell-lin-] svg").count() > 0, pg.url[-60:])
                            pg.locator(".lbchain").click()
                            pg.wait_for_timeout(3000)
                    else:
                        skip("Multigeneration", "not offered for this run")
                    ms = pg.locator(".lbseg button[data-mode=multiseed]:not([disabled])")
                    if ms.count():
                        hash_to(pg, "#id=PD03831")
                        ms.click()
                        pg.wait_for_timeout(15000)
                        check("  Multiseed: the seeds and their table", pg.locator("#run-lin .ax-stats tbody tr").count() > 0)
                    else:
                        skip("Multiseed", "this lineage has one seed")
                    if pg.locator("#lb-vs").count():
                        pg.locator("#lb-vs").click()
                        pg.wait_for_timeout(3000)
                        items = pg.locator("#lb-vs-dd .dm-item[data-path]")
                        if items.count():
                            items.first.click()
                            pg.wait_for_timeout(15000)
                            # the compared run's lines (keyed "B|<lineage>") and its row in the legend above the chart
                            check("  Compare with a variant: drawn beside it",
                                  pg.locator("#run-lin path[data-key^='B|'], [id^=cell-lin-] path[data-key^='B|']").count() > 0
                                  and pg.locator(".lc-pick .sp-row").count() >= 2)
                        else:
                            skip("Compare with a variant", "no other variant")
                    pg.close()

            browser.close()
        check("no page errors", not errors, "; ".join(errors[:4]))
    finally:
        srv.terminate()
        try:
            srv.wait(10)
        except subprocess.TimeoutExpired:
            srv.kill()
        log.close()
    failed = [n for n, ok, _ in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(failed)} passed, {len(failed)} failed" + (f": {', '.join(failed)}" if failed else ""))
    print(f"(log and temporary files: {tmp})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
