"""The page's own code (static/index.html), run in a headless browser with no server: signs, units, times, names and which
thing is matched to which, each on a small made-up reply worked out by hand. Needs no model; needs a browser
(``pip install playwright``, ``playwright install chromium``)."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

pw_api = pytest.importorskip("playwright.sync_api", reason="needs Playwright (pip install playwright)")

PAGE = Path(__file__).resolve().parents[1] / "src" / "viva_wholecell_explorer" / "static" / "index.html"


@pytest.fixture(scope="module")
def browser():
    with pw_api.sync_playwright() as pw:
        b, why = None, []
        for channel in (None, "chrome"):            # Playwright's Chromium (CI), else the installed Chrome
            try:
                b = pw.chromium.launch(channel=channel, headless=True)
                break
            except Exception as e:                  # noqa: BLE001 -- try the next, then say why neither started
                why.append(f"{channel or 'chromium'}: {str(e).splitlines()[0][:120]}")
        if b is None:
            pytest.skip("no browser: " + "; ".join(why) + " (playwright install chromium)")
        yield b
        b.close()


@pytest.fixture
def run(browser):
    """run(js): what ``js`` (the body of an async function) returns, in the page. The page's functions are its globals;
    a test replaces the ones that ask a server or draw."""
    context = browser.new_context()
    p = context.new_page()

    def answer(route):
        if route.request.url == "http://explorer.test/":
            route.fulfill(content_type="text/html", body=PAGE.read_text(encoding="utf-8"))
        elif "explorer.test/api/" in route.request.url:
            route.fulfill(json={})
        else:
            route.abort()                           # fonts and formulas from the web: not needed
    p.route("**/*", answer)
    p.goto("http://explorer.test/", wait_until="domcontentloaded")
    yield lambda js: p.evaluate(f"async () => {{ {js} }}")
    context.close()


#: replaces fetch by one reply, whatever is asked
REPLY = "window.fetch = async () => ({ok: true, status: 200, json: async () => D});"


# ---- numbers and units -----------------------------------------------------------------------------------------

def test_a_concentration_is_written_in_the_unit_it_is_scaled_to(run):
    got = run("return [0.5, 2.5e-3, 2.5e-6, 2.5e-9, null].map((x) => concTxt(x));")
    assert got == ["0.5 M", "2.5 mM", "2.5 µM", "2.5 nM", "—"]


def test_a_small_chart_draws_every_recorded_step_at_its_time_and_leaves_gaps(run):
    got = run("""
      const host = document.createElement("div"); document.body.append(host);
      const steps = Array.from({length: 2000}, (_, i) => i % 7), time = steps.map((_, i) => i < 1000 ? i : 2 * i - 1000);
      steps[5] = null; drawSpark(host, {steps}, time, "count");
      const d = host.querySelectorAll("path")[1].getAttribute("d");
      return {points: d.match(/[ML]/g).length, lines: d.match(/M/g).length, middle: +d.match(/[ML][^ML]+/g)[999].slice(1).split(",")[0], end: time[1999], label: host.querySelector(".lab").textContent};""")
    assert (got["points"], got["lines"]) == (1999, 2)                                # one step not recorded: a gap
    assert got["middle"] == pytest.approx(1000 * 1000 / got["end"], abs=0.1)         # by time, not by number
    assert "average" not in got["label"]


def test_a_tiny_chart_of_a_reaction_draws_every_recorded_step(run):
    assert run("""
      const host = document.createElement("div"); document.body.append(host); drawMini(host, Array.from({length: 2528}, (_, i) => i % 5), "--made");
      return host.querySelector("path").getAttribute("d").match(/[ML]/g).length;""") == 2528


def test_a_transcription_units_bins_start_at_their_time_and_are_given_per_minute(run):
    got = run("""
      const r = {initiations: {t0: 100, t1: 220, values: [4, null, 6]}, finished: {t0: 100, t1: 220, values: [2, 0, 1]}, initiations_total: 10};
      let drawn; tuExpression = async () => r; tuTicks = async () => null; drawEach = (el, time, lines) => { drawn = {time, lines: lines.map((l) => [l.name, l.v])}; };
      const host = document.createElement("div"); document.body.append(host); await drawTuTx(host, "r"); return drawn;""")
    assert got["time"] == [100, 140, 180]                                          # three bins of 40 s
    assert got["lines"] == [["initiated", [6, None, 9]], ["completed", [3, 0, 1.5]]]


@pytest.mark.parametrize("per, unit", [("um3", "counts/µm³"), ("cell", "counts per cell")])
def test_a_contribution_is_in_the_unit_that_was_compared(run, per, unit):
    html = run(f"""return ctrBody({{per: "{per}", contrasts: [{{from: {{name: "a", value: 1}}, to: {{name: "b", value: 3}}, difference: 2,
        terms: [{{key: "t", label: "made", value: 2}}]}}]}}, 0);""")
    assert f'<span class="cat">{unit}</span>' in html


def test_the_last_minutes_sum_is_blank_while_a_step_in_it_was_not_recorded(run):
    got = run("PLAYER.meta = {time: [0, 20, 40, 60, 80, 100]}; return plLastMinute({events: [1, null, 2, 3, 4, 5]});")
    assert got["sums"] == [1, None, None, None, 9, 12]                             # each over the 60 s before it
    assert got["top"] == 12


# ---- which side, which way -------------------------------------------------------------------------------------

def test_a_gene_is_higher_in_the_run_that_has_more_of_it(run):
    got = run("""GN.run = "mine"; GN.cmp = "other"; const names = {mine: labelOf("mine"), other: labelOf("other")};
      return [names, [1, -2, 0, Infinity].map((lr) => gnTimes({lr})), gnTimes({lr: 3, few: true})];""")
    names, says, few = got
    assert names["mine"] != names["other"]
    assert says == [f"2× higher in {names['other']}", f"4× lower in {names['other']}", "the same", f"only in {names['other']}"]
    assert few.startswith("under ")


def test_what_goes_into_the_cell_is_uptake_and_what_goes_out_secretion(run):
    got = run("""const el = document.createElement("div"); el.id = "mm-side"; document.body.append(el);
      Object.assign(MM, {i: 1, jB: null, sel: null, R: [], d: {unit: "", title: "", coverage: {}, off: [], members: {}, flux: {},
        exchange: [{id: "GLC[p]", series: [0, 50]}, {id: "ACET[p]", series: [0, -20]}, {id: "NONE[p]", series: [9, 0]}]}});
      mmSide(true); return [...el.querySelectorAll("li")].map((x) => x.innerText.replace(/\\s+/g, " ").trim());""")
    assert got == ["GLC[p] uptake 50", "ACET[p] secretion 20"]                     # molecules per time step, into the cell positive


def test_the_maps_difference_is_the_compared_run_less_this_one(run):
    got = run("""MM.d = {flux: {R: [1, 5, null, 2]}}; MM.dB = {flux: {R: [4, 3]}}; MM.jB = [0, 1, 1, -1];
      return [0, 1, 2, 3].map((i) => mmDiffAt("R", i));""")
    assert got == [{"va": 1, "vb": 4, "gap": 3}, {"va": 5, "vb": 3, "gap": -2}, {"va": None, "vb": 3, "gap": None}, {"va": 2, "vb": None, "gap": None}]


def test_past_the_end_of_the_compared_run_the_map_has_nothing_to_compare(run):
    got = run("""MM.d = {time: [0, 10, 20, 30, 40], drawing: {reactions: [], nodes: {}}, flux: {}}; MM.dB = {time: [0, 10, 20], flux: {}}; MM.side = "diff";
      try { mmDraw(); } catch (e) { /* there is no drawing here to fill */ } return MM.jB;""")
    assert got == [0, 1, 2, -1, -1]


def test_a_networks_difference_reads_each_run_at_the_reactions_own_place(run):
    got = run("""MN.i = 0; MN.at = new Map([["R1", 0], ["R2", 1]]); MN.rows = new Map([[0, [10, 20]]]);
      MN.B = {j: [0], at: new Map([["R2", 0], ["R1", 1]]), rows: new Map([[0, [7, 3]]])}; return ["R1", "R2"].map((r) => mnPair(r));""")
    assert got == [{"va": 10, "vb": 3, "gap": -7}, {"va": 20, "vb": 7, "gap": -13}]


def test_a_change_that_was_tested_is_marked_only_when_significant(run):
    got = run("""const r = (change) => ({here: {mean: 8}, there: {mean: 1}, scale: "ratio", change});
      return [{status: "tested", called: true, estimate: 1.2}, {status: "tested", called: false, estimate: 8}, {status: "n1", estimate: 8}, {status: "n1", estimate: 1.5}]
        .map((c) => cmpMarked(r(c)));""")
    assert got == [True, False, True, False]


# ---- the right thing, by the right name ------------------------------------------------------------------------

def test_a_molecule_is_paired_with_its_own_compartments_form_or_the_only_one(run):
    got = run("""const d = (...x) => ({species: x.map((species) => ({species}))}), of = (d, s) => { const x = pairSpecies(d, {species: s}); return x && x.species; };
      return [of(d("a[p]", "a[c]"), "A[c]"), of(d("a[p]"), "A[c]"), of(d("a[p]", "a[e]"), "A[c]")];""")
    assert got == ["a[c]", "a[p]", None]                                           # two other places: neither is chosen


def test_a_panel_compares_the_same_generation_or_says_it_was_not_replayed(run):
    ask = """VIEW.mode = "multigen"; VIEW.vs = {path: "B", label: "other"};
      const L = {A: {gens: [{gen: 1}, {gen: 2}]}, B: {gens: [{gen: 1}, {gen: 2}], replays: REPLAYS}}; lineageInfo = async (d) => L[d];
      runState.run = "x"; runState.runs = [{name: "x", recorded: {lineage: "A", generation: 2}}, {name: "b1"}, {name: "b2"}]; return await panelCompare();"""
    assert run(ask.replace("REPLAYS", '[{generation: 1, name: "b1"}, {generation: 2, name: "b2"}]')) == {"name": "b2"}
    none = run(ask.replace("REPLAYS", '[{generation: 1, name: "b1"}]'))
    assert none["name"] is None and "Generation 2 of other not replayed" in none["why"]


def test_a_generation_begins_where_the_ones_before_it_end(run):
    ask = """VIEW.mode = "multigen"; const cur = {name: "x", recorded: {generation: 3}}; runState.runs = [cur]; runLineageDir = () => "A";
      lineageGenRun = async (L, g) => "run" + g; lineageInfo = async () => ({gens: [{gen: 1, duration_min: 40}, {gen: 2, duration_min: SECOND}, {gen: 3, duration_min: 90}]});
      return await plLineage("x");"""
    assert run(ask.replace("SECOND", "50"))["startS"] == 90 * 60
    assert run(ask.replace("SECOND", "null"))["startS"] is None


def test_a_start_that_rests_on_a_summarys_length_says_so(run):
    ask = """const t = [0, 60]; return tickTime(t, 1, null, {startS: 600, first: 1, told: TOLD}).title;"""
    assert "generation 2 from the run's summary" in run(ask.replace("TOLD", "[2]"))
    assert "summary" not in run(ask.replace("TOLD", "[]"))


def test_a_molecules_first_number_says_which_count_it_is(run):
    got = run("""const s = {initial: 0, final: 40, count: [0, 133, 40], time: [0, 0, 1]};
      return [fromTo(s), firstCount(s), fromTo(s, true), firstCount({...s, count: [133, 133, 40], initial: 133})];""")
    assert got[0] == "before the first step → end: 0 → 40" and "133 at the first recorded step (0 s)" in got[1]
    assert got[2] == "first recorded step → end: 0 → 40" and got[3] == ""


def test_the_heatmaps_rows_are_read_at_their_own_place_after_ordering(run):
    got = run("""gMatch = () => true; gCluster = () => [2, 0, 1]; GROUPS.f = {n: 10, rank: "effect"};
      const res = {contrasts: [{tested: true}], heat: {rows: [5, 6, 7], lfc: [[1], [2], [3]]}, lfc: [{5: 1, 6: 3, 7: 2}], q: [{5: .01, 6: .01, 7: .01}], differs: [{5: 1, 6: 1, 7: 1}], status: [{5: "tested", 6: "tested", 7: "tested"}]};
      const g = gTop(res); return [g.rows, g.at];""")
    rows, at = got
    assert rows == [5, 6, 7] and at == [0, 1, 2]                                   # by effect 6, 7, 5; then third, first, second
    assert [[5, 6, 7][k] for k in at] == rows


def test_a_factors_fold_change_on_a_unit_is_its_own_not_another_factors(run):
    got = run("""const D = {length: 1000, sites: {}, genes: [{id: "g", start: 1, end: 50, forward: true}],
        units: [{id: "u1", start: 1, end: 50, forward: true, genes: [0], tfs: [[0, 2.5], [1, 0.25]]}, {id: "u2", start: 400, end: 450, forward: true, genes: [], tfs: [[1, 4]]}],
        tfs: [{id: "t0", name: "t0"}, {id: "t1", name: "t1"}]};""" + REPLY + """
      history.replaceState(null, "", "#genome"); GN.d = null; try { await showGenome(); } catch (e) { /* what it draws is not asked here */ }
      return GN.d.tfs.map((t) => t.units.map((u, k) => [u.id, t.folds[k]]));""")
    assert got == [[["u1", 2.5]], [["u1", 0.25], ["u2", 4]]]


def test_a_mediums_page_shows_the_runs_exchange_only_beside_the_runs_own_medium(run):
    ask = """const D = {medium: "MEDIUM", run: "r", run_media: ["rich"], media_ids: ["rich", "poor"], conditions: [], tf_conditions: [], composition: [{id: "GLC", name: "glucose", mM: 22}],
        exchange: [{id: "GLC", name: "glucose", species: "GLC[p]", mean: -9.5, lo: -10, hi: -9}]};""" + REPLY + """
      await showMedia("MEDIUM"); return content.innerText;"""
    assert "−9.50" in run(ask.replace("MEDIUM", "rich"))
    other = run(ask.replace("MEDIUM", "poor"))
    assert "−9.50" not in other and "Not the run's medium" in other


def test_ribosomes_that_end_are_not_labelled_as_going_on(run):
    got = run("""let parts; RIBO.r = Promise.resolve({series: {}, means: {}, hist: [10, 20], hist_continuing: [9, 15]}); drawLines = () => {};
      drawHistBars = (el, h, opt) => { parts = opt.parts.map((p) => [p.name, p.v]); };
      const sec = document.createElement("section"); document.body.append(sec); await drawRiboElongation(sec, "r"); return parts;""")
    assert got == [["non-terminating", [9, 15]], ["terminating", [1, 5]]]


def test_only_reactions_the_flux_solver_targets_are_counted_as_targets(run):
    got = run("""const box = document.createElement("div"); box.innerHTML = '<h2 id="rx-title"></h2><div id="rx"></div>'; document.body.append(box);
      const r = (id, used_in_fba) => ({id, type: "metabolic", type_label: "metabolic", role: "consumes", catalysts: [], kinetics: {rows: [{}], used_in_fba, disabled: false}});
      Object.assign(rx, {all: [r("A", true), r("B", false), r("C", false)], removed: [], kin: null, role: null, type: null, text: "", shown: 30});
      equation = () => ""; checksHTML = () => ""; rxExtra = () => ""; renderReactions();
      return [...box.querySelectorAll('[data-k="kin"]')].map((b) => [b.dataset.v, b.querySelector(".n").textContent]);""")
    assert got == [["lit", "3"], ["fba", "1"]]


@pytest.mark.parametrize("m, shown, said", [
    ({"translation_efficiency": 2.5, "te_percentile": 0.996, "te_ranked": 1200, "te_source": {"kind": "measured"}},
     "2.5 (99th percentile)", "relative efficiency 2.5; higher than 99% of the 1,200 proteins with a measured efficiency"),
    ({"translation_efficiency": 1.5, "te_percentile": None, "te_ranked": 1200, "te_source": {"kind": "default (mean of measured)"}},
     "1.5 (not measured: average used)", "relative efficiency 1.5; not measured, so the model starts from the average of the measured ones"),
    ({"translation_efficiency": 1.5, "te_percentile": None, "te_ranked": 0, "te_source": None}, "1.5", "relative efficiency 1.5"),
    ({"translation_efficiency": None, "te_percentile": None}, None, None)])
def test_an_efficiency_is_shown_with_its_place_only_where_it_was_measured(run, m, shown, said):
    got = run(f"""const host = document.createElement("dl"); host.innerHTML = effRow({json.dumps(m)});
      const dd = host.querySelector("dd"); if (!dd) return [null, null];
      dd.querySelectorAll("button").forEach((b) => b.remove()); return [dd.textContent.trim(), dd.title];""")
    assert got == [shown, said]


def test_a_missing_source_is_said_and_no_source_at_all_is_not(run):
    got = run("""const t = (p) => { const d = document.createElement("div"); d.innerHTML = srcBtn(p); return [d.textContent.trim(), d.querySelectorAll("button").length]; };
      return [t({missing: true}), t(null), t({what: "x"})];""")
    assert got == [["no source given", 0], ["", 0], ["source", 1]]


def test_what_a_run_did_not_record_asks_for_a_replay_only_where_one_can_give_it(run):
    got = run("""runState.runs = [{name: "r"}, {name: "g", recorded: {generation: 4, lineage: "/l", kept: "full history"}}];
      const t = (n) => { const d = document.createElement("div"); d.innerHTML = notRecordedHTML(n, "Reaction fluxes"); return [/Replay required/.test(d.textContent), /Reaction fluxes not recorded in this run/.test(d.textContent)]; };
      return [t("r"), t("g"), constGap({missing: 100, steps: 541}), constGap({missing: 0, steps: 541}), constGap({})];""")
    assert got == [[False, True], [True, False], "; no value at 100 of 541 time steps", "", ""]


def test_a_mean_in_the_results_table_is_whole_from_1000_and_four_digits_below(run):
    values = [4056123.4, 209583.4, 3292.4, 999.96, 12.3456, 0.00123456, 0]
    want = [f"{round(v):,}" if v >= 1000 else float(f"{v:.4g}") for v in values]
    got = run(f"return {json.dumps(values)}.map(gMean)")
    assert [g if isinstance(w, str) else float(g) for g, w in zip(got, want)] == want
