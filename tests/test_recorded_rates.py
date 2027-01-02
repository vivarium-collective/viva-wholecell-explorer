"""Reaction fluxes a run's recorder kept in a file of its own (``reaction_fluxes.npz``) are shown in the run's own unit, never
called unrecorded, and never set beside another unit; a molecule the run's list does not name keeps its reactions' rates; and a
run in which nothing binds transcription factors to promoters says so instead of giving 0 bound copies."""
from __future__ import annotations

from types import SimpleNamespace as NS

import numpy as np
import pytest

from test_page_code import browser, run  # noqa: F401
from viva_wholecell_explorer import ask_routes, catalog, regulation, run_view, server

UNIT = "mmol/gDW/h"
STOICH = {"R1": {"a[c]": -1.0, "b[c]": 2.0}, "R2": {"b[c]": -1.0}, "R3": {"b[c]": 1.0, "c[c]": -1.0}}
FLUX = np.array([[3.0, 5.0, 1.0], [-2.0, 2.0, -6.0], [0.0, 0.0, 0.0]], dtype=np.float32)      # R2: on the whole, backwards


def _index():
    entry = lambda m: {"kind": "metabolite", "in_model": True, "name": m, "compartments": [{"species": f"{m}[c]", "tag": "c"}]}  # noqa: E731
    return NS(entries={m: entry(m) for m in "abc"}, meta={"sim_data_sha256": "m", "compartments": {"c": "cytosol"}}, compartment_checks=lambda r: [],
              reactions={r: {"type": "metabolic", "stoich": s, "catalysts": [], "reversible": True} for r, s in STOICH.items()},
              reaction_text=lambda r: r, moves=lambda r: [], crossing=lambda r: None)


@pytest.fixture
def kept(tmp_path):
    """A run that kept its fluxes in its own unit; ``kept(flux)`` writes them."""
    def write(flux=FLUX):
        np.savez(tmp_path / run_view.ReactionFluxes.FILE, rxn_ids=np.array(list(STOICH)), flux_t=flux, row_time=np.arange(flux.shape[1]) * 60.0, unit=np.array(UNIT))
        return NS(name="own", dir=tmp_path, meta={"sim_data_sha256": "m"})
    return write


def test_the_mean_and_each_step_are_the_recorded_ones(kept):
    own = run_view.RecordedRates(kept())
    assert own.unit == UNIT and own.mean == {r: pytest.approx(float(v)) for r, v in zip(STOICH, FLUX.mean(axis=1))}
    assert own.series("R2")["rate"] == FLUX[1].tolist() and own.series("R2")["unit"] == UNIT and own.series("none") is None
    st = own.stats("R2")
    assert st["peak"] == FLUX[1][np.argmax(np.abs(FLUX[1]))] and st["turnovers"] is None          # a sum of mmol/gDW/h over steps is no number of reactions
    assert own.ran == {"R1": True, "R2": True, "R3": False}


def test_a_step_without_a_flux_is_left_out_and_said(kept):
    flux = FLUX.copy()
    flux[0, 1] = flux[1, :] = np.nan
    own = run_view.RecordedRates(kept(flux))
    assert own.mean["R1"] == pytest.approx(float(FLUX[0, [0, 2]].mean())) and own.mean["R2"] is None
    assert own.stats("R1")["missing"] == 1 and own.stats("R2")["mean"] is None
    _, rows, _, _ = catalog.reactions(_index(), {}, None, own)
    by = {r["id"]: r for r in rows}
    assert "1 not recorded" in by["R1"]["notes"]["rate"] and by["R2"]["rate"] is None and by["R2"]["ran"] is None and by["R3"]["ran"] is False
    _, rows, _, _ = catalog.metabolites(_index(), None, None, None, own)
    assert all(r["made"] is None and "not recorded at every" in r["notes"]["made"] for r in rows if r["id"] in "ab")


def test_the_lists_give_them_with_their_unit_and_lack_nothing(kept):
    own = run_view.RecordedRates(kept())
    h = NS(index=_index())
    got = server.Handler._with_lacking(h, "reactions", catalog.reactions(_index(), {}, None, own))
    assert got[3]["lacks"] == [] and (got[3]["ran"], got[3]["metabolic"]) == (2, 3) and got[0][-1]["label"] == f"Mean net flux ({UNIT})"
    cols, rows, _, _ = catalog.metabolites(_index(), None, None, None, own)
    assert [c["label"] for c in cols if c["key"] in ("made", "used")] == [f"FBA production ({UNIT})", f"FBA consumption ({UNIT})"]
    mean, by = dict(zip(STOICH, FLUX.mean(axis=1).astype(float))), {r["id"]: r for r in rows}
    for m in "abc":
        parts = [s[f"{m}[c]"] * mean[r] for r, s in STOICH.items() if f"{m}[c]" in s]
        assert by[m]["made"] == pytest.approx(sum(x for x in parts if x > 0)) and by[m]["used"] == pytest.approx(-sum(x for x in parts if x < 0))


def test_rates_in_two_units_are_not_set_side_by_side(kept):
    own = catalog.reactions(_index(), {}, None, run_view.RecordedRates(kept()))
    per_s = ([dict(c, unit=None) if c["key"] == "rate" else c for c in own[0]], *own[1:])
    assert catalog.overlay_model_run(own, per_s, "other", "r") is own
    assert catalog.overlay_model_run(own, own, "other", "r") is not own                   # the same unit: paired
    h = NS(_other_rows=lambda k, q: (per_s, "r"))
    said = server.Handler._vs_run_columns(h, "reactions", {"vsmodel": "m", "vsrun": "r"}, own, "own")[3]
    assert said["vs_run_wanted"] == "other_unit" and said["vs_units"] == [own[0][-1]["label"]]


def test_columns_left_out_for_their_unit_are_named_when_others_pair():
    def built(unit):
        cols = [catalog.col("name", "Name", "link"), catalog.col("start", "Start of run", "num", True), dict(catalog.col("made", f"Made ({unit})", "num", True), unit=unit)]
        return cols, [{"id": "a", "vs_match": "a", "vs_ids": ["a"], "start": 1, "made": 2.0}], [], {"vs_other": "other"}
    say = lambda mine, other: server.Handler._vs_run_columns(NS(_other_rows=lambda k, q: (built(other), "r")), "metabolites", {"vsmodel": "m", "vsrun": "r"}, built(mine), "own")  # noqa: E731
    cols, rows, _, said = say("per s", UNIT)
    assert said["vs_paired"] == 1 and said["vs_units"] == [f"Made ({UNIT})"] and rows[0]["vs_start"] == 1
    assert "vs_made" not in {c["key"] for c in cols}
    assert "vs_units" not in say(UNIT, UNIT)[3] and say(UNIT, UNIT)[3]["vs_paired"] == 2          # the same unit: paired, nothing to say


def _handler(r):
    h = NS(catalog=None, index=_index(), _run=lambda qs: r, _own_cache={})
    h._rates_for, h._own_rates = (lambda qs, out: server.Handler._rates_for(h, qs, out)), (lambda x, out: server.Handler._own_rates(h, x, out))
    h.index.reaction = lambda rid: dict(h.index.reactions[rid], id=rid)
    return h


def test_the_server_does_not_call_them_unrecorded(kept):
    r, out = kept(), {}
    h = _handler(r)
    assert h._rates_for({}, out) == (None, r) and out == {"run": "own"}
    assert h._own_rates(r, out).unit == UNIT and "rate_error" not in out
    assert UNIT in ask_routes._rate(h, r, "R1") and "no rate series" not in ask_routes._rate(h, r, "R1")
    (r.dir / run_view.ReactionFluxes.FILE).write_bytes(b"not a flux file")
    h._own_cache.clear()
    assert h._own_rates(r, out) is None and out["rate_error"] and not out["rate_not_recorded"]          # there, but unreadable
    (r.dir / run_view.ReactionFluxes.FILE).unlink()
    out = {}
    h._rates_for({}, out)
    assert out["rate_not_recorded"] is True and h._own_rates(r, {}) is None


def test_a_reactions_page_gives_the_runs_own_unit(run):  # noqa: F811
    got = run("""const s = {time: [0, 60], rate: [-0.81334, -0.81334], unit: "mmol/gDW/h", reversible: true};
      const d = {run: "r1", series: s, stats: {mean: -0.81334, peak: -0.81334, turnovers: null, active_frac: 1, n_ticks: 2},
        reaction: {id: "R", type: "metabolic", stoich: {}, catalysts: [], checks: []}, participants: [], enzymes: []};
      equation = () => ""; movesHTML = () => ""; checksHTML = () => "";
      const x = document.createElement("div"); x.innerHTML = reactionCards(d, "R", "").html;
      return [...x.querySelectorAll(".fact .v"), x.querySelector('[data-card="rate"]'), x.querySelector('[data-card="molecules"]')].map((e) => e.textContent.replace(/\\s+/g, " ").trim());""")
    assert got[0] == f"0.813 {UNIT}" and got[2] == f"0.813 {UNIT}" and len(got) == 5          # no total over the steps
    assert UNIT in got[3] and not any("reactions/s" in t or "Share" in t for t in got)


def _rates(stoich, flux):
    """MetabolismFluxes and ReactionRates as far as the list reads them, for molecules ``a`` and ``b`` (``c`` is not in the run's list)."""
    at = {"a[c]": 0, "b[c]": 1}
    rows = [(at[s], j, c) for j, r in enumerate(stoich) for s, c in stoich[r].items() if s in at]
    sp, rx, co = (np.array(x) for x in zip(*rows))
    mf = NS(s_species=sp, s_rxn=rx, s_coeff=co, rxn_ids=list(stoich), flux_t=flux, idle=None)
    rates = run_view.ReactionRates.__new__(run_view.ReactionRates)
    rates._mf, rates._rows, rates._inv, rates._ran = mf, np.arange(flux.shape[1]), np.ones(flux.shape[1]), np.ones(flux.shape[1], bool)
    rates.of_steps, rates.steps = flux.shape[1], {r: flux.shape[1] for r in stoich}
    rates.rate = {r: float(v) for r, v in zip(stoich, flux.mean(axis=1))}
    return mf, rates, NS(species_index=at, repeated_ids={}, meta={})


def test_a_molecule_missing_from_the_runs_list_keeps_its_reactions_rates(monkeypatch):
    monkeypatch.setattr(catalog, "bulk_change", lambda r: {"a[c]": (1, 2), "b[c]": (1, 2)})
    monkeypatch.setattr(catalog, "start_help", lambda r: "")
    flux = np.array([[3.0, 5.0], [2.0, 2.0], [4.0, 8.0]])
    mf, rates, r = _rates(STOICH, flux)
    by = {x["id"]: x for x in catalog.metabolites(_index(), r, mf, rates, None, lambda: STOICH)[1]}
    assert by["c"]["start"] is None and by["c"]["no_count"]                               # its count is not recorded
    assert (by["c"]["made"], by["c"]["used"]) == (0.0, pytest.approx(float(flux[2].mean())))      # its rates are
    assert by["b"]["made"] == pytest.approx(2 * float(flux[0].mean()) + float(flux[2].mean()))
    lost = {x["id"]: x for x in catalog.metabolites(_index(), r, mf, rates, None, dict)[1]}["c"]
    assert lost["made"] is None and lost["notes"]["made"].startswith("not worked out")      # no reaction table: said, no 0


def test_the_list_says_a_rate_was_not_worked_out(run):  # noqa: F811
    got = run("""const t = (k, r) => { const x = document.createElement("tr"); x.innerHTML = browseCell0({key: k, kind: "num"}, r); return [x.textContent, x.firstChild.title]; };
      return [t("made", {made: null, no_count: true, notes: {made: "not worked out: why"}}), t("start", {start: null, no_count: true}), t("made", {made: 5, no_total: "x"})];""")
    assert got == [["not worked out", "not worked out: why"], ["not recorded", ""], ["5", ""]]


def _tf_run(writers):
    return NS(writers=[{"path": w} for w in writers], times=np.arange(3.0), meta={}, bulk_counts=lambda s: np.array([5.0, 6.0, 7.0]),
              writer_delta=lambda s, w: np.array([1.0, 2.0, 3.0]) if w in writers else None, unique_counts=lambda u: None)


def _series(r):
    s = regulation.ExpressionSeries.__new__(regulation.ExpressionSeries)
    s.run, s.times, s.a = r, r.times, {}
    s.reg = {"tfs": [{"id": "T", "index": 0, "species": "T[c]"}], "membership": {"T": [["T[c]", 1.0]]}, "machinery": {}, "tf_parts": {"T": [[0, 1.0]]}}
    return s


def test_no_binding_process_is_not_zero_bound_copies(monkeypatch):
    monkeypatch.setattr(run_view, "declared", lambda r: {"promoter_moves": None})
    s = _series(_tf_run(["transcription"]))
    assert s.bound_per_tick(0) is None
    got = s.tf_bound(0, 2)
    assert got["no_binding"] is True and got["mean"] is None and got["max"] is None
    total, _ = s.protein_total("T")
    assert total.tolist() == [5.0, 6.0, 7.0] and s.not_counted("T") == []                 # no such place: the total is whole
    cols, _, _, summary = catalog.tfs(NS(entries={}), {"tfs": [{"id": "T", "index": 0, "targets": []}]}, s, binds=False)
    assert summary["no_binding"] and not any(c["run"] for c in cols)
    h = NS(index=NS(reactions={}))
    assert server.Handler._with_lacking(h, "tfs", (cols, [{"id": "T"}], [], summary))[3]["lacks"] == []


def test_what_is_not_known_to_have_no_binding_is_as_before(monkeypatch):
    monkeypatch.setattr(run_view, "declared", lambda r: {"promoter_moves": None})
    both = _series(_tf_run(["ecoli-tf-binding", "ecoli-tf-unbinding"]))
    assert both.bound_per_tick(0) is not None and "no_binding" not in both.tf_bound(0, 2)
    assert regulation.binds_promoters(_tf_run([])) is True                               # changes by process not recorded: a place not counted
    assert _series(_tf_run([])).protein_total("T")[0] is None
    monkeypatch.setattr(run_view, "declared", lambda r: {})
    assert regulation.binds_promoters(_tf_run(["x"])) is True                            # the model is not at hand to say


def test_the_pages_say_that_nothing_binds(run):  # noqa: F811
    got = run("""const x = document.createElement("div");
      x.innerHTML = tfPanel({tf: {name: "T", gene: "t", type_label: "always active", n_targets: 0, represses: 0, activates: 0, targets: [], listed_unfitted: [], run: {no_binding: true, mean: null}}});
      return [x.querySelector("#tf-nobinding").textContent, x.textContent.includes("promoter-bound copies")];""")
    assert got == ["No promoter occupancy to show: no process in this run binds transcription factors to promoters.", False]


@pytest.mark.parametrize("asked, known, kept", [("o@main", True, True), ("gone@main", True, False), ("o@main", False, False)])
def test_a_links_comparison_is_in_the_first_list_drawn(browser, asked, known, kept):  # noqa: F811
    """However late the models to compare with are read; one that is not there, or cannot be read, does not hold the page up."""
    from urllib.parse import parse_qs, urlparse

    from test_page_code import PAGE
    context, late, lists = browser.new_context(), [], []
    p = context.new_page()

    def answer(route):
        u = urlparse(route.request.url)
        if u.netloc != "explorer.test":
            return route.abort()
        if u.path == "/":
            return route.fulfill(content_type="text/html", body=PAGE.read_text(encoding="utf-8"))
        if u.path == "/api/models":
            return late.append(route)
        if u.path == "/api/catalog" and parse_qs(u.query).get("kind") == ["reactions"]:
            lists.append(parse_qs(u.query).get("vsmodel"))
        route.fulfill(json={"/api/runs": {"runs": [{"name": "r1"}]}, "/api/meta": {"compare_models": ["o@main"], "git_commit": "c", "sim_data_sha256": "s", "model_repo": "m", "cache_dir": "/c"}}.get(u.path, {}))
    p.route("**/*", answer)
    try:
        p.goto(f"http://explorer.test/?run=r1&vsmodel={asked}&vsrun=r2#browse=reactions", wait_until="domcontentloaded")
        for _ in range(100):
            if late:
                break
            p.wait_for_timeout(50)
        p.wait_for_timeout(400)                                  # time enough to draw the list too early
        assert late and lists == []
        for r in late:
            r.fulfill(json={"model": {"key": "this", "name": "m"}, "compare": [{"key": "o@main", "name": "o"}]}) if known else r.fulfill(status=500, body="no")
        for _ in range(100):
            if lists:
                break
            p.wait_for_timeout(50)
        assert lists and lists[0] == ([asked] if kept else None)
    finally:
        context.close()
