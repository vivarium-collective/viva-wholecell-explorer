"""A reaction whose rate was not recorded at some steps: its mean is over the steps that recorded it, in both directions,
and says so; no total over the run is given; one direction is never shown as the net; and it is never a 0. The step
before metabolism first ran is no gap. On small made-up recordings worked out by hand. Needs no model."""
from types import SimpleNamespace as NS

import numpy as np
import pyarrow as pa
import pytest

from viva_wholecell_explorer import catalog, contribution_steps, metabolism_routes, network, run_view, server

from server_parts import handler
from test_page_code import browser, run as page  # noqa: F401 -- fixtures

NAN = float("nan")
L = "listeners__"
#: R turns A into B and back; S makes A. Each step's list: R, R (reverse), S
STEPS = [[], [4, 1, 2], [6, 1, 2], [8, 1, 2], [2, 3, 2]]              # the first: metabolism had not run yet
STOICH = {"R": {"A[c]": -1, "B[c]": 1}, "R (reverse)": {"A[c]": 1, "B[c]": -1}, "S": {"A[c]": 1}}


def _rec(tmp_path, monkeypatch, steps=STEPS, name="rec", exchange=None):
    d = tmp_path / name
    d.mkdir()
    n = len(steps)
    t = pa.table({"global_time": np.arange(float(n)), L + "fba_results__reaction_fluxes": pa.array(steps, pa.list_(pa.float64())),
                  L + "enzyme_kinetics__counts_to_molar": [0.5] * n,
                  L + "fba_results__external_exchange_fluxes": exchange or [[] if s == [] else [-1.0] for s in steps],
                  L + "fba_results__coefficient": [1800.0] * n, L + "fba_results__media_id": ["m"] * n})
    monkeypatch.setattr(run_view, "history_table", lambda run, cols: t)
    monkeypatch.setattr(run_view, "model_facts", lambda run: {"metabolism": {"reaction_stoich": STOICH, "exchange_molecules": ["A[c]"]}})
    return NS(name=name, dir=d, times=np.arange(float(n)), meta={"parquet_dir": str(tmp_path)}, species_index={"A[c]": 0, "B[c]": 1})


def _without(step, place=None):
    """The steps with one reaction (or the whole list) not recorded at one of them."""
    out = [list(map(float, s)) for s in STEPS]
    if place is None:
        out[step] = None
    else:
        out[step][place] = NAN
    return out


# ---- the mean rate ---------------------------------------------------------------------------------------------

def test_the_step_before_metabolism_ran_is_not_part_of_a_mean_and_is_no_gap(tmp_path, monkeypatch):
    got = run_view.ReactionRates(_rec(tmp_path, monkeypatch))
    assert got.of("R") == {"forward": 10, "reverse": 3, "net": 7}      # (20, 6) / 4 steps / 0.5; nothing said to be missing
    assert got.of_steps == 4 and got.series("R")["rate"][0] == 0       # no flow at that step: true, and drawn
    st = run_view.rate_stats(got.series("R"))
    assert (st["mean"], st["n_ticks"], st["net"], st["turnovers"]) == (7, 4, 28, 32) and "missing" not in st


@pytest.mark.parametrize("place", [0, 1])
def test_a_mean_is_over_the_steps_with_both_directions_and_says_so(tmp_path, monkeypatch, place):
    got = run_view.ReactionRates(_rec(tmp_path, monkeypatch, _without(3, place)))
    assert got.of("R") == {"forward": 8, "reverse": pytest.approx(10 / 3), "net": pytest.approx(14 / 3), "steps": 3, "of_steps": 4}
    assert got.of("S") == {"forward": 4, "reverse": None, "net": 4}    # another reaction's gap is not its own
    st = run_view.rate_stats(got.series("R"))
    assert st["mean"] == pytest.approx(14 / 3) and (st["missing"], st["n_ticks"], st["of_ticks"]) == (1, 3, 4)
    assert st["net"] is None and st["turnovers"] is None               # less than all of it is no total


def test_one_direction_alone_is_never_the_rate(tmp_path, monkeypatch):
    steps = [s and [NAN, *map(float, s[1:])] for s in STEPS]           # forward never recorded
    got = run_view.ReactionRates(_rec(tmp_path, monkeypatch, steps))
    assert got.of("R") == {"forward": None, "reverse": None, "net": None, "steps": 0, "of_steps": 4}
    assert run_view.rate_stats(got.series("R"))["mean"] is None


@pytest.mark.parametrize("lost", [None, [], [1.0]])
def test_a_step_without_its_fluxes_is_not_recorded_never_zeros(tmp_path, monkeypatch, lost):
    steps = [list(map(float, s)) for s in STEPS]
    steps[2] = lost                                                    # nothing, an empty list, or one cut short
    r = _rec(tmp_path, monkeypatch, steps, exchange=[[], [-1.0], lost and None, [-1.0], [-1.0]])
    mf = run_view.MetabolismFluxes(r)
    assert np.isnan(mf.flux_t[:, 2]).all() and np.isnan(mf.ex_t[:, 2]).all()
    assert (mf.flux_t[:, 0] == 0).all() and mf.idle.tolist() == [True] + [False] * 4
    assert run_view.ReactionRates(r).of("S") == {"forward": 4, "reverse": None, "net": 4, "steps": 3, "of_steps": 4}


def test_a_first_step_that_was_lost_is_a_gap_not_the_step_before_metabolism(tmp_path, monkeypatch):
    got = run_view.ReactionRates(_rec(tmp_path, monkeypatch, [None, *STEPS[1:]], exchange=[None] + [[-1.0]] * 4)).of("S")
    assert (got["steps"], got["of_steps"]) == (4, 5)


def test_an_older_file_whose_output_is_gone_keeps_no_zeros_for_a_step_without_fluxes(tmp_path, monkeypatch):
    r = _rec(tmp_path, monkeypatch)
    f = r.dir / run_view.MetabolismFluxes.FILE
    run_view.MetabolismFluxes(r)
    with np.load(f) as z:
        old = {k: z[k].copy() for k in z.files if k != "given"}
    old["flux_t"][:, 2] = old["ex_t"][:, 2] = 0
    np.savez(f, **old | {"version": np.array(2)})
    r.meta["parquet_dir"] = str(tmp_path / "gone")
    mf = run_view.MetabolismFluxes(r)
    assert np.isnan(mf.flux_t[:, 2]).all() and mf.idle.tolist() == [True] + [False] * 4
    assert run_view.ReactionRates(r).of("S")["net"] == 4


# ---- a molecule's flows ----------------------------------------------------------------------------------------

def test_a_molecules_totals_are_given_only_where_no_step_is_missing(tmp_path, monkeypatch):
    whole = run_view.MetabolismFluxes(_rec(tmp_path, monkeypatch)).split("A[c]")
    assert whole["reactions"] == [{"reaction": "R", "made": 2, "used": 30, "net": -28}, {"reaction": "S", "made": 16, "used": 0, "net": 16}]
    assert "missing" not in whole and whole["exchange"]["taken_up"] == 4
    cut = run_view.MetabolismFluxes(_rec(tmp_path, monkeypatch, _without(3, 0), name="cut")).split("A[c]")
    r, s = cut["reactions"]
    assert r == {"reaction": "R", "made": None, "used": None, "net": None, "missing": 1} and s == whole["reactions"][1]
    assert (cut["missing"], cut["n_ticks"], cut["listed_net"]) == (1, 5, None) and cut["exchange"] == whole["exchange"]
    folded = run_view.MetabolismFluxes(_rec(tmp_path, monkeypatch, _without(3, 0), name="top")).split("A[c]", top=0)
    assert folded["others"] == {"n": 2, "made": None, "used": None, "net": None}


def test_a_comparison_is_not_split_into_reactions_where_a_step_is_missing(tmp_path, monkeypatch):
    w = np.ones(5) / 5
    assert contribution_steps.reactions(run_view.MetabolismFluxes(_rec(tmp_path, monkeypatch)), "B[c]", w)
    assert contribution_steps.reactions(run_view.MetabolismFluxes(_rec(tmp_path, monkeypatch, _without(3, 0), name="cut")), "B[c]", w) is None


# ---- the lists -------------------------------------------------------------------------------------------------

def _lists(r):
    mf, rates = run_view.MetabolismFluxes(r), run_view.ReactionRates(r)
    none = lambda rid: None                                            # noqa: E731
    index = NS(reactions={k: {"type": "metabolic", "catalysts": [], "reversible": True, "stoich": STOICH[k]} for k in ("R", "S")}, entries={},
               meta={}, reaction_text=lambda rid: rid, moves=none, crossing=none, compartment_checks=none)
    _, rows, _, summary = catalog.reactions(index, {}, rates)
    return {x["id"]: x for x in rows}, summary, catalog.fba_turnover(mf, rates)


def test_the_lists_say_what_a_mean_leaves_out_and_never_zero_flux(tmp_path, monkeypatch):
    rows, summary, flow = _lists(_rec(tmp_path, monkeypatch))
    assert (rows["R"]["rate"], rows["R"]["ran"], summary["ran"]) == (7, True, 2) and "notes" not in rows["R"]
    assert flow == {0: (3 + 4, 10), 1: (10, 3)}
    rows, summary, flow = _lists(_rec(tmp_path, monkeypatch, _without(3, 0), name="cut"))
    assert rows["R"]["rate"] == pytest.approx(14 / 3) and rows["R"]["ran"] is True and summary["ran"] == 2
    assert rows["R"]["notes"]["rate"] == "mean over 3 of 4 time steps: 1 not recorded" and "notes" not in rows["S"]
    assert flow[0] == (pytest.approx(10 / 3 + 4), 8, 3) and flow[1] == (8, pytest.approx(10 / 3), 3)


def test_a_reaction_not_seen_to_run_is_not_said_to_have_no_flux_when_steps_are_missing(tmp_path, monkeypatch):
    never = [s and [0.0, 0.0, float(s[2])] for s in STEPS]
    assert _lists(_rec(tmp_path, monkeypatch, never))[0]["R"]["ran"] is False
    gap = [None if s is None else list(s) for s in never]
    gap[3][0] = NAN
    row = _lists(_rec(tmp_path, monkeypatch, gap, name="gap"))[0]["R"]
    assert row["ran"] is None and not catalog._passes(row, "never_ran")
    lost = [s and [NAN, NAN, 2.0] for s in STEPS]
    row = _lists(_rec(tmp_path, monkeypatch, lost, name="lost"))[0]["R"]
    assert (row["rate"], row["ran"], row["notes"]["rate"]) == (None, None, "not recorded in this run")


# ---- the map and the network -----------------------------------------------------------------------------------

def test_a_reaction_never_recorded_is_kept_in_the_network_as_not_recorded():
    net = {k: {"entries": [(k, 1)]} for k in ("R", "S", "T")}
    names, v = network.net_flux(net, ["R", "S", "T"], np.array([[NAN, NAN], [1.0, NAN], [0.0, 0.0]]))
    assert names == ["R", "S"] and np.isnan(v[0]).all() and v[1][0] == 1   # T ran at no step: no flux, left out


def test_the_map_lists_an_exchange_only_if_there_was_some_or_it_was_never_recorded(tmp_path, monkeypatch):
    import json
    (tmp_path / "map.json").write_text(json.dumps([{}, {"reactions": {}, "nodes": {}, "text_labels": {}, "canvas": {"x": 0, "y": 0, "width": 1, "height": 1}}]))
    (tmp_path / "same.json").write_text(json.dumps({"reactions": {}, "metabolites": {}}))
    monkeypatch.setattr(metabolism_routes, "_spec", lambda h: {"dir": str(tmp_path), "mapping": "same.json", "maps": [{"file": "map.json", "title": "m"}]})
    monkeypatch.setattr(run_view.MetabolismFluxes, "available", staticmethod(lambda run: True))
    mf = NS(rxn_ids=["R"], flux_t=np.array([[1.0, NAN]]), row_time=[0.0, 1.0], ex_ids={"none": 0, "some": 1, "lost": 2},
            ex_t=np.array([[0.0, NAN], [2.0, NAN], [NAN, NAN]]))
    told = []
    metabolism_routes.get(NS(_run=lambda qs: NS(name="r", meta={}), _flux_cache={"r": mf}, _json=lambda o, code=200: told.append(o)), {})
    assert [x["id"] for x in told[0]["exchange"]] == ["lost", "some"] and told[0]["coverage"]["missing"] == 1


# ---- the page --------------------------------------------------------------------------------------------------

def test_the_reaction_page_gives_no_share_of_a_total_that_is_not_whole():
    lost = {"reactions": [{"reaction": "R", "made": None, "used": None, "net": None, "missing": 2}], "n_reactions": 1}
    h = handler(_flux_cache={"r": NS(split=lambda sp, top: lost)})
    p = {"species": "A[c]", "id": "A", "short": "A", "compartment": "c"}
    (row,) = server.Handler._reaction_participants(h, NS(name="r", bulk_counts=lambda sp: None), {"id": "R", "left": [p], "right": []}, {"rate": [1.0]})
    assert row["fba_missing"] == 2 and row["fba_made"] is row["fba_used"] is None


def test_the_page_says_what_a_rate_is_over_and_never_shows_one_direction_as_the_net(page):      # noqa: F811
    got = page("""const at = (rate) => { const d = document.createElement("div"); d.innerHTML = rxKinetics({type: "metabolic", rate}); return d.textContent.replace(/\\s+/g, " ").trim(); };
      return [at({forward: 30, reverse: 10, net: 20}), at({forward: 30, reverse: 10, net: 20, steps: 3, of_steps: 4}),
              at({forward: null, reverse: 10, net: null, steps: 0, of_steps: 4}), at({forward: 30, reverse: null, net: 30})];""")
    assert "net 20 reactions/s" in got[0] and got[0].endswith("mean over the run")
    assert "net 20 reactions/s" in got[1] and got[1].endswith("mean over 3 of 4 time steps: 1 not recorded")
    assert "rate not recorded" in got[2] and "10" not in got[2]
    assert "30 reactions/s" in got[3] and "net" not in got[3]


def test_the_reaction_page_keeps_its_chart_and_says_how_many_steps_are_missing(page):      # noqa: F811
    got = page("""const d = (stats) => ({run: "r", reaction: {id: "R", type: "metabolic", left: [], right: [], catalysts: [], rate: {forward: 1, reverse: 1, net: 1}},
        series: {time: [0, 1, 2], rate: [1, null, 3], reversible: true}, stats});
      const read = (s) => { const e = document.createElement("div"); e.innerHTML = reactionCards(d(s), "R", "").html;
        return {chart: !!e.querySelector("#c-rate"), note: (e.querySelector("[data-lost]") || {}).textContent || "", text: e.textContent}; };
      return [read({mean: 20, peak: 30, turnovers: null, net: null, active_frac: 1, n_ticks: 2, missing: 1, of_ticks: 3}),
              read({mean: 20, peak: 30, turnovers: 60, net: 60, active_frac: 1, n_ticks: 3}),
              read({mean: 0, peak: 0, turnovers: null, net: null, active_frac: 0, n_ticks: 2, missing: 1, of_ticks: 3})];""")
    assert got[0]["chart"] and got[0]["note"].startswith("Rate not recorded at 1 of 3 time steps in r") and "Σ |rate|" not in got[0]["text"]
    assert got[1]["chart"] and got[1]["note"] == "" and "Σ |rate|" in got[1]["text"]
    assert "Zero FBA flux at every time step" not in got[2]["text"] and "zero FBA flux at the others" in got[2]["note"]


def test_a_molecules_page_says_which_reaction_has_no_total(page):      # noqa: F811
    got = page("""const r = {reaction: "R", made: null, used: null, net: null, missing: 2}, s = {reaction: "S", made: 5, used: 0, net: 5};
      const m = {reactions: [r, s], n_reactions: 2, others: {n: 0, made: 0, used: 0, net: 0}, exchange: null, missing: 2, n_ticks: 9,
                 remainder: {made: null, used: null, net: null, max_abs_per_tick: 0, rounding_tol: 1}};
      const e = document.createElement("div"); e.innerHTML = metabolismBlock({metabolism: m});
      return {rows: [...e.querySelectorAll("tbody tr")].map((x) => x.lastElementChild.textContent.trim()), text: e.textContent, flow: throughMetabolism({metabolism: m})};""")
    assert got["rows"] == ["not recorded at 2 time steps", "+5"] and "at 2 of 9 time steps" in got["text"] and got["flow"] is None


def test_a_lists_cell_marks_a_mean_that_leaves_steps_out(page):      # noqa: F811
    got = page("""const c = {key: "rate", kind: "signed"}, td = (r) => browseCell0(c, r);
      return [td({rate: 20}), td({rate: 20, notes: {rate: "over 3 of 4"}}), td({rate: null, notes: {rate: "not recorded in this run"}}), td({rate: null})];""")
    assert got[0] == '<td class="num">+20</td>' and 'title="over 3 of 4"' in got[1] and "+20<span" in got[1]
    assert "not recorded" in got[2] and "—" in got[3]
