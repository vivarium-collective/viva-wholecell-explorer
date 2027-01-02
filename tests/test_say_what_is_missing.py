"""What a run lacks is said where its value would be: the rate on a reaction's page, a unit on a whole-cell panel, a
count in a list, the time steps without a value in Measurements, and why the runs to compare could not be read."""
from __future__ import annotations

from types import SimpleNamespace as NS

import numpy as np
import pytest

from test_page_code import browser, run  # noqa: F401
from viva_wholecell_explorer import catalog, comparison_routes, comparisons, run_view, server
from viva_wholecell_explorer.integrity import ChangedOutput

REACTION = """
  const d = {run: "r1", reaction: {id: "R", type: %r, stoich: {}, catalysts: [], participants: [], checks: []}, participants: [], enzymes: [], ...%s};
  equation = () => ""; movesHTML = () => ""; checksHTML = () => "";
  const x = document.createElement("div"); x.innerHTML = reactionCards(d, "R", "").html;
  return [...x.querySelectorAll('[data-card="rate"]')].map((e) => e.textContent.replace(/\\s+/g, " ").trim());"""


def test_a_reaction_whose_flux_was_not_recorded_says_so(run):  # noqa: F811
    lost = '{rate_error: "reaction fluxes not recorded in this run", rate_not_recorded: true}'
    assert run(REACTION % ("metabolic", lost)) == ["Reaction rate Reaction fluxes not recorded in this run."]
    assert run(REACTION % ("metabolic", '{rate_error: "ValueError: bad"}')) == ["Reaction rate Rate could not be read: ValueError: bad"]
    assert run(REACTION % ("metabolic", "{}")) == []                  # no run, or another model's: nothing was asked of it
    assert run(REACTION % ("complexation", lost)) == []               # its rate is not a flux


def test_the_server_says_which_run_has_no_fluxes(monkeypatch):
    monkeypatch.setattr(server.MetabolismFluxes, "available", staticmethod(lambda r: False))
    r = NS(name="r1", meta={"sim_data_sha256": "m"})
    h = NS(catalog=None, index=NS(meta={"sim_data_sha256": "m"}), _run=lambda qs: r)
    out = {}
    assert server.Handler._rates_for(h, {}, out) == (None, r)
    assert out["run"] == "r1" and out["rate_not_recorded"] is True and "not recorded" in out["rate_error"]


P = [{"title": "Mass", "unit": "", "series": [{"key": "a", "label": "cell (fg)"}, {"key": "b", "label": "outside"}]},
     {"title": "Volume", "unit": "", "series": [{"key": "v", "label": "volume"}]},
     {"title": "Origins", "unit": "", "series": [{"key": "n", "label": "origins"}]},
     {"title": "Charged", "unit": "", "opts": {"pct": True}, "series": [{"key": "f", "label": "fraction"}]}]


def test_a_panel_says_which_of_its_quantities_has_no_unit():
    got = run_view.panels_said(P, {"a", "b", "v", "n", "f"}, ["b", "v", "f"])
    assert [p["no_unit"] for p in got] == [False, True, False, False]
    assert [x["label"] for p in got for x in p["series"]] == ["cell (fg)", "outside (no unit recorded)", "volume", "origins", "fraction"]
    assert P[0]["series"][1]["label"] == "outside"                    # the model's own panels are left as they are
    assert run_view.panels_said(P, {"b"}, ["b"])[0]["no_unit"] is True          # the only one of it the run kept


def test_a_whole_cell_quantity_has_no_unit_only_when_it_is_a_decimal_without_one(tmp_path):
    pa = pytest.importorskip("pyarrow")
    t = pa.table({"global_time": [0.0, 1.0], "mass": [1.0, 2.0], "size": [1.5, 2.5], "n": pa.array([1, 2], pa.int64())})
    r = NS(dir=tmp_path, name="r", meta={}, times=np.array([0.0, 1.0]), history_schema=lambda: t.schema,
           read_history=lambda cols: t.select([c for c in cols if c in t.column_names]))
    spec = {"panels": [{"title": "x", "series": [{"key": "m", "label": "m", "column": "mass"}, {"key": "s", "label": "s", "column": "size", "unit": "fL"},
                                                 {"key": "n", "label": "n", "column": "n"}, {"key": "gone", "label": "g", "column": "gone"}]}]}
    assert run_view.CellSeries(r, spec).no_unit == ["m"]


def _index(*ids):
    return NS(entries={i: {"compartments": [{"species": i + "[c]", "tag": "c"}]} for i in ids})


def test_a_list_counts_and_marks_the_molecules_the_run_did_not_record():
    rows = [{"id": "zero", "start": 0.0}, {"id": "gone", "start": None}, {"id": "twice", "start": None},
            {"id": "other", "start": None, "kept_as": True}]
    n = catalog.mark_not_recorded(_index("zero", "gone", "twice", "other"), rows, NS(repeated_ids={"twice[c]": 2}))
    assert n == 1 and [r["id"] for r in rows if r.get("no_count")] == ["gone"]


def test_a_count_not_recorded_is_said_in_the_list_and_a_zero_stays_a_zero(run):  # noqa: F811
    got = run("""const c = {key: "start", kind: "num"}, t = (r) => { const x = document.createElement("tr"); x.innerHTML = browseCell0(c, r); return x.textContent; };
      return [t({start: null, no_count: true}), t({start: 0}), t({start: null}), (() => { const x = document.createElement("tr");
        x.innerHTML = browseCell0({key: "half_life", kind: "num"}, {half_life: null, no_count: true}); return x.textContent; })()];""")
    assert got == ["not recorded", "0", "—", "—"]


def test_the_runs_to_compare_are_refused_with_the_servers_own_reason(run):  # noqa: F811
    js = """window.fetch = async () => %s; const i = await gInfo(true); return [i.error, !!i.answered];"""
    assert run(js % 'new Response(JSON.stringify({error: "output modified: x"}), {status: 400})') == ["output modified: x", True]
    assert run(js % 'new Response("<p>", {status: 502})') == ["HTTP 502", True]
    assert run(js % 'Promise.reject(new Error("Failed to fetch"))') == ["Failed to fetch", False]


def test_one_modified_run_does_not_stop_the_others_from_being_listed(monkeypatch):
    def has(h, x):
        if x["run"] == "edited":
            raise ChangedOutput("edited: output modified")
        return x["run"] == "with"
    monkeypatch.setattr(comparison_routes, "records_volume", has)
    assert [n for n in ("with", "without", "edited") if comparison_routes._lacks_volume(None, n)] == ["without"]


def test_a_comparison_with_no_readable_replicate_says_why():
    def read(x):
        raise ChangedOutput("edited: output modified")
    spec = {"name": "x", "groups": [{"name": g, "samples": [{"run": g + str(i)} for i in (1, 2)]} for g in ("a", "b")]}
    with pytest.raises(ValueError, match="^no replicate of a, b could be read: edited: output modified$"):
        comparisons.compute(spec, read)
