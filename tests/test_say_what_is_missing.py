"""What a run lacks is said where its value would be: the rate on a reaction's page, a unit on a whole-cell panel, a
count in a list, the time steps without a value in Measurements, and why the runs to compare could not be read."""
from __future__ import annotations

from types import SimpleNamespace as NS

import numpy as np
import pytest

from test_page_code import browser, run  # noqa: F401
from viva_wholecell_explorer import ask, catalog, comparison_routes, comparisons, measurements, run_view, server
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


def test_the_server_says_which_run_has_no_fluxes(monkeypatch, tmp_path):
    monkeypatch.setattr(server.MetabolismFluxes, "available", staticmethod(lambda r: False))
    r = NS(name="r1", dir=tmp_path, meta={"sim_data_sha256": "m"})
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
    assert n == {"not_recorded": 1, "no_total": 0} and [r["id"] for r in rows if r.get("no_count")] == ["gone"]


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


def test_a_molecule_counted_in_part_has_no_total_and_is_not_called_unrecorded():
    two = {"compartments": [{"species": "m[c]", "tag": "c"}, {"species": "m[p]", "tag": "p"}]}
    rows = [{"id": "part", "start": None}, {"id": "none", "start": None}, {"id": "summed", "start": None, "no_total": "replisome"}]
    idx = NS(entries={"part": two, "none": {"compartments": [{"species": "n[c]", "tag": "c"}]}, "summed": two})
    assert catalog.mark_not_recorded(idx, rows, None, {"m[c]": (1, 2)}) == {"not_recorded": 1, "no_total": 2}
    assert [(r.get("no_total"), r.get("no_count")) for r in rows] == [("m[p]", None), (None, True), ("replisome", None)]


def test_the_list_says_no_total_and_which_places_were_not_counted(run):  # noqa: F811
    got = run("""const x = document.createElement("tr"); x.innerHTML = browseCell0({key: "end", kind: "num"}, {end: null, no_total: "active_replisome"});
      return [x.textContent, x.firstChild.title];""")
    assert got == ["no total", "Not counted in this run: active_replisome"]


def test_a_list_names_the_run_columns_the_run_cannot_give():
    rows = [{"start": 1.0, "end": 2.0}, {"start": None, "end": None}]
    assert catalog.lacking("metabolites", rows, True) == ["FBA production", "FBA consumption"]
    assert catalog.lacking("metabolites", rows, False) == []                     # a model without such reactions lacks nothing
    assert catalog.lacking("metabolites", [dict(rows[0], made=0.0, used=0.0)], True) == []          # a zero is a value
    assert catalog.lacking("tus", [{"initiations": 3, "share": None}], True) == ["mean synthesis probability"]
    assert catalog.lacking("tfs", [], True) == [] and catalog.lacking("parameters", rows, True) == []


def test_fluxes_that_could_not_be_read_are_not_called_unrecorded():
    h = NS(index=NS(reactions={"R": {"type": "metabolic"}}))
    built = ([], [{"start": 1.0, "end": 1.0}], [], {"total": 1})
    assert server.Handler._with_lacking(h, "metabolites", built)[3]["lacks"] == ["FBA production", "FBA consumption"]
    tfs = server.Handler._with_lacking(h, "tfs", ([], [{"bound_mean": None}], [], {}))[3]
    assert tfs["lacks"] == ["promoter-bound copies"] and tfs["lacks_changes"] is True          # a listener may hold them in another form
    got = server.Handler._with_lacking(h, "metabolites", built, "ValueError: bad")[3]
    assert got["lacks"] == [] and got["rate_error"] == "ValueError: bad"


def _text_run():
    pa = pytest.importorskip("pyarrow")
    c = "listeners__fba_results__media_id"
    t = pa.table({"global_time": [0.0, 1.0, 2.0], c: ["minimal", None, "rich"], "listeners__x__same": ["", "a", "a"],
                  "listeners__x__none": pa.array([None] * 3, pa.string())})
    return c, NS(name="r", meta={}, times=np.arange(3.0), history_schema=lambda: t.schema,
                 read_history=lambda cols: t.select([x for x in cols if x in t.column_names]))


def test_a_text_the_run_recorded_is_shown_and_not_called_unrecorded():
    c, r = _text_run()
    rec = run_view.recorded_columns(r)
    assert [(x["column"], x["first"], x["last"], x["constant"], x["missing"]) for x in rec["texts"]] == [
        (c, "minimal", "rich", False, 1), ("listeners__x__same", "a", "a", True, 0)]          # a column without one text is not there
    cat = {"listener_fields": [{"listener": "fba_results", "column": c, "array": False}]}
    f = next(f for a in measurements.measurements(cat, rec)["areas"] for L in a["listeners"] for f in L["fields"] if f["column"] == c)
    assert f["recorded"] and f["text"] and not f["array"] and f["first"] == "minimal"
    assert ask._read(r, c) == 'that field holds text, not a number: "minimal", "rich"'


def test_a_text_is_written_out_as_text(run):  # noqa: F811
    got = run("""const t = (f) => { const x = document.createElement("td"); x.innerHTML = textVal(f); return x.textContent; };
      return [t({first: "minimal", last: "minimal", constant: true}), t({first: "a", last: "<b>", missing: 1, steps: 3})];""")
    assert got == ["constant minimal", "a → <b>; no value at 1 of 3 time steps"]


def test_two_text_fields_of_a_process_each_keep_their_own_text(run):  # noqa: F811
    got = run("""const f = (c, t) => ({column: c, label: c, recorded: true, text: true, first: t, last: t, constant: true});
      const M = {areas: [{area: "A", listeners: [{name: "L", label: "L", fields: [f("medium", "minimal"), f("strain", "K-12")]}]}]};
      window.fetch = async () => new Response(JSON.stringify(M));
      const box = document.createElement("div"); box.id = "p-records-body"; document.body.append(box);
      await processRecords({path: "p", writes_listeners: ["L"]});
      return [...box.querySelectorAll("tr")].map((r) => [...r.cells].map((c) => c.textContent));""")
    assert got == [["constant minimal", "1", "medium"], ["constant K-12", "1", "strain"]]
