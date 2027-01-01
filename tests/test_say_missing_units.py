"""A number without a unit says so: "no unit recorded" for a recorded decimal, "no unit given" for a parameter.
Whole numbers, nearly all counts, are left alone. The server decides, so the pages cannot disagree."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import catalog, measurements, run_view

L = "listeners__made_up__"


def _run():
    pa = pytest.importorskip("pyarrow")
    t = pa.table({"global_time": [1.0, 2.0], L + "share": [0.25, 0.5], L + "starts": pa.array([3, 4], pa.int64()),
                  L + "fixed": [975.0, 975.0], L + "level_conc": [0.1, 0.2], L + "gap": [None, 0.5],
                  L + "shares": [[0.5], [0.5]], L + "counts": pa.array([[1], [2]], pa.list_(pa.int64()))})
    return SimpleNamespace(times=np.array([1.0, 2.0]), meta={}, history_schema=lambda: t.schema,
                           read_history=lambda cols: t.select([c for c in cols if c in t.column_names]))


def test_a_decimal_without_a_unit_is_marked_and_a_whole_number_is_not(monkeypatch):
    monkeypatch.setattr(run_view, "declared", lambda run: {})
    rec = run_view.recorded_columns(_run())
    got = {c["column"][len(L):]: c["no_unit"] for g in rec["groups"] for c in g["columns"]}
    assert got == {"share": True, "starts": False, "fixed": True, "level_conc": True, "gap": True}
    assert rec["vectors_no_unit"] == [L + "shares"]
    fields = {f["column"][len(L):]: f.get("no_unit") for a in measurements.measurements(None, rec)["areas"]
              for x in a["listeners"] for f in x["fields"]}
    assert {k for k, v in fields.items() if v} == {"share", "fixed", "level_conc", "gap", "shares"}, fields


def test_a_unit_the_model_declares_is_not_called_missing(monkeypatch):
    monkeypatch.setattr(run_view, "declared", lambda run: {"column_units": {L + "share": "fg"}})
    rec = run_view.recorded_columns(_run())
    assert {c["column"]: (c["unit"], c["no_unit"]) for g in rec["groups"] for c in g["columns"]}[L + "share"] == ("fg", False)


def test_no_value_is_no_reason_to_speak_of_a_unit():
    assert run_view.no_unit("x", "", []) is False and run_view.no_unit("x", "", [np.nan], {"x"}) is False
    assert run_view.no_unit("x", "", [np.nan, 0.5]) is True and run_view.no_unit("x", "fg", [0.5], {"x"}) is False


def test_a_run_that_stores_every_number_as_a_decimal_is_judged_by_its_values():
    pa = pytest.importorskip("pyarrow")
    assert run_view.stored_decimals(pa.schema([("global_time", pa.float64()), ("copies", pa.float64())])) is None
    assert run_view.stored_decimals(pa.schema([("copies", pa.int64()), ("share", pa.float64())])) == {"share"}
    assert run_view.no_unit("copies", "", [3.0, 4.0]) is False and run_view.no_unit("share", "", [0.5]) is True


def test_a_parameter_whose_file_gives_no_unit_is_marked(monkeypatch):
    monkeypatch.setattr(catalog, "param_counts", lambda *a: {})
    row = lambda name, value, units: {"name": name, "value": value, "units": units, "status": "as in the file",  # noqa: E731
                                      "kind": "literature", "note": ""}
    reg = {"sources": {"parameters": [row("density", 1100.0, "g/L"), row("bare", 4.2, ""), row("word", "on", "")]}}
    index = SimpleNamespace(entries={}, reactions={})
    rows = catalog.parameters(index, reg, {}, "scalars")[1]
    assert {r["name"]: r.get("no_unit", False) for r in rows} == {"density": False, "bare": True, "word": False}


def test_a_compared_property_is_marked_by_how_its_run_stores_it(monkeypatch):
    """Not by its mean: the mean of a count is no whole number."""
    from viva_wholecell_explorer import comparison_routes
    monkeypatch.setattr(run_view, "declared", lambda run: {})
    run = _run()
    h = SimpleNamespace(_run=lambda qs: run if qs["run"] == "r" else None)
    items = [{"key": "col:" + L + "share", "unit": ""}, {"key": "col:" + L + "starts", "unit": ""},
             {"key": "col:" + L + "level_conc", "unit": "µM"}, {"key": "gen:time", "unit": ""}]
    comparison_routes._mark_units(h, [{"run": "gone"}, {"run": "r"}], items)
    assert [x.get("no_unit", False) for x in items] == [True, False, False, False]
