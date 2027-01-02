"""The whole-cell panels a model declares (its builder's ``whole_cell``): the Run page says which of them a run did
not keep, the Cell player's strip leaves out those declared for the Run page only, and Compare lists without ticking
those the model says not to tick."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import comparison_routes, player_routes, run_view, server
from viva_wholecell_explorer_builders import whole_cell

FAMILIES = ["v2ecoli", "mgen"]


def _cell_page(family, monkeypatch, kept: set) -> dict:
    """The Run page's whole-cell response for a stand-in run that kept only the quantities ``kept``."""
    spec = whole_cell(family)
    time = [0.0, 2.0, 2.0 + 5.0]                                     # uneven steps
    cs = SimpleNamespace(time=np.array(time), series={k: np.array([1.0, 3.0, 2.0]) for k in kept},
                         units={}, events=lambda: [], summary=lambda: {})
    monkeypatch.setattr(run_view.CellSeries, "available", staticmethod(lambda run: True))
    run = SimpleNamespace(name=f"stand-in-{family}", meta={}, summary=lambda: {})
    h = SimpleNamespace(_run=lambda qs: run, _family=lambda: family, _model_name=lambda: family,
                        _cell_cache={run.name: cs})
    body, code = server.Handler._cell(h, {})
    assert code == 200, body
    return body


@pytest.mark.parametrize("family", FAMILIES)
def test_a_panel_of_recorded_columns_the_run_kept_none_of_is_named_not_left_out_without_a_word(family, monkeypatch):
    spec = whole_cell(family)
    every = {x["key"] for p in spec["panels"] for x in p["series"]}
    recorded = [p for p in spec["panels"] if any(x.get("column") for x in p["series"])]
    assert recorded, f"{family} declares no panel of recorded columns"
    assert _cell_page(family, monkeypatch, every)["not_kept"] == [], "a run that kept everything is said to lack some"
    for p in recorded:
        gone = {x["key"] for x in p["series"] if x.get("column")}
        assert p["title"] in _cell_page(family, monkeypatch, every - gone)["not_kept"], p["title"]
    # a panel only of molecules the ledger counts is never said to be left out by the recording
    for p in [p for p in spec["panels"] if not any(x.get("column") for x in p["series"])]:
        gone = {x["key"] for x in p["series"]}
        assert p["title"] not in _cell_page(family, monkeypatch, every - gone)["not_kept"], p["title"]


@pytest.mark.parametrize("family", FAMILIES)
def test_the_players_strip_leaves_out_the_panels_declared_for_the_run_page_only(family, monkeypatch):
    spec = whole_cell(family)
    keys = [x["key"] for x in run_view.CellSeries.quantities(spec)]
    cs = SimpleNamespace(time=[0.0, 4.0], series={k: [2.0, 1.0] for k in keys}, units={})
    monkeypatch.setattr(player_routes, "_spec", lambda h: spec)
    monkeypatch.setattr(player_routes, "_series", lambda h, run, sp: cs)
    monkeypatch.setattr(run_view.CellSeries, "available", staticmethod(lambda run: True))
    run = SimpleNamespace(name="r", meta={})
    h = SimpleNamespace(_run=lambda qs: run, _json=lambda body, code=200: body, _replichores=lambda run: None,
                        _model_facts=lambda run: {},
                        _model_name=lambda: family)
    got = [p["title"] for p in player_routes.meta(h, {})["panels"]]
    assert got == [p["title"] for p in spec["panels"] if p.get("player", True)]


@pytest.mark.parametrize("family", FAMILIES)
def test_compare_lists_every_declared_column_ticked_unless_its_panel_says_not(family):
    spec = whole_cell(family)
    h = SimpleNamespace(_family=lambda: family)
    got = {f["key"]: f["default"] for f in comparison_routes.fields(h) if f["key"].startswith("col:")}
    for p in spec["panels"]:
        for x in p["series"]:
            if x.get("column") and (not x.get("reduce") or x["reduce"] in comparison_routes.samples_mod.REDUCE):
                key = "col:" + x["column"] + (f"|{x['reduce']}" if x.get("reduce") else "")
                assert key in got, key
                if got[key] is not p.get("compare_default", True):
                    # a column two panels declare is listed once, as the first declares it
                    first = next(q for q in spec["panels"] if any(y.get("column") == x["column"] for y in q["series"]))
                    assert got[key] is first.get("compare_default", True), key


def _unit_run(columns: dict):
    """A stand-in run that kept these columns (name -> values)."""
    import pyarrow as pa
    t = pa.table({"global_time": [1.0, 2.0], **columns})
    return SimpleNamespace(times=np.array([1.0, 2.0]), meta={}, history_schema=lambda: t.schema, read_history=lambda cols: t)


def test_a_recorded_column_has_the_unit_its_model_declares(monkeypatch):
    units = {"listeners__growth__conc": "mM", "listeners__growth__rate": "1/s"}
    monkeypatch.setattr(run_view, "declared", lambda run: {"column_units": units})
    got = run_view.recorded_columns(_unit_run({c: [3.0, 3.0] for c in units} | {"listeners__other__thing": [1.0, 2.0]}))
    shown = {c["column"]: c["unit"] for g in got["groups"] for c in g["columns"]}
    assert shown == units | {"listeners__other__thing": ""}      # one no model states has none


def test_a_name_says_no_unit():
    assert run_view._column_unit("listeners__a__b_conc", {}) == ""
    assert run_view._column_unit("listeners__a__b_conc", {"listeners__a__b_conc": "nM"}) == "nM"


@pytest.mark.parametrize("family", FAMILIES)
def test_a_models_panels_type_no_unit(family):
    """Each quantity's unit is read from the model (units.py), so none is written here."""
    spec = whole_cell(family)
    assert "column_units" not in spec and not any("unit" in x for p in spec["panels"] for x in [p, *p["series"]])
    assert not any("unit" in x for x in spec["extra"])
