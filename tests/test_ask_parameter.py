"""The chat's ``parameter`` tool (ask_routes.parameter) on a stand-in model: a name gives the model's value with its
source and the processes it reaches, cited so an answer's numbers are checked; a vague name gives candidates; an
unknown one is refused. The page's own answers (_catalog_rows, _parameter) are stood in for: their shapes are the
server's, as /api/catalog and /api/parameter return them."""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from viva_wholecell_explorer import ask, ask_routes

ROWS = {"scalars": [{"id": "cell_density", "name": "cell_density", "value": 1100.0, "units": "g/L", "status": "as in the file",
                     "note": "literature: a paper", "src": "parameters.tsv:3"},
                    {"id": "dry_mass_fraction", "name": "dry_mass_fraction", "value": 0.3, "units": "", "status": "as in the file",
                     "note": "no source given", "src": "parameters.tsv:4"},
                    {"id": "cell_volume", "name": "cell_volume", "value": 1.0, "units": "fL", "status": "as in the file",
                     "note": "no source given", "src": "parameters.tsv:5"},
                    {"id": "unused_one", "name": "unused_one", "value": 7.0, "units": "", "status": "as in the file",
                     "note": "no source given", "src": "parameters.tsv:9"}],
        "growth_rate": [{"id": "rnap_rate_44", "name": "rnap_rate", "value": 2.5, "doubling": 44.0},
                        {"id": "rnap_rate_100", "name": "rnap_rate", "value": 1.1, "doubling": 100.0}]}
FLOW = {"cell_density": {"processes": [{"label": "equilibrium", "path": "agents/0/ecoli-equilibrium", "settings": ["cellDensity"], "via": [], "when": []},
                                       {"label": "metabolism", "path": "agents/0/ecoli-metabolism", "settings": [], "via": ["fit"], "when": []}],
                         "read_by": [], "elsewhere": [], "says": "nothing"},
        "unused_one": {"processes": [], "read_by": [], "elsewhere": [], "says": "nothing"}}


def _handler():
    def parameter(qs):
        sub, _, rid = qs["id"].partition(":")
        r = next((x for x in ROWS.get(sub, []) if x["id"] == rid), None)
        if r is None:
            return {"error": "unknown parameter"}, 404
        out = dict(r, sub=sub, list={"scalars": "Scalar parameters", "growth_rate": "Growth-rate table"}[sub])
        if sub == "growth_rate":
            out["course"] = [{"id": x["id"], "doubling": x["doubling"], "value": x["value"]} for x in ROWS[sub] if x["name"] == r["name"]]
        out["flow"] = FLOW.get(r["name"], {"processes": [], "read_by": [], "elsewhere": [], "says": "nothing"})
        return out, 200
    return SimpleNamespace(_use=lambda m: None, _catalog_rows=lambda kind, qs: ((None, ROWS[qs["sub"]]), 200), _parameter=parameter)


@pytest.fixture
def refs(tmp_path, monkeypatch):
    monkeypatch.setattr(ask_routes, "REFS", ask.Refs(tmp_path / "refs.json"))
    monkeypatch.setattr(ask, "model_key", lambda m: "the-model")
    return ask_routes.REFS


def test_a_name_gives_the_value_its_source_and_the_processes_it_reaches(refs):
    got = ask_routes.parameter(_handler(), None, "cell density")
    assert (got["parameter"], got["value"], got["units"], got["source"], got["file"]) == \
        ("scalars:cell_density", 1100.0, "g/L", "literature: a paper", "parameters.tsv:3")
    assert got["used_by"] == [{"process": "equilibrium", "path": "agents/0/ecoli-equilibrium", "settings": ["cellDensity"]},
                              {"process": "metabolism", "path": "agents/0/ecoli-metabolism", "settings": [], "through_parca": True}]
    rec = refs.get(got["cite"]["ref"][5:-1])
    assert rec["run"] == "model:the-model" and rec["kind"] == "parameter" and rec["column"] == "param:scalars:cell_density"
    assert rec["data"]["places"] == [{"label": "equilibrium", "path": "agents/0/ecoli-equilibrium", "setting": "cellDensity"},
                                     {"label": "metabolism", "path": "agents/0/ecoli-metabolism", "setting": None}]
    # the same answer read again by its exact id, and its numbers checked against it
    assert ask_routes.parameter(_handler(), None, "scalars:cell_density")["value"] == 1100.0
    chk = ask.check_answer(f"It is 1,100 g/L {got['cite']['ref']}, not 1,200 {got['cite']['ref']}.", refs,
                           lambda r: ask_routes.parameter(_handler(), None, r["column"].removeprefix("param:")))
    assert (chk["matched"], chk["mismatches"]) == (1, 1)


def test_a_growth_rate_parameter_gives_its_value_at_each_doubling_time(refs):
    got = ask_routes.parameter(_handler(), None, "rnap_rate")
    assert got["at_doubling_times"] == [{"doubling_time_min": 44.0, "value": 2.5}, {"doubling_time_min": 100.0, "value": 1.1}]


def test_vague_unknown_and_unused_are_said_never_guessed(refs):
    vague = ask_routes.parameter(_handler(), None, "cell")                          # two parameters have the word
    assert [c["parameter"] for c in vague["candidates"]] == ["scalars:cell_density", "scalars:cell_volume"]
    assert "value" not in vague and "cite" not in vague                             # nothing picked for the reader
    assert ask_routes.parameter(_handler(), None, "mass")["parameter"] == "scalars:dry_mass_fraction"   # one has it
    for unknown in ("no such thing", "cell mass", ""):
        assert "refused" in ask_routes.parameter(_handler(), None, unknown), unknown
    assert "refused" in ask_routes.parameter(_handler(), None, "scalars:not_there")
    alone = ask_routes.parameter(_handler(), None, "unused_one")
    assert alone["used_by"] == [] and alone["note"] == "not read anywhere in the model's code"
