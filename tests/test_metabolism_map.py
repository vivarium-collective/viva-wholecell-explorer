"""The Metabolism page (metabolism_routes.py) and the mapping a model declares for it (escher_mapping.py): a drawn
reaction is the model's only where their metabolites match, its flux is the model's reactions' added in the direction
drawn, and what the model does not have or did not record is never a zero."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from viva_wholecell_explorer import metabolism_routes
from viva_wholecell_explorer_builders import FAMILIES, whole_cell
from viva_wholecell_explorer_builders.v2ecoli import escher_mapping


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_what_a_model_declares_for_the_metabolism_page_is_there_and_licensed(family):
    spec = (whole_cell(family) or {}).get("metabolism_map")
    if not spec:
        pytest.skip(f"{family} declares no metabolic maps")
    base = Path(spec["dir"])
    assert spec.get("flux_column"), "the fluxes' unit is declared, not assumed"
    mapping = json.loads((base / spec["mapping"]).read_text(encoding="utf-8"))
    for rid, hits in mapping["reactions"].items():
        assert hits and all(d in (1, -1) for _, d in hits), rid
    for m in spec["maps"]:
        f = base / m["file"]
        escher = json.loads(f.read_text(encoding="utf-8"))
        assert isinstance(escher, list) and len(escher) == 2 and escher[1]["reactions"], f
        assert (f.parent / "LICENSE").exists(), f"{f.parent}: the maps ship with their licence"
        drawing = metabolism_routes._drawing(escher)
        # every segment joins two nodes the drawing has, and only metabolites carry ids and names
        for r in drawing["reactions"]:
            for a, b, _, _ in r["seg"]:
                assert a in drawing["nodes"] and b in drawing["nodes"]
        for n in drawing["nodes"].values():
            assert n["t"] in ("m", "k") and (("id" in n) == (n["t"] == "m"))


# a small world: three BiGG metabolites linked to EcoCyc ids in the three ways the mapping reads, one linked only by
# hand, one not linked at all; and BiGG reactions among them
_COMPOUNDS = {"CPD-A": [("BIGG", "a")], "CPD-B": [("CHEBI", "222")], "CPD-C": [], "CPD-ALIAS": [], "CPD-LONE": [],
              "PROTON": [("BIGG", "h")], "WATER": [("BIGG", "h2o")]}
_BIGG = {"id": "toy",
         "metabolites": [{"id": "a_c", "annotation": {}}, {"id": "b_c", "annotation": {"chebi": ["CHEBI:222"]}},
                         {"id": "c_c", "annotation": {"biocyc": ["META:CPD-C"]}},
                         {"id": "g6p_c", "annotation": {}}, {"id": "h_c"}, {"id": "h2o_c"}],
         "reactions": [{"id": "AB", "metabolites": {"a_c": -1, "b_c": 1, "h_c": 1}},
                       {"id": "BC", "metabolites": {"b_c": -1, "c_c": 1}},
                       {"id": "CG", "metabolites": {"c_c": -1, "g6p_c": 1}}]}


def _ecocyc(tmp_path) -> Path:
    lines = []
    for cid, refs in _COMPOUNDS.items():
        lines += [f"UNIQUE-ID - {cid}", f"COMMON-NAME - {cid.lower()}"]
        lines += [f'DBLINKS - ({db} "{v}" NIL |x| 0 NIL NIL)' for db, v in refs] + ["//"]
    (tmp_path / "compounds.dat").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return tmp_path


def test_a_reaction_is_matched_by_its_metabolites_on_the_same_sides(tmp_path, monkeypatch):
    monkeypatch.setitem(escher_mapping.ALIASES, "CPD-ALIAS", "g6p")
    stoich = {
        "R-AB": {"CPD-A[c]": -1, "CPD-B[c]": 1},                        # BiGG counts a proton: left out of both
        "R-AB (reverse)": {"CPD-B[c]": -1, "CPD-A[c]": 1, "PROTON[c]": -1},
        "R-BC": {"CPD-B[c]": -1, "CPD-C[c]": 1, "WATER[c]": 1},
        "R-CG": {"CPD-C[c]": -1, "CPD-ALIAS[c]": 1},                    # linked only by hand
        "R-ALONE": {"CPD-A[c]": -1, "CPD-LONE[c]": 1},                  # a metabolite with no link: not matched
        "R-SIDES": {"CPD-A[c]": 1, "CPD-B[c]": 1},                      # both made: no BiGG reaction does that
        "R-ELSEWHERE": {"CPD-A[p]": -1, "CPD-B[p]": 1},                 # another compartment: not the same reaction
    }
    out = escher_mapping.build(stoich, _BIGG, _ecocyc(tmp_path))
    rx = out["reactions"]
    assert rx["R-AB"] == [["AB", 1]] and rx["R-AB (reverse)"] == [["AB", -1]]
    assert rx["R-BC"] == [["BC", 1]] and rx["R-CG"] == [["CG", 1]]
    for unmatched in ("R-ALONE", "R-SIDES", "R-ELSEWHERE"):
        assert unmatched not in rx
    assert "CPD-LONE" not in out["metabolites"]
    assert out["n_matched"] == len(rx) and out["n_reactions"] == len(stoich)


def test_a_drawn_reactions_flux_adds_the_models_in_the_direction_drawn():
    ticks = 5
    rng = np.random.default_rng(3)
    flux_t = rng.normal(size=(4, ticks)).astype(np.float32)
    flux_t[3] = 0                                                       # the model's, carrying none
    flux_t[1, 2] = np.nan                                               # a tick it did not record
    rxn_ids = ["X", "X (reverse)", "Y", "Z"]
    mapping = {"X": [["DX", 1]], "X (reverse)": [["DX", -1]], "Y": [["DY", -1], ["DX", 1]], "Z": [["DZ", 1]]}
    drawn = {"DX", "DY", "DZ", "DNONE"}
    net, members = metabolism_routes.drawn_fluxes(rxn_ids, flux_t, mapping, drawn)
    want = flux_t[0].astype(np.float64) - flux_t[1].astype(np.float64)
    assert np.allclose(net["DX"][[0, 1, 3, 4]], want[[0, 1, 3, 4]])
    assert np.isnan(net["DX"][2]), "a tick one of its reactions did not record is not recorded, not a sum without it"
    assert np.allclose(net["DY"], -flux_t[2]), "a reaction matching two drawn ones counts toward one, the first"
    assert {m["id"] for m in members["DX"]} == {"X", "X (reverse)"}
    assert not np.any(net["DZ"]) and "DZ" in net, "the model's reaction with no flux is a zero flux"
    assert "DNONE" not in net, "a drawn reaction the model has none of has no flux at all, not a zero one"
    sig = metabolism_routes._sig(net["DX"])
    assert sig[2] is None and all(isinstance(v, (int, float)) for k, v in enumerate(sig) if k != 2)
