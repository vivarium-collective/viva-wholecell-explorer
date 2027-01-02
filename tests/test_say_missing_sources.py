"""A value whose source the model does not give says "no source given", where the model gives others' sources."""
from __future__ import annotations

import pytest

from viva_wholecell_explorer import regulation


def _view(sources):
    reg = {"sources": sources, "tfs": [{"id": "TF", "gene": "tf", "targets": []}], "monomers": {"P": {
               "id": "P[c]", "index": 0, "cistron": 0, "half_life_min": 600.0, "length": 10, "translation_efficiency": 1.5, "te_percentile": 0.5}},
           "cistrons": [{"id": "G_RNA", "gene_id": "G", "tus": [0], "is_mRNA": True, "half_life_min": None, "mrna_pos": 0}],
           "tus": [{"id": "TU[c]", "cistrons": [0], "basal_prob": 0.1, "ppgpp_fold": 1.2, "half_life_min": 5.0, "coordinate": 1, "forward": True,
                    "is_mRNA": True, "tfs": [{"tf": 0, "fold_bound": 2.0}], "attenuation_adj": None, "attenuation_pos": None, "mrna_pos": 0}]}
    return reg


@pytest.fixture
def made(monkeypatch):
    monkeypatch.setattr(regulation, "_resolve", lambda *a: {"tus": [0], "cistrons": [0], "monomer": "P", "tf": None, "subunits": None})
    return lambda sources: regulation.expression_view(_view(sources), "P")


def test_a_missing_source_is_marked_only_where_the_model_gives_sources(made):
    rec = {"what": "protein half-life", "kind": "measured"}
    got = made({"monomers": {"P": {"half_life": rec}}})
    assert got["monomer"]["half_life_source"] == rec
    assert got["monomer"]["te_source"] == {"missing": True}
    assert got["tus"][0]["tfs"][0]["source"] == {"missing": True}
    assert got["cistrons"][0]["half_life_source"] is None          # no value: nothing whose source could be given
    none = made({})                                                # a model that gives no sources at all
    assert none["monomer"]["te_source"] is None and none["tus"][0]["tfs"][0]["source"] is None
