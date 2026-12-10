"""A model that does not give a value shows nothing for it, never a made-up one.

Models differ in what they give: the E. coli models fit a translation efficiency, a basal probability and
a ppGpp response for every unit; viva-mgen gives none of these. The Parameters page counts and lists only
the values a model gives, and labels follow the model's own compartments.
"""
from __future__ import annotations

from types import SimpleNamespace

from viva_wholecell_explorer import catalog
from viva_wholecell_explorer.name_index import NameIndex


def _model(given):
    """A small synthetic model: three proteins on three units, ``given`` (a set of indices) saying which
    of them have a translation efficiency, a basal probability and a ppGpp response. Not monotone: the
    given ones are not the first ones."""
    tus, monomers, entries = [], {}, {}
    for i in range(3):
        g = i in given
        tus.append({"id": f"TU{i}[c]", "cistrons": [i], "is_mRNA": True, "is_rRNA": False, "is_tRNA": False,
                    "basal_prob": 0.1 * (i + 1) if g else None, "ppgpp_fold": 1.5 + i if g else None, "tfs": []})
        monomers[f"P{i}"] = {"index": i, "id": f"P{i}[c]", "cistron": i, "half_life_min": 10.0 * (i + 1),
                             "translation_efficiency": 0.5 + i if g else None,
                             "te_percentile": i / 3 if g else None, "length": 100}
        entries[f"TU{i}"] = entries[f"P{i}"] = {"short": f"x{i}", "name": f"x{i}"}
    reg = {"tus": tus, "monomers": monomers, "tfs": [], "cistrons": [], "sources": {}, "attenuated": []}
    return SimpleNamespace(entries=entries, reactions={}, meta={}), reg


def test_the_parameters_page_counts_and_lists_only_the_values_a_model_gives():
    given = {0, 2}
    index, reg = _model(given)
    counts = catalog.param_counts(reg, {"processes": {}}, index)
    for sub, per_unit in (("translation_efficiency", 1), ("basal_prob", 1), ("ppgpp", 2)):
        _, rows, _, _ = catalog.parameters(index, reg, {"processes": {}}, sub)
        assert len(rows) == len(given), sub
        assert all(r["value"] is not None for r in rows), sub
        assert counts[sub] == per_unit * len(rows), sub
    # a half-life is counted for every protein: an empty one is a real value for the E. coli models
    # (a degradation rate of 0, an infinite half-life)
    assert counts["protein_half_life"] == len(reg["monomers"])


def test_a_model_that_gives_every_value_keeps_every_row():
    index, reg = _model({0, 1, 2})
    counts = catalog.param_counts(reg, {"processes": {}}, index)
    assert counts["translation_efficiency"] == counts["basal_prob"] == len(reg["tus"])
    assert counts["ppgpp"] == 2 * len(reg["tus"])


def _transport_labels(compartments):
    rxn = {"type": "metabolic", "stoich": {"a[c]": -1.0, "a[e]": 1.0}, "reversible": True, "catalysts": [],
           "base": "T", "transport": True}
    entry = {"name": "a", "short": "a", "kind": "metabolite", "in_model": True, "in_medium": False,
             "n_reactions": 1, "total_count": None, "compartments": [], "medium_mM": None, "texts": [["name", "a"]]}
    index = NameIndex(entries={"a": entry}, reactions={"T": rxn}, meta={"compartments": compartments})
    reg = {"tus": [], "monomers": {}, "tfs": [], "cistrons": [], "complexes": {}, "membership": {}, "sources": {}}
    _, _, filters, _ = catalog.reactions(index, reg)
    return [f["label"].strip() for f in filters if f["key"].startswith("mv:")]


def test_transport_is_across_one_membrane_unless_the_model_has_a_periplasm():
    one = _transport_labels({"c": "cytoplasm", "e": "extracellular"})
    two = _transport_labels({"c": "cytosol", "p": "periplasm", "e": "extracellular"})
    assert one and all("both membranes" not in x and "periplasm" not in x for x in one), one
    assert two and any("both membranes" in x for x in two), two
