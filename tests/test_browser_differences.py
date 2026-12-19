"""What differs between two runs: their models and their perturbations (differences.py)."""
from __future__ import annotations

from types import SimpleNamespace

from viva_wholecell_explorer.differences import by_entity, model_diff, perturbation_diff


class _Cat:
    """A stand-in for catalog.parameters: each model's rows per subcategory."""
    def __init__(self, rows):
        self.rows = rows

    def parameters(self, idx, reg, cat, sub):
        return None, idx.rows.get(sub, []), None, None


def _model(entries, reactions, rows):
    return SimpleNamespace(entries={k: {"in_model": True, "name": k, "kind": "protein"} for k in entries},
                           reactions={r: {} for r in reactions}, rows=rows)


def test_inputs_are_all_listed_fitted_values_only_when_they_moved_far():
    a = _model({"P1", "P2", "NEW"}, {"R1", "R2"}, {
        "protein_half_life": [{"id": "P1", "name": "MurD", "value": "1914.7"}, {"id": "P2", "name": "X", "value": "10"}],
        "basal_prob": [{"id": "TU1", "name": "tu1", "value": 1.05}, {"id": "TU2", "name": "tu2", "value": 2.0}]})
    b = _model({"P1", "P2", "GONE"}, {"R1"}, {
        "protein_half_life": [{"id": "P1", "name": "MurD", "value": "0.6"}, {"id": "P2", "name": "X", "value": "10"}],
        "basal_prob": [{"id": "TU1", "name": "tu1", "value": 1.0}, {"id": "TU2", "name": "tu2", "value": 1.0}]})
    d = model_diff(a, {}, b, {}, _Cat(None))
    assert [x["id"] for x in d["species_new"]] == ["NEW"] and [x["id"] for x in d["species_removed"]] == ["GONE"]
    assert d["reactions_new"] == ["R2"] and d["reactions_removed"] == []
    assert [(x["name"], x["value"], x["ref"]) for x in d["inputs"]] == [("MurD", 1914.7, 0.6)]   # any input change
    assert [x["id"] for x in d["refit"]] == ["TU2"]                       # doubled: listed
    assert d["refit_small"]["basal_prob"]["n"] == 1                       # moved 5%: counted, not listed


def test_perturbations_are_compared_knob_by_knob():
    got = perturbation_diff({"TU00259[c]": 0.0013, "A[c]": 1}, {"TU00259[c]": 0.0015, "A[c]": 1}, {"TU00259": 1e-5})
    assert got == [{"key": "TU00259[c]", "entity": "TU00259", "value": 0.0013, "ref": 0.0015, "model_value": None}]
    only_mine = perturbation_diff({"TU00259[c]": 0.0013}, {}, {"TU00259": 1e-5})
    assert only_mine[0]["ref"] is None and only_mine[0]["model_value"] == 1e-5     # the reference's model value


def test_each_entity_gets_what_differs_about_it():
    model = {"inputs": [{"entity": "P1", "sub": "protein_half_life"}], "refit": [], "species_new": [{"id": "NEW"}]}
    ents = by_entity(model, [{"entity": "TU1", "key": "TU1[c]", "value": 1, "ref": None}])
    assert ents["TU1"][0]["kind"] == "perturbation" and ents["P1"][0]["kind"] == "input" and ents["NEW"][0]["kind"] == "new"


def test_a_table_row_says_how_it_was_set_up_differently_whether_or_not_it_was_recorded():
    from viva_wholecell_explorer.catalog import overlay_setup
    cols = [{"key": "name"}, {"key": "rec"}]
    rows = [{"id": "PD03831", "name": "DnaA", "recorded": True}, {"id": "RPLB", "name": "RplB", "recorded": False},
            {"id": "OTHER", "name": "other", "recorded": False}]
    diff = {"ref_label": "the baseline model", "model": {"inputs": [], "refit": []}, "by_entity": {
        "PD03831": [{"kind": "perturbation", "via": "TU00259", "name": "dnaAN-recF", "value": 0.0013, "ref": None}],
        "RPLB": [{"kind": "input", "sub_label": "translation efficiencies", "value": 0.95, "ref": 0.9504}]}}
    c, out, f, summ = overlay_setup((cols, rows, [], {}), diff, "proteins")
    assert summ["setup"] == 2 and f[-1]["key"] == "setup"
    assert [x["key"] for x in c] == ["name", "rec"]                  # no extra column: the row is marked
    assert out[0]["setup"] == "perturbed via transcription unit dnaAN-recF: 0.0013 (not set in the baseline model)"
    assert out[1]["setup"] == "translation efficiencies 0.95 (the baseline model: 0.9504)"    # equal at 3 digits: 4 shown
    assert not out[1]["recorded"] and out[1]["setup_diff"] and not out[2].get("setup_diff")
    # with the model's own value (a unit's basal synthesis probability) the text gives it and the fold
    from viva_wholecell_explorer.catalog import setup_text
    t = setup_text({"kind": "perturbation", "name": "dnaAN-recF", "value": 0.0005, "ref": None,
                    "model_value": 1.091e-05}, "the baseline model")
    assert t == "perturbed: 0.0005 (the baseline model: model default 1.09e-05; ratio 45.8)", t


# -- new and missing, compared with the baseline model ------------------------------------------------

def _fake_catalog(rows_by_kind, params_by_sub=None):
    """A catalog module whose tables are the given rows (id, name), one model at a time."""
    from types import SimpleNamespace

    def table(kind):
        return lambda idx, *a: ([], [{"id": i, "name": n} for i, n in rows_by_kind[idx].get(kind, [])], [], {})
    return SimpleNamespace(**{k: table(k) for k in ("metabolites", "proteins", "complexes", "tus", "tfs", "unique",
                                                     "reactions")},
                           parameters=lambda idx, reg, cat, sub: ([], [{"id": i, "name": i, "value": 1}
                                                                       for i in (params_by_sub or {}).get(idx, {}).get(sub, [])], [], {}))


def test_each_category_lists_what_only_one_model_has():
    from viva_wholecell_explorer.differences import category_diff
    cat = _fake_catalog({"run": {"reactions": [("R1", "r1"), ("R2", "r2")], "proteins": [("P1", "p1")]},
                         "main": {"reactions": [("R1", "r1"), ("R3", "r3")], "proteins": [("P1", "p1")]}})
    got = category_diff("run", None, "main", None, cat)
    assert got == {"reactions": {"new": [{"id": "R2", "name": "r2"}], "missing": [{"id": "R3", "name": "r3"}]}}
    assert category_diff("main", None, "main", None, cat) == {}          # the same model: nothing


def test_a_parameter_only_one_model_has_is_new_or_missing():
    from types import SimpleNamespace
    from viva_wholecell_explorer.differences import model_diff
    cat = _fake_catalog({"run": {}, "main": {}}, {"run": {"binding": ["K1", "K2"]}, "main": {"binding": ["K1", "K3"]}})
    idx = lambda: SimpleNamespace(entries={}, reactions={})                  # noqa: E731
    cat_idx = {"run": "run", "main": "main"}
    a, b = idx(), idx()
    # model_diff passes the index objects on to the catalog: map them back to their names
    real = cat.parameters
    cat.parameters = lambda i, reg, c, sub: real(cat_idx["run"] if i is a else cat_idx["main"], reg, c, sub)
    for k in ("metabolites", "proteins", "complexes", "tus", "tfs", "unique", "reactions"):
        setattr(cat, k, lambda i, *x: ([], [], [], {}))
    po = model_diff(a, {}, b, {}, cat)["params_only"]
    assert po["binding"]["new"] == [{"id": "K2", "name": "K2"}] and po["binding"]["missing"] == [{"id": "K3", "name": "K3"}]
    assert po["binding"]["label"] == "binding constants"


def test_new_reactions_and_one_sided_parameters_are_tied_to_their_entity():
    """Every category marks what differs: a reaction only the run's model has, and a parameter one
    model has and the other lacks (a metabolite's homeostatic target), on the entity it is about."""
    from viva_wholecell_explorer.catalog import setup_text
    model = {"inputs": [], "refit": [], "species_new": [], "reactions_new": ["NEW-RXN"],
             "params_only": {"metabolite_targets": {"label": "metabolite targets", "new": [],
                                                    "missing": [{"id": "P-AMINO-BENZOATE[c]", "name": "4-aminobenzoate"}]}}}
    ents = by_entity(model, [])
    assert ents["NEW-RXN"] == [{"kind": "new"}]
    assert ents["P-AMINO-BENZOATE"][0] == {"kind": "param_missing", "label": "metabolite target"}
    assert setup_text(ents["P-AMINO-BENZOATE"][0], "the baseline model") == \
        "no metabolite target in this model (the baseline model has one)"


def test_a_tf_is_marked_where_its_effects_were_refit():
    from viva_wholecell_explorer.catalog import setup_text
    refit = [{"sub": "tf_effects", "id": f"TU{k}::CPLX0-228", "entity": f"TU{k}", "name": f"unit{k}"} for k in range(7)]
    ents = by_entity({"inputs": [], "refit": refit}, [])
    assert ents["CPLX0-228"] == [{"kind": "tf_refit", "n": 7, "units": ["unit0", "unit1", "unit2", "unit3", "unit4"]}]
    assert ents["TU0"][0]["kind"] == "refit"                                    # the unit keeps its own
    assert setup_text(ents["CPLX0-228"][0], "x") == "fitted TF effect changed on 7 transcription units (unit0, unit1, unit2, unit3, unit4, …)"


def test_a_perturbation_is_marked_on_its_units_basal_probability():
    """Set up differently is about Parameters: a perturbation sets a unit's basal synthesis
    probability, so it is marked on that unit's row there (not in the molecule tables)."""
    from viva_wholecell_explorer.catalog import overlay_setup
    rows = [{"id": "TU00259", "name": "dnaAN-recF"}, {"id": "TU1", "name": "other"}]
    diff = {"ref_label": "the baseline model", "model": {"inputs": [], "refit": []},
            "perturbations": [{"entity": "TU00259", "name": "dnaAN-recF", "value": 0.0005, "ref": None,
                               "model_value": 1.091e-05}]}
    _, out, _, summ = overlay_setup(([{"key": "name"}], rows, [], {}), diff, "parameters", "basal_prob")
    assert summ["setup"] == 1 and out[0]["setup_diff"] and not out[1].get("setup_diff")
    assert out[0]["setup"].startswith("perturbed: 0.0005 (the baseline model: model default 1.09e-05")
    _, _, _, other = overlay_setup(([{"key": "name"}], rows, [], {}), diff, "parameters", "tf_effects")
    assert "setup" not in other                                                   # only that subcategory
