"""What the browse lists say, sort and filter: each value worked out by hand on a small made-up model. Needs no model."""
from __future__ import annotations

from types import SimpleNamespace as NS

import numpy as np
import pytest

from viva_wholecell_explorer import catalog
from viva_wholecell_explorer.name_index import NameIndex


def _entry(eid, kind, name=None, short=None, tags=("c",), **more):
    return {eid: {"name": name or eid, "short": short, "kind": kind, "in_model": True, "total_count": 3, "n_reactions": 1,
                  "compartments": [{"tag": t, "species": f"{eid}[{t}]"} for t in tags], "texts": [], **more}}


def _index(*entries, reactions=None, compartments=None):
    return NameIndex(entries={k: v for e in entries for k, v in e.items()}, reactions=reactions or {},
                     meta={"compartments": compartments or {"c": "cytosol", "p": "periplasm"}})


def _rx(kind="metabolic", stoich=None, catalysts=()):
    return {"type": kind, "stoich": stoich or {"A[c]": -1.0}, "reversible": False, "catalysts": list(catalysts), "base": None, "transport": False}


def _run(ids, start, changes, writers=(), **more):
    """A recording of two time steps; changes: molecule -> [(step, writer, change)]."""
    rows = [r for i in ids for r in changes.get(i, [])]
    t, w, d = (np.array(x, int) for x in zip(*rows)) if rows else (np.array([], int),) * 3
    return NS(times=[0.0, 1.0], bulk_ids=list(ids), species_index={s: k for k, s in enumerate(ids)}, initial=np.array(start), tick=t, writer=w, delta=d,
              offsets=np.cumsum([0] + [len(changes.get(i, [])) for i in ids]), writers=[{"path": p, "label": p} for p in writers], **more)


def _keys(cols):
    return [c["key"] for c in cols]


def _by_id(rows):
    return {r["id"]: r for r in rows}


# ---- molecules -------------------------------------------------------------------------------------------------

def test_a_metabolite_is_listed_by_its_short_name_else_its_name():
    rows = catalog.metabolites(_index(_entry("GLC", "metabolite", "D-glucose", "glucose"), _entry("ATP", "metabolite", "adenosine triphosphate")))[1]
    assert {i: (r["name"], r["full"]) for i, r in _by_id(rows).items()} == {
        "GLC": ("glucose", "D-glucose"), "ATP": ("adenosine triphosphate", "adenosine triphosphate")}


def _proteins():
    reg = {"tus": [], "tfs": [], "cistrons": [{"tus": [], "gene_id": "G"}],
           "monomers": {"P": {"cistron": 0, "half_life_min": 20.0, "translation_efficiency": None, "te_percentile": None}}}
    return _entry("P", "protein", tags=("c", "p")), reg


def test_the_protein_list_has_a_runs_columns_only_with_a_run():
    e, reg = _proteins()
    run = _run(["P[c]", "P[p]"], [10, 1], {"P[c]": [(0, 0, 5), (1, 0, -2)], "P[p]": [(1, 0, 1)]})
    cols, rows, _, _ = catalog.proteins(_index(e), reg)
    assert not any(c["run"] for c in cols) and "start" not in rows[0]
    cols, rows, _, _ = catalog.proteins(_index(e), reg, run)
    assert [c["key"] for c in cols if c["run"]] == ["start", "end", "net"]
    assert (rows[0]["start"], rows[0]["end"], rows[0]["net"]) == (11, 15, 4)


@pytest.mark.parametrize("compartments, shown", [({"c": "cell"}, False), ({"c": "cytosol", "p": "periplasm"}, True)])
def test_where_a_molecule_is_is_a_column_only_when_the_model_has_more_than_one_place(compartments, shown):
    e, reg = _proteins()
    index = _index(e, _entry("CPX", "complex"), reactions={"F": _rx("complexation", {"CPX[c]": 1.0})}, compartments=compartments)
    for cols in (catalog.proteins(index, reg)[0], catalog.complexes(index, {})[0]):
        assert ("compartments" in _keys(cols)) is shown


def test_a_complex_says_what_it_is_made_of_and_how_it_forms():
    index = _index(_entry("CPX", "complex"), _entry("P", "protein", short="PrtP"), _entry("Q", "protein", short="PrtQ"), _entry("X-CPLX", "complex"),
                   reactions={"F": _rx("complexation", {"P[c]": -2.0, "Q[c]": -1.0, "CPX[c]": 1.0})})
    rows = catalog.complexes(index, {"complexes": {"CPX": [{"monomer": "P", "n": 2}, {"monomer": "Q", "n": 1}]}})[1]
    assert [r["id"] for r in rows] == ["CPX"]                              # nothing forms the other
    assert (rows[0]["subunits"], rows[0]["n_subunits"], rows[0]["formed_by"]) == ("2× PrtP, PrtQ", 2, "complex formation")


def test_a_transcription_factor_counts_the_units_it_raises_and_lowers():
    reg = {"tfs": [{"id": "T", "gene": "trpR", "index": 0, "targets": [{"fold_bound": f} for f in (1.5, 3.0, 0.2, 1.0)]}]}
    (r,) = catalog.tfs(_index(_entry("T", "protein")), reg)[1]
    assert (r["name"], r["activates"], r["represses"], r["no_effect"]) == ("TrpR", 2, 1, 1)


def test_a_transcription_unit_is_listed_by_its_name():
    unit = {"cistrons": [0], "tfs": [], "is_rRNA": False, "is_tRNA": False, "is_mRNA": True}
    reg = {"tfs": [], "cistrons": [{"gene_id": "G"}], "tus": [dict(unit, id="TU1[c]"), dict(unit, id="TU2[c]")]}
    rows = catalog.tus(_index(_entry("TU1", "transcription unit", "thrLABC")), reg)[1]
    assert [(r["name"], r["full"]) for r in rows] == [("thrLABC", "TU1"), ("TU2", "")]


# ---- reactions, processes, tracked molecules -------------------------------------------------------------------

def test_a_reactions_kinetics_may_be_listed_under_its_reverse_and_three_enzymes_are_named():
    index = _index(reactions={"R": _rx(catalysts=["E1[c]", "E2[c]", "E3[c]", "E4[c]"]), "S": _rx(catalysts=["E1[c]", "E2[c]", "E3[c]"]), "U": _rx()})
    reg = {"sources": {"kinetics": {"R (reverse)": {"rows": [1], "used_in_fba": True}, "S": {"rows": [1]}}}}
    rows = _by_id(catalog.reactions(index, reg)[1])
    assert {i: (r["enzymes"], r["kinetics"], r["fba_target"]) for i, r in rows.items()} == {
        "R": ("E1, E2, E3…", True, True), "S": ("E1, E2, E3", True, False), "U": ("", False, False)}


def test_a_slow_reaction_still_ran_and_the_solvers_noise_did_not():
    rates = {"R": {"forward": 0.5, "reverse": None, "net": 0.5}, "S": {"forward": 1e-9, "reverse": None, "net": 1e-9}}
    cols, rows, _, summary = catalog.reactions(_index(reactions={"R": _rx(), "S": _rx()}), {}, NS(of=rates.get))
    assert {r["id"]: (r["rate"], r["ran"]) for r in rows} == {"R": (0.5, True), "S": (0.0, False)} and summary["ran"] == 1


CAT = {"processes": {"a/met": {"label": "Metabolism", "kind": "process", "process_class": "x.Metabolism"},
                     "a/idle": {"label": "Idle", "kind": "process", "process_class": "x.Idle"},
                     "a/mass": {"label": "Mass", "kind": "listener", "process_class": "x.Mass"}}}


def test_each_process_says_what_it_made_and_used_and_zero_when_it_did_nothing():
    run = _run(["A[c]", "B[c]"], [0, 9], {"A[c]": [(0, 0, 5), (1, 0, 2)], "B[c]": [(1, 0, -4)]}, writers=["a/met"])
    _, rows, filters, _ = catalog.processes(CAT, run)
    assert {r["name"]: (r["made"], r["used"], r["touched"]) for r in rows} == {"Metabolism": (7, 4, 2), "Idle": (0, 0, 0), "Mass": (0, 0, 0)}
    assert [f["key"] for f in filters] == ["biological", "k:listener", "k:process", "changed_molecules"]


def test_a_run_that_kept_no_changes_by_process_gives_the_process_list_no_counts():
    cols, rows, filters, _ = catalog.processes(CAT, NS(times=[0.0]))
    assert not any(c["run"] for c in cols) and "made" not in rows[0] and [f["key"] for f in filters] == ["biological", "k:listener", "k:process"]


def test_a_tracked_molecule_says_which_process_created_and_removed_it():
    run = NS(has_unique=True, unique_types=["RNA"], writers=[{"path": "a/met"}, {"path": "a/other"}], unique_counts=lambda t: np.array([3, 9, 5]),
             writer_unique=lambda: {0: {"RNA": (6, 0)}, 1: {"RNA": (0, 4)}})
    (r,) = catalog.unique(_index({"unique:RNA": {"name": "RNA", "total_count": 3, "texts": []}}), CAT, run)[1]
    assert (r["start"], r["end"], r["lo"], r["hi"], r["created"], r["removed"]) == (3, 5, 3, 9, 6, 4)
    assert r["by"] == "Metabolism +6/−0; other +0/−4"


# ---- parameters ------------------------------------------------------------------------------------------------

def test_each_amino_acid_constant_says_where_it_comes_from():
    f = lambda name: {"file": name, "line": 1, "url": "u/" + name}                                              # noqa: E731
    aa = {"id": "TRP", "source": f("aa"), "fit": f("fit"), "ki": 5, "ki_file_mM": [0.002, 0.001], "kcat_fwd": 9, "max_import": 7, "uptake_measured": 0.2,
          "uptake_source": f("uptake"), "export_kcat": 2, "synthetase_km": 4, "synthetase_km_default": True, "trna_km": 1, "kms_file": f("kms"),
          "kd_rela": 3, "default_sources": {"synthetase_km": f("default"), "kd_rela": f("rela")}}
    rows = {r["id"].split("::")[1]: r for r in catalog._aa_rows([aa, {"id": "GLY", "source": f("aa"), "synthetase_km": 1, "synthetase_km_default": True,
                                                                     "max_import": 2, "fit": f("fit")}], str) if r["href_id"] == "TRP"}
    assert {k: r["src"] for k, r in rows.items()} == {"ki": "aa:1", "kcat_fwd": "aa:1", "max_import": "uptake:1", "export_kcat": "fit:1",
                                                     "synthetase_km": "default:1", "trna_km": "kms:1", "kd_rela": "rela:1"}
    assert rows["ki"]["note"] == "file range 1–2 µM" and rows["kcat_fwd"]["note"] != rows["ki"]["note"]
    assert rows["max_import"]["note"] == "fitted to a measured uptake of 0.2 mmol/g/h"
    assert rows["synthetase_km"]["note"] == "default (no measurement)" and rows["trna_km"]["note"] == "mean of metabolism_kinetics.tsv rows"


def test_an_uptake_that_was_not_measured_is_not_said_to_be():
    (r,) = catalog._aa_rows([{"id": "GLY", "max_import": 2, "source": {"file": "aa", "line": 1}}], str)
    assert (r["note"], r["src"]) == ("fitted", "aa:1")


REG = {"tus": [], "monomers": {}, "tfs": [], "cistrons": []}


def test_the_parameter_lists_give_the_models_values():
    at = {"file": "f.tsv", "line": 4, "url": "u", "key": "k"}
    src = {"parameters": [{"name": "k1", "value": 2, "units": "1/s", "status": "as in the file", "kind": "measured", "note": "", "source": at}],
           "mass_fractions": [{"id": "protein", "label": "Protein", "model": 0.5, "kind": "fitted", "source": at}]}
    index = _index(reactions={"F": _rx("complexation"), "G": _rx("complexation"), "R": _rx()})
    reg = dict(REG, sources=src)
    (k1,) = catalog.parameters(index, reg, {}, "scalars")[1]
    assert (k1["value"], k1["units"], k1["src"]) == (2, "1/s", "f.tsv:4")
    (m,) = catalog.parameters(index, reg, {}, "mass_fractions")[1]
    assert m["value"] == 50                                                # per cent
    assert catalog.param_counts(reg, {}, index)["complexation"] == 2


def test_a_units_ppgpp_response_opens_the_file_of_its_first_gene():
    data = lambda n: {"gene": n, "used_log2fc": -1.5, "used_data": True, "data": {"source": {"file": n, "line": 2, "url": "u/" + n}}}      # noqa: E731
    reg = dict(REG, tus=[{"id": "TU1[c]", "ppgpp_fold": 0.4, "tfs": []}, {"id": "TU2[c]", "ppgpp_fold": 0.5, "tfs": []}],
               sources={"tus": {"0": {"ppgpp": {"genes": [data("g1")]}}, "1": {"ppgpp": {"genes": [data("g2"), data("g3")]}}}})
    assert [(r["measured"], r["src"], r["href_src"]) for r in catalog.parameters(_index(), reg, {}, "ppgpp")[1]] == [
        ("g1 -1.50", "g1:2", "u/g1"), ("g2 -1.50, g3 -1.50", "g2:2", "u/g2")]


# ---- beside another run, model or comparison -------------------------------------------------------------------

def _built(*rows, cols=("name", "value"), kind="num"):
    return ([catalog.col(k, k, "link" if k == "name" else kind) for k in cols], list(rows), [], {"total": len(rows)})


def test_a_partly_recorded_run_gives_a_net_change():
    rec = {"A": {"what": ["count"], "start": 10.0, "end": 4.0}, "B": {"what": ["m: x"]}}
    rows = _by_id(catalog.overlay_recorded(_built({"id": "A"}, {"id": "B"}, {"id": "C"}), rec, "proteins")[1])
    assert (rows["A"]["start"], rows["A"]["end"], rows["A"]["net"]) == (10, 4, -6)
    assert "net" not in rows["B"] and [rows[i]["recorded"] for i in "ABC"] == [True, True, False]


@pytest.mark.parametrize("v, other, text", [(1234, 1233, "1,234"), (12345, 1, "12,345"), (0.123456, 0.123401, "0.1235"), (2.0, None, "2")])
def test_a_number_has_as_many_digits_as_tell_it_from_the_other(v, other, text):
    assert catalog._short(v, other) == text


def test_a_refitted_value_says_its_ratio_to_the_reference():
    assert catalog.setup_text({"kind": "refit", "sub_label": "TF effect", "value": 6.0, "ref": 4.0}, "main") == "fitted value changed: TF effect, ratio 1.5 (this ÷ reference)"


def test_a_comparisons_result_is_found_by_the_molecule_a_row_opens():
    res = {"name": "c", "methods": {}, "molecules": ["A[c]", "B[c]"], "contrasts": [{"name": "x"}], "q": [[0.01, None]], "lfc": [[2.0, 0.5]], "call": [[1, 0]],
           "status": [["tested", "too rare"]], "groups": [{"name": "x", "n": 2}]}
    rows = _by_id(catalog.overlay_comparison(_built({"id": "param:A", "href_id": "A"}, {"id": "B"}, {"id": "C"}), res)[1])
    assert (rows["param:A"]["cmpg0_lfc"], rows["param:A"]["cmpg0_q"], rows["param:A"]["cmpg_called"]) == (2, 0.01, True)
    assert rows["B"]["cmpg0_lfc"] == 0.5 and "cmpg0_lfc" not in rows["C"]


def test_the_other_models_columns_stand_beside_this_ones():
    built = catalog.overlay_model(_built({"id": "A"}, cols=("name", "units", "value", "src"), kind="val"),
                                  {"pairs": {"A": {"id": "a", "name": "a", "basis": "name", "value": 3}}}, "this", "that")
    cols = catalog.overlay_model_value(built, "that")[0]
    assert _keys(cols) == ["name", "vs", "units", "value", "vs_value", "src"]
    assert cols[4]["kind"] == "val"
    kinds = catalog.overlay_model_value(([catalog.col("name", "n", "link"), catalog.col("value", "v", "val"), catalog.col("n", "n", "num")], [], [], {}), "that")[0]
    assert next(c["kind"] for c in kinds if c["key"] == "vs_value") == "val"


def test_two_counterparts_are_added_and_said_to_be():
    cols = [catalog.col("name", "Process", "link"), catalog.col("made", "Made", "num", True), dict(catalog.col("touched", "Touched", "num", True), sums=False)]
    theirs = (cols, [{"id": "a", "name": "one", "made": 2, "touched": 1}, {"id": "b", "name": "two", "made": 3, "touched": 1}])
    built = (cols, [{"id": "A", "vs_match": True, "vs_ids": ["a", "b"]}, {"id": "B", "vs_match": True, "vs_ids": ["a"]}], [], {})
    two, one = catalog.overlay_model_run(built, theirs, "that", "r")[1]
    assert (two["vs_made"], two["vs_touched"], two["vs_sum"]) == (5, None, "the sum of its 2 counterparts in that's run: one, two")
    assert (one["vs_made"], one["vs_touched"]) == (2, 1) and "vs_sum" not in one


# ---- filters and order -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("f, kept, left_out", [
    ("fba_active", [{"made": 1}, {"made": 0, "used": 2}, {"made": None, "used": 2}], [{"made": 0, "used": 0}, {"made": None, "used": None}]),
    ("low_copies", [{"end": 9}, {"end": 0}], [{"end": 10}, {"end": None}]),
    ("off_when_bound", [{"value": 0.0}], [{"value": 0.01}, {"value": 0.5}, {"value": None}]),
    ("activator", [{"activates": 1}], [{"activates": 0}, {}]),
    ("repressor", [{"represses": 1}], [{"represses": 0}, {}]),
    ("transport", [{"moves": "A c → p"}], [{"moves": "A (c) → B (p)", "crosses": True}, {}]),
    ("fba_target", [{"fba_target": True}], [{"fba_target": False}]),
    ("ran", [{"ran": True}], [{"ran": False}]),
    ("never_ran", [{"type_key": "metabolic", "ran": False}], [{"type_key": "metabolic", "ran": True}, {"type_key": "complexation"}])])
def test_a_filter_keeps_what_its_label_says(f, kept, left_out):
    n, rows = catalog.query([*left_out, *kept], filters=[f])
    assert rows == kept and n == len(kept)


def test_a_yes_or_no_column_sorts_and_leaves_what_is_blank_last():
    rows = [{"id": "no", "x": False}, {"id": "blank", "x": None}, {"id": "yes", "x": True}]
    assert [r["id"] for r in catalog.query(rows, sort="x")[1]] == ["yes", "no", "blank"]
    assert [r["id"] for r in catalog.query(rows, sort="x", desc=False)[1]] == ["no", "yes", "blank"]


@pytest.mark.parametrize("mark", ["recorded", "behav_diff", "setup_diff", "vs_match"])
def test_marked_rows_come_first_whatever_the_sort(mark):
    rows = [{"id": "a", "v": 3}, {"id": "b", "v": 1, mark: True}, {"id": "c", "v": 2}]
    assert [r["id"] for r in catalog.query(rows, sort="v")[1]] == ["b", "a", "c"]
