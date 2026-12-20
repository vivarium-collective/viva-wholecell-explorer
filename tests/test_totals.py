"""The proteins' totals a comparison tests (totals.py): the listener's, cross-checked against the sum of each one's
forms; and the generations replicates share, which are left out."""
from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import comparison_routes as routes
from viva_wholecell_explorer import samples, totals

N = 30
MONS = [f"P{i}" for i in range(N)]
#: P0-P19 free and in a complex of two; P20-P24 also in the active machine; P25-P29 also on promoters
REG = {"monomers": {m: {"index": i} for i, m in enumerate(MONS)},
       "membership": {m: [[f"{m}[c]", 1.0], [f"C{i}[c]", 2.0]] for i, m in enumerate(MONS)},
       "machinery": {m: {"machine": 1.0} for m in MONS[20:25]},
       "tf_parts": {m: [[j, 2.0]] for j, m in enumerate(MONS[25:])},
       "tfs": [{"id": f"TF{j}"} for j in range(5)]}
DECL = {"column": "totals", "machinery": "n_{}", "bound": [["bound_list", "count"], ["bound_sum", "step"]]}


def _cell():
    counts = {f"P{i}[c]": 10.0 + i for i in range(N)} | {f"C{i}[c]": 5.0 + i for i in range(N)}
    bound = {f"TF{j}": 3.0 + j for j in range(5)}
    total = {m: counts[f"{m}[c]"] + 2 * counts[f"C{i}[c]"] + (100.0 if 20 <= i < 25 else 0.0)
             + (2 * bound[f"TF{i - 25}"] if i >= 25 else 0.0) for i, m in enumerate(MONS)}
    return counts, bound, total


def _extra(total, bound=None, machine=None, name="bound0"):
    return ({f"total:{m}": v for m, v in total.items()} | {f"{name}:{t}": v for t, v in (bound or {}).items()}
            | ({"unit:machine": machine} if machine is not None else {}))


def test_a_total_that_agrees_with_the_forms_is_the_listeners():
    counts, bound, total = _cell()
    got, how = totals.every_copy(counts, _extra(total, bound, 100.0), REG)
    assert got == {m + totals.SUFFIX: v for m, v in total.items()}
    assert how == {"listener": N, "summed": [], "none": [], "complexes": 0, "no_complex": []}


@pytest.mark.parametrize("bad", ["P3", "P22", "P27"])              # plain; in the machine; on promoters
def test_a_total_that_disagrees_is_replaced_by_the_sum_of_the_forms(bad):
    counts, bound, total = _cell()
    got, how = totals.every_copy(counts, _extra(dict(total, **{bad: total[bad] + 5000}), bound, 100.0), REG)
    assert got[bad + totals.SUFFIX] == pytest.approx(total[bad]) and how["summed"] == [bad] and how["listener"] == N - 1


def test_a_listener_in_another_models_order_is_not_used():
    counts, bound, total = _cell()
    shifted = dict(zip(MONS, list(total.values())[1:] + [total["P0"]]))
    got, how = totals.every_copy(counts, _extra(shifted, bound, 100.0), REG)
    assert how["listener"] == 0 and got["P3[total]"] == total["P3"]          # summed from its counted forms
    assert set(how["none"]) == set(MONS[25:])                                 # what is on promoters cannot be checked


def test_machinery_a_run_did_not_count_is_what_its_proteins_agree_on():
    counts, bound, total = _cell()
    got, how = totals.every_copy(counts, _extra(dict(total, P21=9999.0), bound), REG)
    assert got["P21[total]"] == pytest.approx(total["P21"]) and how["summed"] == ["P21"]


def test_copies_on_promoters_come_from_the_record_that_agrees_or_there_is_no_total():
    counts, bound, total = _cell()
    wrong = _extra(total, {t: v * 900 for t, v in bound.items()}, 100.0)
    got, how = totals.every_copy(counts, wrong, REG)
    assert how["none"] == MONS[25:] and "P27[total]" not in got
    got, how = totals.every_copy(counts, wrong | {f"bound1:{t}": v for t, v in bound.items()}, REG)
    assert how["none"] == [] and got["P27[total]"] == total["P27"]


def test_a_sample_without_every_form_or_without_the_listener_has_no_total_it_cannot_make():
    counts, bound, total = _cell()
    some = {k: v for k, v in counts.items() if k != "C3[c]"}
    assert "P3[total]" not in totals.every_copy(some, _extra(total, bound, 100.0), REG)[0]
    assert totals.every_copy({"X[c]": 1.0}, {}, REG) == ({}, None)


def test_recorded_lists_are_read_as_the_model_says():
    import pyarrow as pa
    t = pa.table({"bound_list": [None, [0, 2, 2], []], "bound_sum": [[1, 1, 1], [2, 1, 4], [5, 1, 4]], "n_machine": [7, 8, 9]})
    a = samples._stack(t, [("bound_list", ["a", "b", "c"], "count"), ("bound_sum", ["a", "b", "c"], "step"),
                           ("n_machine", ["m"], None), ("absent", ["z"], None)], 3)
    nan = np.nan
    assert np.array_equal(a, [[nan] * 3 + [nan] * 3 + [7, nan], [1, 0, 2, 1, 0, 3, 8, nan], [0, 0, 0, 3, 0, 0, 9, nan]], equal_nan=True)
    assert [x[0] for x in totals.wanted(DECL, REG)] == ["totals", "bound_list", "bound_sum", "n_machine"] and totals.wanted(None, REG) == []


# -- generations that replicates share ------------------------------------------------------------------------------

def _lineage(d, gens):
    """A distilled lineage: ``gens``, one mean count per generation, all divided."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    d.mkdir()
    pq.write_table(pa.table({"global_time": [0.0, 60.0] * len(gens), "generation": [g for g in range(1, len(gens) + 1) for _ in (0, 1)],
                             "agent_id": ["0" * g for g in range(1, len(gens) + 1) for _ in (0, 1)],
                             "x_count": [v for m in gens for v in (m - 1.0, m + 1.0)]}), d / "distilled.pq")
    (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"x_count": "X[c]"}}))
    (d / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": d.name, "seed": 0},
        "gens": [{"gen": g, "agent_id": "0" * g, "divided": True} for g in range(1, len(gens) + 1)]}))
    return {"lineage": str(d)}


def _results(tmp_path, monkeypatch, a, b):
    monkeypatch.setattr(routes, "_volume", lambda h, lin: None)
    h = SimpleNamespace(models=None, index=None, regulation=lambda: {}, _run=lambda q: None)
    groups = [{"name": n, "samples": [_lineage(tmp_path / f"{n}{i}", g) for i, g in enumerate(gs)]} for n, gs in (("a", a), ("b", b))]
    return routes.results(h, {"name": "t", "groups": groups, "value": {"per": "cell"}})


def test_a_generation_that_replicates_share_is_left_out_of_every_replicate(tmp_path, monkeypatch):
    res = _results(tmp_path, monkeypatch, [[10, 20, 30], [10, 24, 34]], [[50, 60, 70], [52, 66, 76]])
    assert res["means"] == [[27.0], [68.0]]                          # generation 1 (10, 10) out, of both variants
    rows = dict(res["methods_rows"])
    assert rows["Shared generations"].startswith("Generation 1 excluded") and "Shared generations" in res["methods"]


def test_generations_that_differ_all_count_and_identical_replicates_are_said_to_be(tmp_path, monkeypatch):
    res = _results(tmp_path, monkeypatch, [[10, 20], [12, 24]], [[50, 60], [52, 66]])
    assert res["means"] == [[16.5], [57.0]] and "Shared generations" not in dict(res["methods_rows"])
    (tmp_path / "twins").mkdir()
    res = _results(tmp_path / "twins", monkeypatch, [[10, 20], [10, 20]], [[50, 60], [52, 66]])
    assert "not independent" in dict(res["methods_rows"])["Warning"] and res["means"][0] == [15.0]


def test_two_variants_that_start_alike_do_not_share(tmp_path):
    assert routes.shared_gens([[{1: "x", 2: "y"}], [{1: "x", 2: "z"}]]) == set()
    assert routes.shared_gens([[{1: "x", 2: "y"}, {1: "x", 2: "q"}], [{1: "k"}]]) == {1}


def test_fewer_generations_of_a_lineage_just_read_come_from_its_values_not_its_files(tmp_path, monkeypatch):
    calls = []

    def read(lineage, s, vol, extra=(), digests=None, parts=None):
        calls.append(s.get("skip"))
        gens = {1: np.array([10.0, 1.0]), 2: np.array([20.0, 3.0])}
        digests.update({1: "a", 2: "b"})
        parts.update(names=["X[c]", "Y[c]"], gens=gens)
        return samples.mean_of(parts["names"], list(gens.values()))
    monkeypatch.setattr(samples, "lineage_values", read)
    monkeypatch.setattr(routes, "_volume", lambda h, lin: None)
    h = SimpleNamespace(models=SimpleNamespace(default=SimpleNamespace(index_dir=str(tmp_path / "index"))))
    x, s = _lineage(tmp_path / "lin", [10, 20]), samples.settings(None)
    assert routes._lineage_values(h, x, s) == ({"X[c]": 15.0, "Y[c]": 2.0}, {1: "a", 2: "b"})
    assert routes._lineage_values(h, x, dict(s, skip=[1])) == ({"X[c]": 20.0, "Y[c]": 3.0}, {2: "b"}) and calls == [None]


# -- complexes: no listener, so the sum of their forms --------------------------------------------------------------

#: C0 only free; C1 also two to a larger C2; C3 also in the machine; TF0 a complex that binds promoters
CREG = dict(REG, complex_membership={"C0": [["C0[c]", 1.0]], "C1": [["C1[c]", 1.0], ["C2[c]", 2.0]], "C2": [["C2[c]", 1.0]],
                                     "C3": [["C3[c]", 1.0]], "TF0": [["TF0[c]", 1.0]]},
            complex_machinery={"C3": {"machine": 3.0}})


def test_a_complex_found_elsewhere_has_a_total_of_every_form():
    counts, bound, total = _cell()
    counts = counts | {"TF0[c]": 4.0}
    assert totals.elsewhere(CREG) == {"C1", "C3", "TF0"}
    for machine in (100.0, None):                                  # counted, or what the proteins agree on
        got, how = totals.every_copy(counts, _extra(total, bound, machine), CREG)
        assert {c: got.get(c + totals.SUFFIX) for c in ("C0", "C1", "C3", "TF0")} == {
            "C0": None, "C1": 6.0 + 2 * 7.0, "C3": pytest.approx(8.0 + 300.0), "TF0": 4.0 + bound["TF0"]}
        assert how["complexes"] == 3 and how["no_complex"] == [] and how["listener"] == N


def test_a_complex_with_a_form_not_recorded_or_not_confirmed_has_no_total():
    counts, bound, total = _cell()
    got, how = totals.every_copy(counts, _extra(total, {t: v * 900 for t, v in bound.items()}, 100.0), CREG)
    assert how["no_complex"] == ["TF0"] and "TF0[total]" not in got and got["C1[total]"] == 20.0


def test_a_complex_counts_as_one_by_its_total_and_as_free_by_its_free_copies():
    h = SimpleNamespace(regulation=lambda: CREG, index=SimpleNamespace(entries={c: {"kind": "complex"} for c in ("C0", "C1")} | {"C3": {"kind": "modified protein"}}))
    of = routes.kind_of(h, True)
    assert [of(s) for s in ("C0[c]", "C1[c]", "C1[total]", "C3[total]", "P1[c]", "P1[total]")] == [
        "complexes", "free", "complexes", "other", "free", "proteins"]
    assert [routes.kind_of(h)(s) for s in ("C1[c]", "P1[c]")] == ["complexes", "proteins"]


def test_the_generations_left_out_are_said_where_the_value_is_described():
    s = samples.settings({"per": "um3"})
    assert "all complete generations (equal" in samples.describe_brief(s)
    assert "all complete generations except 1 (equal" in samples.describe_brief(dict(s, skip=[1]))
