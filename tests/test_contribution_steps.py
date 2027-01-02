"""The level below a process's contribution (contribution_steps.py)."""
from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import contribution_steps as steps
from viva_wholecell_explorer import contributions

REG = {"monomers": {"A": {"index": 0, "cistron": 0}}, "membership": {"A": [["A[c]", 1.0], ["AB[c]", 2.0]]},
       "complexes": {"AB": [{"monomer": "A", "n": 2.0}, {"monomer": "B", "n": 1.0}]},
       "rna_membership": {"R": [["R[c]", 1.0]]}, "cistron_index": {"R": 1},
       "cistrons": [{"mrna_pos": 0, "tus": [0, 1]}, {"mrna_pos": -1, "tus": [1]}],
       "tus": [{"tfs": [{"tf": 0, "delta": -0.2}, {"tf": 1, "delta": 0.0}], "ppgpp_fold": 0.5}, {"tfs": [], "ppgpp_fold": None}],
       "tfs": [{"id": "T0", "gene": "lrp"}, {"id": "T1", "gene": "fis"}]}


class Series:
    """Per-tick quantities, as ExpressionSeries gives them."""
    def __init__(self, **a):
        self.a = {k: np.array(v, float) for k, v in a.items()}
        n = next(iter(self.a.values())).shape[1]
        self.rows, self.valid = np.arange(n), {k: np.ones(n, bool) for k in self.a}

    def _series(self, key, i):
        return self.a[key][i], self.valid[key]

    def tu_bound(self, u):
        return {0: {"copies": 0.5}} if u == 0 else {}


def _run(made, n=120):
    return SimpleNamespace(times=np.arange(1.0, n + 1), species_index={"A[c]": 0}, offsets=[0, 3], tick=np.array([0, 5, 9]),
                           writer=np.array([0, 0, 1]), delta=np.array([made, -4, 7]),
                           writers=[{"path": "x/elongation"}, {"path": "x/other"}])


def _numbers(made, copies, starts, mrna, share):
    n = 120
    s = Series(c_copies=[[copies] * n] * 2, c_init=[[starts / n] * n] * 2, mrna=[[mrna] * n])
    return steps.expression(_run(made, n), s, REG, "A[total]", "elongation", share)


def test_the_steps_of_a_protein_multiply_to_its_processes_change():
    a, b = _numbers(600, 2.0, 40, 5.0, 300.0), _numbers(300, 4.0, 60, 3.0, 90.0)
    assert a == {"copies": 2.0, "initiations": pytest.approx(40), "minutes": 2.0, "made": 600.0, "share": 300.0, "mrna": 5.0}
    got = steps.compare_chain([a], [b])
    of = {s["key"]: (round(s["from"], 6), round(s["to"], 6)) for s in got["steps"]}
    assert of == {"copies": (2, 4), "initiation": (10, 7.5), "duration": (2, 2), "mrna": (0.25, 0.1), "translation": (60, 50), "dilution": (0.5, 0.3)}
    assert math.prod(s["ratio"] for s in got["steps"]) == pytest.approx(got["ratio"]) == pytest.approx(90 / 300)
    assert got["few"] is None


def test_replicates_are_averaged_before_the_steps_so_they_still_multiply():
    a, b, c = _numbers(600, 2.0, 40, 5.0, 300.0), _numbers(300, 4.0, 60, 3.0, 90.0), _numbers(10, 1.0, 6, 1.0, 7.0)
    got = steps.compare_chain([a, c], [b])
    assert math.prod(s["ratio"] for s in got["steps"]) == pytest.approx(90 / ((300 + 7) / 2))


def test_few_initiations_are_said_and_a_step_with_nothing_to_divide_by_is_not_made_up():
    a, few, none = _numbers(600, 2.0, 40, 5.0, 300.0), _numbers(30, 2.0, 5, 5.0, 10.0), _numbers(30, 2.0, 0, 5.0, 10.0)
    assert steps.compare_chain([a], [few])["few"] == 5
    got = steps.compare_chain([a], [none])                                          # the counts in the steps' place
    assert "steps" not in got and got["lacks"] == {"what": "initiation", "in": ["to"]} and got["most"] is None
    assert {r["key"]: (round(r["from"], 6), r["to"]) for r in got["counts"]} == {"copies": (2, 2), "initiations": (40, 0), "mrna": (5, 5), "made": (600, 30)}
    assert steps.compare_chain([none], [few])["most"] == 5 and steps.compare_chain([none], [none])["lacks"]["in"] == ["from", "to"]
    assert steps.compare_chain([a], [None]) is None
    s = Series(c_copies=[[1.0] * 120] * 2)                                          # initiations not recorded
    assert steps.expression(_run(5), s, REG, "A[total]", "elongation", 1.0) is None
    assert steps.expression(_run(5), None, REG, "A[total]", "elongation", 1.0) is None


def test_what_is_upstream_of_the_initiations():
    n = 120
    s = Series(copies=[[2.0] * n, [2.0] * n], init=[[1.0] * n, [0.5] * n], p_ribo=[[6.0] * n], mrna=[[3.0] * n])
    up = steps.upstream(_run(1), s, REG, "A[total]", (30.0, "µM"))
    assert up["initiation"] == [("tf:0", "Lrp bound per promoter (represses)", "", 0.25, "T0"),       # not fis: no effect on it
                                ("ppgpp", "ppGpp", "µM", 30.0, None), ("all_starts", "all the cell's initiations", "per min", 90.0, None)]
    assert [x[3] for x in up["translation"]] == [2.0, 6.0]
    pair = steps.pair_upstream([up], [up | {"initiation": up["initiation"][:1]}])
    assert [x["key"] for x in pair["initiation"]] == ["tf:0"]                         # only what both sides have
    assert steps.upstream(_run(1), s, REG, "R[c]", (30.0, "µM"))["initiation"][0][0] == "all_starts"      # its unit ignores ppGpp


def test_a_subunit_limits_a_complex_only_when_it_is_used_up():
    values = lambda a, b, ab: [{"A[total]": a, "B[total]": b, "AB[total]": ab}]      # noqa: E731
    got = steps.subunits(values(20.0, 50.0, 9.9), values(40.0, 12.0, 4.0), REG, "AB[total]")
    rows = {r["id"]: r for r in got["rows"]}
    assert (rows["A"]["from"], rows["A"]["to"], rows["B"]["from"], rows["B"]["to"]) == (10.0, 20.0, 50.0, 12.0)
    assert rows["A"].get("limits_from") and not any(r.get("limits_to") for r in got["rows"])
    assert got["itself"] == {"from": 9.9, "to": 4.0} and got["rna"] is False


def test_reactions_add_up_to_what_metabolism_recorded():
    flux = SimpleNamespace(per_tick=lambda s: {"reactions": {"r1": np.array([2.0, 0.0]), "r2": np.array([-1.0, -1.0])},
                                               "exchange": np.array([0.0, 3.0]), "recorded": np.array([1.0, 5.0])})
    got = steps.reactions(flux, "M[c]", np.array([0.5, 0.5]))
    assert got == {"r1": 2.0, "r2": -1.5, "exchange": 1.5, contributions.REST: pytest.approx(1.5)}
    assert sum(got.values()) == pytest.approx(1 * 1.0 + 5 * 0.5)


def test_the_level_below_comes_from_the_roles_a_model_declares():
    k = lambda sp, *r: steps.kind_below(sp, r, REG)                                  # noqa: E731
    assert k("A[total]", "translation", "trna_charging") == "expression" and k("A[c]", "protein_decay") is None
    assert k("AB[total]", "complexation") == "subunits" and k("R[c]", "rna_processing") == "expression"
    assert k("M[c]", "metabolism") == "reactions" and k("M[c]") is None and k("A[c]", "metabolism") is None


def test_synthesis_that_changed_mostly_by_dilution_says_so():
    """(share, copies made): a smaller cell holds the same copies at a higher concentration."""
    got = steps.mostly_dilution([(100.0, 50.0)], [(195.0, 47.0)])
    assert got["made"] == pytest.approx(0.94) and got["ratio"] == pytest.approx((195 / 47) / 2)
    assert got["ratio"] * got["made"] == pytest.approx(195 / 100)                    # the two are all of it
    assert steps.mostly_dilution([(100.0, 50.0)], [(210.0, 100.0)]) is None          # more made
    assert steps.mostly_dilution([(100.0, 50.0)], [(102.0, 50.0)]) is None           # nothing to speak of
    assert steps.mostly_dilution([(100.0, 50.0)], [(5.0, 0.0)]) is None and steps.mostly_dilution([], [(1.0, 1.0)]) is None
    x, y = steps.mostly_dilution([(90.0, 45.0), (110.0, 55.0)], [(195.0, 47.0)]), steps.mostly_dilution([(100.0, 50.0)], [(195.0, 47.0)])
    assert x == pytest.approx(y)                                                     # replicates averaged first, as the steps


def test_only_a_molecules_own_species_count_as_made():
    assert steps.own_forms("A[total]", REG) == ["A[c]"] and steps.own_forms("R[c]", REG) == ["R[c]"] and steps.own_forms("M[c]", REG) == []
