"""Which unit each RNA polymerase is on, from where and when it started (polymerases.py)."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import polymerases as P
from viva_wholecell_explorer import run_view

#: four units: 0 forward at 1000; 1 backward at 1060 (its polymerases pass over 0's start); 2 forward at 1004; 3 forward at 9000
START, SIGN = np.array([1000, 1060, 1004, 9000]), np.array([1, -1, 1, 1])


def _run(ticks, whole=None):
    """``ticks``: [({polymerase: position}, [initiations per unit])]."""
    off = np.concatenate([[0], np.cumsum([len(p) for p, _ in ticks])])
    ids = [i for p, _ in ticks for i in p]
    f = P.follow(off, ids, [x for p, _ in ticks for x in p.values()], [np.array(n) for _, n in ticks], START, SIGN,
                 [True] * len(ticks) if whole is None else whole)
    return f and [dict(zip(ids[a:b], f["unit"][a:b].tolist())) for a, b in zip(off, off[1:])]


def _filler(k, n=0):
    """Starts on unit 3 alone, at the distance polymerases have in this run (48 nt): what tells that distance."""
    return {900 + k: 9048}, [0, 0, 0, 1]


def test_a_new_polymerase_is_on_the_unit_that_fired_and_stays_on_it():
    got = _run([({1: 5000}, [0, 0, 0, 0]), ({1: 5048, 2: 1048}, [1, 0, 0, 0]), ({2: 1096, 3: 1012}, [0, 1, 0, 0]), ({2: 1144}, [0, 0, 0, 0])])
    assert got == [{1: -1}, {1: -1, 2: 0}, {2: 0, 3: 1}, {2: 0}]                  # 1 was there from birth


def test_direction_and_the_runs_usual_distance_tell_close_units_apart():
    base = [({800: 9500}, [0, 0, 0, 0])] + [_filler(k) for k in range(5)]
    assert _run([*base, ({1: 1048, 2: 1052}, [1, 0, 1, 0])])[-1] == {1: 0, 2: 2}  # 4 bp apart, both 48 nt in
    assert _run([*base, ({1: 1048, 2: 1012}, [1, 1, 0, 0])])[-1] == {1: 0, 2: 1}  # crossing each other


def test_one_that_fits_two_units_alike_is_on_neither(monkeypatch):
    monkeypatch.setattr(P, "FIT", 0.5)
    start = np.array([1000, 1000])
    f = P.follow([0, 1, 3], [9, 1, 2], [5000, 1048, 1048], [np.zeros(2), np.array([1, 1])], start, np.array([1, 1]), [True, True])
    assert f["unit"].tolist() == [-1, -1, -1]


def test_after_an_incomplete_list_a_new_polymerase_may_have_started_earlier_and_is_not_matched():
    t = [({1: 5000}, [0, 0, 0, 0]), ({1: 5048, 2: 1048}, [1, 0, 0, 0]), ({}, [0, 0, 0, 0]), ({3: 1048}, [1, 0, 0, 0]), ({3: 1096, 4: 1048}, [1, 0, 0, 0])]
    got = _run(t, whole=[True, True, False, True, True])
    assert got[1][2] == 0 and got[3][3] == -1 and got[4] == {3: -1, 4: 0}


def test_a_run_whose_starts_do_not_fit_gives_no_answer():
    t = [({1: 5000}, [0, 0, 0, 0])] + [({10 + k: 1048 + 700 * (k % 2)}, [1, 0, 0, 0]) for k in range(6)]   # every other step missing
    assert _run(t) is None and _run([({}, [0, 0, 0, 0])]) is None


CHROM = {"layers": [{"key": "rnap", "coordinate": "c", "domain": "d", "id": "i", "initiations": "n"}]}


def _h(same=True):
    return SimpleNamespace(_same_layout=lambda run: same, regulation=lambda: {"tus": [
        {"coordinate": int(a), "forward": s > 0} for a, s in zip(START, SIGN)]})


def test_a_runs_starts_are_by_copy_and_ticks_by_their_time(monkeypatch):
    import pyarrow as pa
    t = pa.table({"global_time": [0.0, 1.0, 2.0, 3.0], "i": [None, [1], [1, 2, 3], [2, 3, 4]], "c": [None, [5000], [5048, 1048, 1048], [1096, 1096, 1048]],
                  "d": [None, [0], [0, 1, 2], [1, 2, 2]], "n": [None, [0] * 4, [2, 0, 0, 0], [1, 0, 0, 0]]})
    monkeypatch.setattr(run_view, "history_table", lambda run, cols: t)
    monkeypatch.setattr(P, "_FOUND", {})
    got = P.of_run(_h(), SimpleNamespace(name="r"), CHROM)
    assert P.starts_of(got, 0, [1.0, 2.0, 3.0]) == {"1": [[1, 1], [2, 1]], "2": [[2, 1]]}      # tick 1 is the time 2.0
    assert P.starts_of(got, 1, [1.0]) == {} and P.starts_of(None, 0, [1.0]) is None
    assert P.units_at(got, 2.0, 3) == [None, 0, 0] and P.units_at(got, 2.0, 2) is None and P.units_at(got, 9.0, 1) is None


@pytest.mark.parametrize("case", ["another build", "not declared", "not recorded", "another model's units"])
def test_records_that_cannot_be_read_are_not(monkeypatch, case):
    import pyarrow as pa
    t = {"global_time": [0.0, 1.0], "i": [[1], [1, 2]], "c": [[5000], [5048, 1048]], "d": [[0], [0, 0]], "n": [[0] * 4, [1, 0, 0, 0]]}
    if case == "not recorded":
        t.pop("i")
    if case == "another model's units":
        t["n"] = [[0] * 5, [1, 0, 0, 0, 0]]
    monkeypatch.setattr(run_view, "history_table", lambda run, cols: pa.table(t))
    monkeypatch.setattr(P, "_FOUND", {})
    chrom = {"layers": [{"key": "rnap", "coordinate": "c", "domain": "d"}]} if case == "not declared" else CHROM
    assert P.of_run(_h(case != "another build"), SimpleNamespace(name="r"), chrom) is None
