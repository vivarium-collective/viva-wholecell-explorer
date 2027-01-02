"""What the comparison's standard plots are drawn from: the raw p-values, the called molecules
in every sample, and each molecule's course through the cell cycle (binned without inventing values)."""
from __future__ import annotations

import types

import numpy as np
import pytest

from viva_wholecell_explorer import comparisons as cmp_mod
from viva_wholecell_explorer import samples as samples_mod

RNG = np.random.default_rng(2112)
BASE = {f"M{i}[c]": float(RNG.lognormal(4, 1.2)) for i in range(80)}
# molecules raised (positive) or lowered (negative) in "ko", by log2 fold; non-monotone in index and size
CHANGED = {"M3[c]": 2.5, "M41[c]": -1.8, "M17[c]": 3.2, "M60[c]": -2.6}


def _values(group):
    v = {m: b * float(np.exp(RNG.normal(0, 0.06))) for m, b in BASE.items()}
    if group == "ko":
        for m, lf in CHANGED.items():
            v[m] *= 2 ** lf
    return v


@pytest.fixture(scope="module")
def res():
    vals = {f"/{g}{i}": _values(g) for g in ("wt", "ko") for i in range(4)}
    spec = {"name": "t", "groups": [{"name": g, "samples": [{"lineage": f"/{g}{i}", "label": f"{g}{i}"} for i in range(4)]}
                                    for g in ("wt", "ko")]}
    return cmp_mod.compute(spec, lambda x: vals[x["lineage"]])


def test_samples_are_listed_in_the_order_of_the_values(res):
    assert [s["label"] for s in res["samples"]] == [f"wt{i}" for i in range(4)] + [f"ko{i}" for i in range(4)]
    assert [s["group"] for s in res["samples"]] == ["wt"] * 4 + ["ko"] * 4


def test_the_raw_p_values_are_given_for_every_tested_molecule(res):
    p, st = res["p"][0], res["status"][0]
    tested = [v for v, s in zip(p, st) if s == "tested"]
    assert tested and all(0 <= v <= 1 for v in tested)
    i = res["molecules"].index("M17[c]")
    assert p[i] < 1e-3


def test_the_heatmap_holds_the_called_molecules_as_log2_fold_changes_against_the_reference(res):
    rows = [res["molecules"][i] for i in res["heat"]["rows"]]
    called = {res["molecules"][i] for i in range(len(res["molecules"])) if res["call"][0][i]}
    assert set(rows) == called and set(CHANGED) <= called
    q = [res["q"][0][i] for i in res["heat"]["rows"]]
    assert q == sorted(q)                                        # in order of q: the page filters and clusters
    assert res["heat"]["against"] == "wt"                        # the reference: the first variant by default
    lfc, log2 = np.array(res["heat"]["lfc"]), np.array(res["heat"]["log2"])
    assert lfc.shape == (len(rows), 8)
    assert np.allclose(lfc[:, :4].mean(axis=1), 0, atol=1e-2)    # the reference's samples average to no change
    assert np.allclose(lfc, log2 - log2[:, :4].mean(axis=1, keepdims=True), atol=0.03)   # log2 kept to 3 figures
    # each called molecule's ko samples average to its contrast's log2 fold change, in the same units
    for r, m in enumerate(rows):
        i = res["molecules"].index(m)
        assert abs(lfc[r, 4:].mean() - res["lfc"][0][i]) < 0.02
        if m in CHANGED:
            assert np.sign(lfc[r, 4:].mean()) == np.sign(CHANGED[m])


def test_with_no_reference_the_heatmap_is_against_the_mean_of_every_sample():
    m = np.log2(np.array([[1.0, 2, 4, 8], [10, 10, 20, 20]]).T + 1)       # samples × molecules
    r = types.SimpleNamespace(q=np.array([[0.01], [0.01]]), lfc=np.array([[3.0], [1.0]]))
    got = cmp_mod.heat(m, r, np.array([[1], [1]]), ["a", "a", "b", "b"], None)
    assert got["against"] is None
    assert np.allclose(np.array(got["lfc"]).mean(axis=1), 0, atol=2e-3)


# -- each molecule through the cell cycle -------------------------------------------------------------------------

def test_a_slice_is_the_mean_of_the_ticks_recorded_in_it_and_a_missing_one_counts_for_nothing():
    frac = np.array([0.05, 0.1, 0.15, 0.55, 0.6, 0.95])
    arr = np.array([[2.0, 7.0], [4.0, np.nan], [6.0, 9.0], [10.0, np.nan], [20.0, np.nan], [5.0, 1.0]])
    got = samples_mod._bin(frac, arr, 4)
    assert got[0].tolist() == [4.0, 8.0]                     # (7 + 9) / 2: the missing tick is not a 0
    assert np.isnan(got[1]).all()                            # no tick fell in 0.25-0.5
    assert got[2, 0] == 15.0 and np.isnan(got[2, 1])         # never recorded there: missing, not 0
    assert got[3].tolist() == [5.0, 1.0]


def test_a_runs_course_runs_from_birth_to_division():
    ticks = np.array([[0, 100], [1, 100], [2, 100], [3, 100], [4, 100], [5, 100], [6, 100], [7, 100]], dtype=float)
    run = types.SimpleNamespace(_bulk=ticks.T, bulk_ids=["A[c]", "B[c]"], species_index={"A[c]": 0, "B[c]": 1})
    ids, m = samples_mod.run_trajectories(run, {"per": "cell"}, bins=4)
    assert ids == ["A[c]", "B[c]"]
    assert m[:, 0].tolist() == [0.5, 2.5, 4.5, 6.5] and m[:, 1].tolist() == [100.0] * 4


def test_a_single_run_without_its_volume_has_no_concentrations():
    run = types.SimpleNamespace(_bulk=np.ones((2, 3)), bulk_ids=["A[c]", "B[c]"], species_index={"A[c]": 0, "B[c]": 1})
    for read in (samples_mod.run_values, samples_mod.run_trajectories):
        with pytest.raises(samples_mod.NotRecorded, match="no cell volume"):
            read(run, {"per": "um3", "at": "mean"}, volume=("vol", "fL"))


def _run(counts, count_times, volume, volume_times, matrix=False):
    """A run whose output table keeps the volume at its own times."""
    import pyarrow as pa
    table = pa.table({"global_time": volume_times, "vol": volume})
    ids = {"_bulk": np.array([counts], dtype=float), "bulk_ids": ["A[c]"], "species_index": {"A[c]": 0}} if matrix else {
        "_bulk": None, "bulk_ids": ["A[c]"], "species_index": {"A[c]": 0}, "bulk_counts": lambda s: np.array(counts)}
    return types.SimpleNamespace(meta={}, dir=None, times=np.array(count_times, dtype=float),
                                 read_history=lambda cols: table.select(cols), **ids)


@pytest.mark.parametrize("matrix", [True, False])
def test_a_single_runs_concentration_divides_each_count_by_the_volume_at_that_time(monkeypatch, matrix):
    from viva_wholecell_explorer import run_view
    monkeypatch.setattr(run_view.CellSeries, "available", classmethod(lambda cls, run: True))
    vol = ("vol", "fL")
    # the volume table starts a step earlier than the counts and lacks the time 3: matched by time, not by position
    run = _run([10, 40, 90, 80], [1, 2, 3, 4], [99.0, 1.0, 2.0, 4.0], [0.0, 1.0, 2.0, 4.0], matrix)
    assert np.allclose(samples_mod.run_volume(run, vol), [1, 2, np.nan, 4], equal_nan=True)
    got = lambda at: samples_mod.run_values(run, {"per": "um3", "at": at}, vol)["A[c]"]      # noqa: E731
    assert got("mean") == pytest.approx((10 / 1 + 40 / 2 + 80 / 4) / 3)                  # the time with no volume is left out
    assert (got("birth"), got("division")) == (10.0, 20.0)
    assert samples_mod.run_values(run, {"per": "cell", "at": "mean"}, vol)["A[c]"] == 55.0
    ids, m = samples_mod.run_trajectories(run, {"per": "um3"}, bins=4, volume=vol)
    assert m[[0, 1, 3], 0].tolist() == [10.0, 20.0, 20.0] and np.isnan(m[2, 0])
    assert samples_mod.run_volume(run, ("vol", "L")) is None                              # not fL: not used


def test_the_heatmap_gets_every_called_molecule_so_the_page_can_filter_them_all():
    n = 1500
    y = np.vstack([np.zeros((2, n)), np.full((2, n), 3.0)])
    r = types.SimpleNamespace(q=np.full((n, 1), 0.01), lfc=np.full((n, 1), 3.0))
    assert len(cmp_mod.heat(y, r, np.ones((n, 1), int), ["a", "a", "b", "b"], "a")["rows"]) == n


def test_a_molecule_one_sample_did_not_record_keeps_its_row_with_that_cell_empty():
    y = np.array([[1.0, 2.0], [np.nan, 2.0], [4.0, 5.0], [4.0, 5.0]])
    r = types.SimpleNamespace(q=np.full((2, 1), 0.01), lfc=np.full((2, 1), 3.0))
    got = cmp_mod.heat(y, r, np.ones((2, 1), int), ["a", "a", "b", "b"], "a")
    assert got["rows"] == [0, 1] and got["lfc"][0] == [0.0, None, 3.0, 3.0] and got["log2"][0][1] is None
