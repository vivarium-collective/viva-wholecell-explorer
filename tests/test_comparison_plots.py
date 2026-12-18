"""What the comparison's standard plots are drawn from: the samples' PCA, the raw p-values, the called molecules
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


def test_the_pca_separates_the_groups_on_its_first_axis(res):
    x = np.array(res["pca"]["x"])
    wt, ko = x[:4], x[4:]
    assert wt.max() < ko.min() or ko.max() < wt.min()
    assert res["pca"]["var"][0] > res["pca"]["var"][1] > 0


def test_the_molecules_that_drive_the_first_axis_are_those_that_changed(res):
    """Each with the side it is higher on: a raised molecule towards ko's side of the axis, a lowered one away."""
    first = {res["molecules"][d["i"]]: d for d in res["pca"]["drivers"][0][:len(CHANGED)]}
    assert set(first) == set(CHANGED)
    ko_right = np.mean(res["pca"]["x"][4:]) > np.mean(res["pca"]["x"][:4])
    assert all(d["up"] == ((CHANGED[m] > 0) == ko_right) for m, d in first.items())
    by_size = sorted(CHANGED, key=lambda m: -abs(CHANGED[m]))
    assert list(first)[0] == by_size[0] and list(first)[-1] == by_size[-1]      # the two between are near equal
    assert 0 < sum(d["share"] for d in res["pca"]["drivers"][0]) <= 1


def test_an_axis_says_whether_a_few_molecules_or_the_whole_cell_make_it(res):
    """Four large changes make the first axis here; in a cell that holds twice as much of everything, nearly all do."""
    few = res["pca"]["breadth"][0]
    assert few["half"] <= len(CHANGED)
    size = {"/a0": 1.0, "/a1": 1.1, "/b0": 2.1, "/b1": 1.9}
    vals = {k: {m: b * f * float(np.exp(RNG.normal(0, 0.02))) for m, b in BASE.items()} for k, f in size.items()}
    spec = {"name": "t", "groups": [{"name": g, "samples": [{"lineage": f"/{g}{i}"} for i in range(2)]} for g in "ab"]}
    broad = cmp_mod.compute(spec, lambda x: vals[x["lineage"]])["pca"]["breadth"][0]
    assert broad["half"] > len(BASE) / 4 and (broad["up"] == 1 or broad["up"] == 0)


def test_a_propertys_values_name_the_sample_they_belong_to():
    """Colouring the samples by a property pairs them by place, also when one sample did not record it."""
    vals = {f"/{g}{i}": _values(g) for g in ("wt", "ko") for i in range(2)}
    time = {"/wt0": 50.0, "/ko0": 81.0, "/ko1": 33.0}                 # wt1 recorded none
    spec = {"name": "t", "properties": ["gen:duration_min"],
            "groups": [{"name": g, "samples": [{"lineage": f"/{g}{i}", "label": "same label"} for i in range(2)]} for g in ("wt", "ko")]}
    r = cmp_mod.compute(spec, lambda x: vals[x["lineage"]],
                        lambda x, keys: {keys[0]: time[x["lineage"]]} if x["lineage"] in time else {keys[0] + "!": "none"})
    assert {s["i"]: s["value"] for s in r["properties"][0]["samples"]} == {0: 50.0, 2: 81.0, 3: 33.0}


def test_the_raw_p_values_are_given_for_every_tested_molecule(res):
    p, st = res["p"][0], res["status"][0]
    tested = [v for v, s in zip(p, st) if s == "tested"]
    assert tested and all(0 <= v <= 1 for v in tested)
    i = res["molecules"].index("M17[c]")
    assert p[i] < 1e-3


def test_the_heatmap_holds_the_called_molecules_as_z_scores(res):
    rows = [res["molecules"][i] for i in res["heat"]["rows"]]
    called = {res["molecules"][i] for i in range(len(res["molecules"])) if res["call"][0][i]}
    assert set(rows) == called and set(CHANGED) <= called
    z = np.array(res["heat"]["z"])
    assert z.shape == (len(rows), 8)
    assert np.allclose(z.mean(axis=1), 0, atol=1e-3) and np.allclose(z.std(axis=1), 1, atol=1e-2)
    # raised molecules are high in ko (the last four samples), lowered ones low
    for r, m in enumerate(rows):
        if m in CHANGED:
            assert np.sign(z[r, 4:].mean() - z[r, :4].mean()) == np.sign(CHANGED[m])


def test_too_few_samples_for_a_pca_gives_none():
    vals = {"/a": _values("wt"), "/b": _values("ko")}
    spec = {"name": "t", "groups": [{"name": "a", "samples": [{"lineage": "/a"}]}, {"name": "b", "samples": [{"lineage": "/b"}]}]}
    assert cmp_mod.compute(spec, lambda x: vals[x["lineage"]])["pca"] is None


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
    run = types.SimpleNamespace(_bulk=ticks.T, bulk_ids=["A[c]", "B[c]"])
    ids, m = samples_mod.run_trajectories(run, {"per": "cell"}, bins=4)
    assert ids == ["A[c]", "B[c]"]
    assert m[:, 0].tolist() == [0.5, 2.5, 4.5, 6.5] and m[:, 1].tolist() == [100.0] * 4


def test_a_single_run_has_no_per_um3_course():
    run = types.SimpleNamespace(_bulk=np.ones((2, 3)), bulk_ids=["A[c]", "B[c]"])
    with pytest.raises(samples_mod.NotRecorded):
        samples_mod.run_trajectories(run, {"per": "um3"})
