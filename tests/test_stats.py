"""Differential abundance between groups (``stats``): limma's moderated t, checked against InMoose (the Python
port of limma) when it is installed, and what is not tested says why."""
from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("scipy")
from viva_wholecell_explorer import stats  # noqa: E402

#: three groups of unequal size, in no order; molecules spread over five orders of magnitude, each with its
#: own seed-to-seed spread; some raised in "a", some lowered in "b" -- chosen among the abundant, steady ones,
#: so every planted change is one a 3-4 seed test should find
GROUPS = ["wt", "a", "wt", "b", "a", "b", "wt", "a", "b", "a"]
NAMES = ["wt", "a", "b"]
MOLECULES = 240
PLANTED = 15
FOLD_A, FOLD_B = 8.0, 1 / 6
SEED = 20261213
_rng = np.random.default_rng(SEED)
BASE = _rng.lognormal(5, 2, MOLECULES)
SPREAD = _rng.gamma(2, 0.1, MOLECULES)
_steady = np.flatnonzero((BASE > np.median(BASE)) & (SPREAD < np.median(SPREAD)))
UP_IN_A, DOWN_IN_B = _steady[:PLANTED], _steady[PLANTED:2 * PLANTED]
#: molecules no change was planted in, for the tests that alter one
OTHERS = np.setdiff1d(np.arange(MOLECULES), np.concatenate([UP_IN_A, DOWN_IN_B]))


def _values(missing=False):
    rng = np.random.default_rng(SEED + 1)
    x = np.array([BASE * np.exp(rng.normal(0, SPREAD)) for _ in GROUPS])
    a = np.array([g == "a" for g in GROUPS])
    b = np.array([g == "b" for g in GROUPS])
    x[np.ix_(a, UP_IN_A)] *= FOLD_A
    x[np.ix_(b, DOWN_IN_B)] *= FOLD_B
    if missing:                                    # a sample that did not record some molecules
        x[0, OTHERS[:10]] = np.nan
        x[4, OTHERS[10:20]] = np.nan
    return x


CONTRASTS = stats.against_reference(["a", "b"], "wt")


@pytest.mark.parametrize("trend", [False, True])
@pytest.mark.parametrize("missing", [False, True])
def test_agrees_with_limma_as_inmoose_ports_it(trend, missing):
    pd = pytest.importorskip("pandas")
    limma = pytest.importorskip("inmoose.limma")
    x = _values(missing)
    got = stats.compare(x, GROUPS, CONTRASTS, trend=trend, min_mean=0)      # limma has no rarity filter
    design = np.array([[1.0 if s == g else 0.0 for g in NAMES] for s in GROUPS])
    fit = limma.lmFit(np.log2(x + got.settings["pseudo"]).T, design)
    C = pd.DataFrame([[stats.against_reference(["a", "b"], "wt")[c].get(g, 0.0) for c in CONTRASTS] for g in NAMES],
                     index=fit.coefficients.columns, columns=list(CONTRASTS))
    ref = limma.eBayes(limma.contrasts_fit(fit, C), trend=trend)
    assert np.all(got.status == stats.TESTED)
    assert got.d0 == pytest.approx(float(np.ravel(ref.df_prior)[0]), rel=1e-9)
    assert np.ravel(got.s02) == pytest.approx(np.ravel(ref.s2_prior), rel=1e-9)
    assert got.lfc == pytest.approx(np.asarray(ref.coefficients), rel=1e-9)
    assert got.t == pytest.approx(np.asarray(ref.t), rel=1e-8)
    assert got.p == pytest.approx(np.asarray(ref.p_value), rel=1e-8)


def test_the_changed_molecules_are_found_and_the_others_mostly_not():
    got = stats.compare(_values(), GROUPS, CONTRASTS)
    calls = got.called()
    a, b = list(CONTRASTS).index("a vs wt"), list(CONTRASTS).index("b vs wt")
    assert np.all(calls[UP_IN_A, a] == 1)
    assert np.all(calls[DOWN_IN_B, b] == -1)
    unchanged = np.ones(MOLECULES, bool)
    unchanged[UP_IN_A] = False
    unchanged[DOWN_IN_B] = False
    false_calls = np.abs(calls[unchanged]).sum()
    assert false_calls <= got.settings["alpha"] * unchanged.sum() * len(CONTRASTS)


def test_q_is_benjamini_hochberg_over_every_molecule_and_contrast():
    from scipy.stats import false_discovery_control
    got = stats.compare(_values(), GROUPS, CONTRASTS)
    tested = got.status == stats.TESTED
    assert got.q[tested] == pytest.approx(false_discovery_control(got.p[tested]))


def test_confidence_interval_holds_the_fold_change_and_widens_with_confidence():
    x = _values()
    narrow = stats.compare(x, GROUPS, CONTRASTS, conf=0.8)
    wide = stats.compare(x, GROUPS, CONTRASTS)
    tested = wide.status == stats.TESTED
    assert np.all(narrow.ci[0][tested] < wide.lfc[tested]) and np.all(wide.lfc[tested] < narrow.ci[1][tested])
    assert np.all(wide.ci[0][tested] < narrow.ci[0][tested]) and np.all(narrow.ci[1][tested] < wide.ci[1][tested])


def test_a_minimum_fold_change_is_tested_not_applied_afterwards():
    x = _values()
    plain = stats.compare(x, GROUPS, CONTRASTS)
    treat = stats.compare(x, GROUPS, CONTRASTS, min_lfc=1.0)
    tested = plain.status == stats.TESTED
    assert np.all(treat.p[tested] >= plain.p[tested])
    assert np.all(np.abs(treat.called()) <= np.abs(plain.called()))
    a = list(CONTRASTS).index("a vs wt")
    assert np.all(treat.called()[UP_IN_A, a] == 1)            # an 8-fold change clears a 2-fold threshold
    assert "TREAT" in treat.methods() and "TREAT" not in plain.methods()


def test_rare_molecules_are_not_tested_and_not_in_the_prior():
    x = _values()
    rare = list(OTHERS[20:22])
    x[:, rare] = np.linspace(0.05, 0.6, len(GROUPS))[:, None] * [1, 0.5]
    got = stats.compare(x, GROUPS, CONTRASTS)
    assert np.all(got.status[rare] == stats.TOO_RARE)
    assert np.all(np.isnan(got.p[rare])) and np.all(np.isnan(got.q[rare]))
    kept = np.setdiff1d(np.arange(MOLECULES), rare)
    alone = stats.compare(x[:, kept], GROUPS, CONTRASTS)
    assert got.d0 == pytest.approx(alone.d0)


def test_a_molecule_absent_from_one_side_is_on_off_not_a_fold_change():
    x = _values()
    gone = OTHERS[22]
    x[[g == "b" for g in GROUPS], gone] = 0
    got = stats.compare(x, GROUPS, CONTRASTS)
    assert got.status[gone, list(CONTRASTS).index("b vs wt")] == stats.ON_OFF
    assert got.status[gone, list(CONTRASTS).index("a vs wt")] == stats.TESTED


def test_a_molecule_absent_from_one_side_is_tested_like_the_others_when_asked_and_marked():
    x = _values()
    gone, b, a = OTHERS[22], list(CONTRASTS).index("b vs wt"), list(CONTRASTS).index("a vs wt")
    x[[g == "b" for g in GROUPS], gone] = 0
    got, aside = stats.compare(x, GROUPS, CONTRASTS, test_on_off=True), stats.compare(x, GROUPS, CONTRASTS)
    assert got.status[gone, b] == stats.TESTED and got.called()[gone, b] == -1
    assert got.on_off[gone, b] and not got.on_off[gone, a] and got.on_off.sum() == 1
    assert np.array_equal(got.on_off, aside.on_off) and got.d0 == pytest.approx(aside.d0)   # the prior is the same


def test_a_molecule_one_sample_alone_has_is_not_tested_but_marked():
    x = _values()
    gone = OTHERS[22]
    keep = [i for i, g in enumerate(GROUPS) if g != "b"] + [GROUPS.index("b")]          # one sample of b
    x[[g != "b" for g in GROUPS], gone] = 0
    got = stats.compare(x[keep], [GROUPS[i] for i in keep], CONTRASTS, test_on_off=True)
    b = list(CONTRASTS).index("b vs wt")
    assert got.status[gone, b] == stats.NO_VARIANCE and got.on_off[gone, b] and got.lfc[gone, b] > 0
    assert np.isnan(got.q[gone, b]) and got.called()[gone, b] == 0
    assert np.sum(got.status[:, b] == stats.TESTED) > MOLECULES / 2                     # the others still are


def test_a_group_that_recorded_nothing_leaves_its_contrasts_missing():
    x = _values()
    unseen = OTHERS[23]
    x[[g == "b" for g in GROUPS], unseen] = np.nan
    got = stats.compare(x, GROUPS, CONTRASTS)
    b = list(CONTRASTS).index("b vs wt")
    assert got.status[unseen, b] == stats.MISSING and np.isnan(got.lfc[unseen, b])
    assert got.status[unseen, list(CONTRASTS).index("a vs wt")] == stats.TESTED
    assert got.n[unseen, NAMES.index("b")] == 0


def test_one_sample_per_group_gives_fold_changes_only():
    x = _values()
    first = [GROUPS.index(g) for g in NAMES]
    got = stats.compare(x[first], NAMES, CONTRASTS)
    assert np.all((got.status == stats.NO_VARIANCE) | (got.status == stats.TOO_RARE) | (got.status == stats.ON_OFF))
    assert np.all(np.isnan(got.p))
    pseudo = got.settings["pseudo"]
    for c, w in CONTRASTS.items():
        want = sum(wt * np.log2(x[GROUPS.index(g)] + pseudo) for g, wt in w.items())
        assert got.lfc[:, list(CONTRASTS).index(c)] == pytest.approx(want)
    assert "not tested" in got.methods()


def test_identical_seeds_do_not_break_the_prior():
    x = _values()
    same = np.array([x[GROUPS.index(g)] for g in GROUPS])      # every sample a copy of its group's first
    got = stats.compare(same, GROUPS, CONTRASTS)
    tested = got.status == stats.TESTED
    assert tested.any() and np.all(np.isfinite(got.p[tested]))


def test_contrast_presets():
    order = ["low", "high", "mid", "none"]
    pairs = stats.all_pairs(order)
    assert len(pairs) == len(order) * (len(order) - 1) // 2
    assert len(stats.steps(order)) == len(order) - 1
    assert len(stats.against_reference(order, "none")) == len(order) - 1
    for preset in (pairs, stats.steps(order), stats.against_reference(order, "none")):
        assert all(sum(w.values()) == 0 for w in preset.values())


def test_a_contrast_naming_an_unknown_group_is_refused():
    with pytest.raises(ValueError, match="no samples"):
        stats.compare(_values(), GROUPS, {"c vs wt": {"c": 1.0, "wt": -1.0}})


def test_the_methods_line_names_groups_value_and_test():
    got = stats.compare(_values(), GROUPS, CONTRASTS)
    line = got.methods()
    for g in NAMES:
        assert f"{g} (n={GROUPS.count(g)})" in line
    assert "moderated t" in line and "Benjamini-Hochberg" in line


def test_each_step_is_the_later_variant_against_the_one_before_it():
    x = np.log2(np.array([10.0, 20.0, 80.0]) + 1)
    r = stats.compare(np.array([[10.0], [20.0], [80.0]]), ["low", "mid", "high"], stats.steps(["low", "mid", "high"]))
    got = dict(zip(r.contrasts, r.lfc[0]))
    assert got == pytest.approx({"mid vs low": x[1] - x[0], "high vs mid": x[2] - x[1]}) and min(got.values()) > 0
