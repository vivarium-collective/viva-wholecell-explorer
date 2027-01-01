"""The two rules round 2 changes (round2/plan.yaml), on made-up values: python -m pytest test_round_2.py"""
import numpy as np
import pytest

from compare_server import Checks


@pytest.mark.parametrize("shown, raw, size, wrong, by_size", [
    (0.0, 4e-16, 3.3, 0, 1),            # the rounding of the arithmetic
    (0.0, 4e-6, 3.3, 1, 0),             # more than one part in a million of the amount
    (0.5, 0.5, 3.3, 0, 0),
    (0.0, 4e-16, None, 1, 0)])          # without the rule: zero only equals zero
def test_a_net_change_is_judged_against_the_amount(shown, raw, size, wrong, by_size):
    C = Checks()
    C.add("changes-shown-as-recorded", "net", shown, raw, "x", size=size)
    c, = C.of.values()
    assert (c["wrong"], c.get("right_only_by_size", 0)) == (wrong, by_size)


def test_whole_amounts_must_still_be_equal():
    C = Checks()
    C.add("changes-shown-as-recorded", "net", 5_000_001, 5_000_000, "x", whole=True)
    assert next(iter(C.of.values()))["wrong"] == 1


def test_a_small_charts_line_is_matched_with_the_list_it_draws():
    pages = pytest.importorskip("compare_pages", reason="needs Playwright")
    v = [float(x) for x in np.random.default_rng(1).integers(0, 9, 200)]
    v[7] = None
    other = [float(x) for x in np.random.default_rng(2).integers(0, 9, 199)]
    at = [(1000 * k / 199, 36 - 4 * x) for k, x in enumerate(v) if x is not None]
    path = "".join(f"{'M' if k in (0, 7) else 'L'}{x:.1f},{y:.1f}" for k, (x, y) in enumerate(at))
    got = pages.small_line(path, {1: v, 2: other})
    assert (got["points"], got["not_recorded"], got["drawn"]) == (200, 1, 199) and got["off"] < 0.11
    assert pages.small_line(path, {2: other})["off"] > 0.11


def test_a_chart_that_stays_at_one_value_is_judged_by_all_its_heights():
    pages = pytest.importorskip("compare_pages", reason="needs Playwright")
    heights = {0: 154.0, 1: 121.5, 2: 88.9, 3: 56.4, 4: 23.8}              # 32.55 apart, drawn to 0.1
    counts = [0] * 2044 + [1] * 434 + [2] * 47 + [3] * 3 + [4]
    drawn = [(float(k), heights[v]) for k, v in enumerate(counts)]
    assert pages.off(list(enumerate(counts)), drawn) < 0.06
    drawn[2100] = (2100.0, 121.1)                                          # one point 0.4 too high
    assert pages.off(list(enumerate(counts)), drawn) > 0.11
