"""A molecule's first value, as the chat is given it, is the first count the run recorded. The state a replay started
from, before its first time step, is given apart. Made-up record; every expected value is computed from it here."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import ask
from viva_wholecell_explorer.run_view import RunLedger

JUMP, FLAT, GONE = "JUMPS[c]", "STEADY[c]", "GONE[c]"
IDS = [JUMP, FLAT, GONE]
INITIAL = [0, 7, 9]
# one row per time step: what changed in it. JUMP appears in the first step and then falls; GONE is used up in it
DELTA = {JUMP: [100, -20, -30, 10], FLAT: [0, 2, 0, -1], GONE: [-9, 0, 4, 0]}
TIMES = [0.0, 1.0, 2.0, 3.0]
COUNTS = {sp: [INITIAL[i] + sum(DELTA[sp][:k + 1]) for k in range(len(TIMES))] for i, sp in enumerate(IDS)}


def _replay(times=TIMES, initial=INITIAL, continuous=False):
    """A real RunLedger over the made-up record, without its files."""
    run = object.__new__(RunLedger)
    tick, delta, offsets = [], [], [0]
    for sp in IDS:
        for k, d in enumerate(DELTA[sp]):
            if d:
                tick.append(k)
                delta.append(d)
        offsets.append(len(tick))
    run.__dict__.update(name="replay-x", dir="/nowhere", meta={"generation": 1}, species_index={sp: i for i, sp in enumerate(IDS)},
                        bulk_ids=IDS, initial=np.array(initial), times=np.array(times), tick=np.array(tick),
                        delta=np.array(delta), writer=np.zeros(len(tick), int), offsets=np.array(offsets),
                        writers=[{"label": "made-up process", "path": "agents/0/p"}], has_order=False, has_unique=False,
                        continuous=continuous)
    return run


def _sum(sp, *window, run=None):
    return ask.summarize(run or _replay(), ask.Refs(None), None, f"bulk:{sp}", *window)


@pytest.mark.parametrize("sp", IDS)
def test_every_value_is_over_the_recorded_steps(sp):
    s, c = _sum(sp), COUNTS[sp]
    v = s["values"]
    assert v["first"] == {"t_s": TIMES[0], "value": c[0]} and v["last"] == {"t_s": TIMES[-1], "value": c[-1]}
    assert (v["min"]["value"], v["max"]["value"]) == (min(c), max(c)) and v["mean"] == pytest.approx(np.mean(c))
    assert v["change_last_minus_first"] == c[-1] - c[0] and s["ticks_in_window"] == len(TIMES)
    assert v["change_percent"] == (pytest.approx((c[-1] - c[0]) / c[0] * 100) if c[0] else None)
    assert v["fold_change_last_over_first"] == (pytest.approx(c[-1] / c[0]) if c[0] else None)


def test_the_state_before_the_first_step_has_its_own_name_and_only_where_it_differs():
    assert _sum(JUMP)["before_first_step"]["value"] == INITIAL[0]
    assert _sum(GONE)["before_first_step"]["value"] == INITIAL[2]
    assert "before_first_step" not in _sum(FLAT)


def test_it_is_given_only_for_a_window_that_begins_with_the_first_step():
    assert "before_first_step" in _sum(JUMP, 0, 1)
    assert "before_first_step" not in _sum(JUMP, 1, 3)
    one = _sum(JUMP, 0, 0)
    assert one["ticks_in_window"] == 1 and one["values"]["first"] == one["values"]["last"]


def test_a_run_whose_first_step_is_later_than_0_has_no_value_at_0():
    times = [60.0, 120.0, 180.0, 240.0]
    s = _sum(JUMP, run=_replay(times))
    assert s["window_s"] == [60.0, 240.0] and s["values"]["first"] == {"t_s": 60.0, "value": COUNTS[JUMP][0]}
    assert "no recorded time point" in _sum(JUMP, 0, 30, run=_replay(times))["refused"]


def test_a_continuous_count_keeps_its_fraction():
    s = _sum(JUMP, run=_replay(initial=[0.25, 7, 9], continuous=True))
    assert s["before_first_step"]["value"] == 0.25 and s["values"]["first"]["value"] == 100.25


def test_a_run_s_own_output_has_no_state_before_its_first_step():
    run = SimpleNamespace(name="recorded:x:1", meta={"generation": 1}, times=np.array(TIMES), species_index={JUMP: 0},
                          bulk_counts=lambda sp: np.array(COUNTS[JUMP]) if sp == JUMP else None)
    s = _sum(JUMP, run=run)
    assert s["values"]["first"]["value"] == COUNTS[JUMP][0] and "before_first_step" not in s
    assert "no count" in _sum("NOPE[c]", run=run)["refused"]


def test_two_runs_are_compared_by_their_recorded_first_values():
    a, b = _replay(), _replay(initial=[5, 7, 9])
    a.meta = b.meta = {"generation": 1, "sim_data_sha256": "same"}
    got = ask.compare(a, b, ask.Refs(None), None, None, f"bulk:{JUMP}")
    assert got["differences_b_minus_a"]["first"] == 5 and got["differences_b_minus_a"]["min"] == 5
    assert got["a"]["before_first_step"]["value"] == 0 and got["b"]["before_first_step"]["value"] == 5


def test_what_changed_it_still_adds_up_and_says_where_it_starts():
    w = ask.changed_by(_replay(), ask.Refs(None), JUMP)
    assert w["accounts_for_change"] and w["count_at_start"] == INITIAL[0] and w["change"] == sum(DELTA[JUMP])
    assert w["first_recorded"] == {"t_s": 0.0, "value": COUNTS[JUMP][0]} and "before the first time step" in w["count_at_start_note"]
    for got in (ask.changed_by(_replay(), ask.Refs(None), JUMP, 2, 3), ask.changed_by(_replay(), ask.Refs(None), FLAT)):
        assert "first_recorded" not in got and "count_at_start_note" not in got


@pytest.mark.parametrize("text, ok", [("It was 9 before the first step {}.", True), ("It was 0 at 0 s {}.", True), ("It was 8 before {}.", False)])
def test_an_answer_may_quote_the_state_before_the_first_step(text, ok):
    refs, run = ask.Refs(None), _replay()
    ref = ask.summarize(run, refs, None, f"bulk:{GONE}")["cite"]["ref"]
    got = ask.check_answer(text.format(ref), refs, lambda rec: ask.summarize(run, refs, None, rec["column"], rec["t0"], rec["t1"]))
    assert got["ok"] is ok


def test_the_chat_is_told_of_it():
    assert "before_first_step" in ask.TOOLS["summarize"][1]
