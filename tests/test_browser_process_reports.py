"""What a process reports about itself: the listener fields it declares, summarised over a run's
verified ticks. A synthetic run: no model needed."""
import numpy as np
import pyarrow as pa

from viva_wholecell_explorer.run_view import process_reports

OWN = "listeners__stepper__"


class FakeRun:
    """A run whose history is a given table and whose verified ticks are ``times``."""
    def __init__(self, table, times):
        self.table, self.times = table, np.asarray(times, dtype=float)

    def history_schema(self):
        return self.table.schema

    def read_history(self, columns):
        return self.table.select([c for c in columns if c in self.table.column_names])


def _history(n=9, seed=3):
    rng = np.random.default_rng(seed)
    t = np.arange(n, dtype=float)
    events = rng.permutation(np.arange(n) * 3 % 7).astype(np.int64)    # not monotone, has zeros
    level = rng.normal(size=n)
    level[2] = np.nan
    return pa.table({
        "global_time": t,
        OWN + "events": events,
        OWN + "level": level,
        OWN + "names": [f"x{i}" for i in range(n)],                    # not a number: never summed
        OWN + "undeclared": np.ones(n),
        "listeners__other__events": events * 2,                        # another process's listener
    })


def test_only_declared_numeric_fields_over_verified_ticks():
    h = _history()
    verified = h["global_time"].to_numpy()[1:-2]                       # the run's verified window
    run = FakeRun(h, verified)
    got = {r["column"]: r for r in process_reports(run, {"stepper": [OWN + "events", OWN + "level", OWN + "names"]})}
    assert set(got) == {OWN + "events", OWN + "level"}
    keep = np.isin(h["global_time"].to_numpy(), verified)
    for col in got:
        v = h[col].to_numpy(zero_copy_only=False).astype(float)[keep]
        v = v[np.isfinite(v)]
        r = got[col]
        assert r["sum"] == v.sum() and r["mean"] == v.mean() and r["min"] == v.min() and r["max"] == v.max()
        assert r["nonzero_ticks"] == np.count_nonzero(v) and r["n_ticks"] == v.size
        assert r["listener"] == "stepper"


def test_a_listener_declared_without_fields_gives_all_of_its_numeric_fields():
    h = _history()
    run = FakeRun(h, h["global_time"].to_numpy())
    cols = {r["column"] for r in process_reports(run, {"stepper": None})}
    numeric = {c for c in h.column_names if c.startswith(OWN) and c != OWN + "names"}
    assert cols == numeric


def test_a_process_that_declares_nothing_reports_nothing():
    h = _history()
    assert process_reports(FakeRun(h, h["global_time"].to_numpy()), {}) == []
    assert process_reports(FakeRun(h, h["global_time"].to_numpy()), {"absent": None}) == []
