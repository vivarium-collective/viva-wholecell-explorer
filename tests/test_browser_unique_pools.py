"""A unique molecule the model sorts into pools (its model facts' unique_pools: in v2ecoli, DnaA
boxes by where they sit) is counted by pool at the first and last recorded tick. What the pools are
called and what to say about them come from the model; a note true only of runs that recorded
nothing in some columns (no DnaA binding) is left out when the run recorded something there."""
from __future__ import annotations

from types import SimpleNamespace

import pyarrow as pa

from viva_wholecell_explorer import server

COL = "listeners__replication_data__dnaa_box_pool_label"
BIND = "listeners__dnaA_binding__bound"
SPEC = {"DnaA_box": {"title": "Boxes by pool", "column": COL, "pools": ["none", "a", "b"],
                     "source": "where each sits", "note_labelled": "nothing binds them in this run",
                     "note_labelled_unless": r"^listeners__dnaA_binding__", "note_unlabelled": None}}


def _handler(monkeypatch, table, facts=SPEC):
    run = SimpleNamespace(name="r", kept=None,
                          history_schema=lambda: SimpleNamespace(names=list(table.column_names)))
    me = SimpleNamespace(_pools_cache={}, _run=lambda qs: run, _no_run=lambda qs: ({}, 404),
                         _model_of=lambda r: SimpleNamespace(facts=lambda: {"unique_pools": facts}))
    me._recorded_nonzero = lambda r, pat: server.Handler._recorded_nonzero(me, r, pat)
    monkeypatch.setattr(server.run_view_mod, "history_table", lambda r, cols: table.select(cols))
    import viva_wholecell_explorer.run_view as rv
    monkeypatch.setattr(rv, "history_table", lambda r, cols: table.select(cols))
    return lambda: server.Handler._unique_pools(me, {"run": "r", "id": "unique:DnaA_box"})[0]


def test_pools_are_counted_at_the_first_and_last_tick(monkeypatch):
    t = pa.table({"global_time": [0.0, 60.0, 120.0], COL: [[0, 1, 1, 2], [0, 1], [2, 2, 2]]})
    got = _handler(monkeypatch, t)()
    assert got["pools"] == ["none", "a", "b"] and got["first"] == [1, 2, 1] and got["last"] == [0, 0, 3]
    assert (got["t0"], got["t1"]) == (0.0, 120.0) and got["title"] == "Boxes by pool"
    assert got["note_labelled"] == "nothing binds them in this run"     # the run recorded no binding


def test_a_run_that_recorded_binding_does_not_get_the_note(monkeypatch):
    t = pa.table({"global_time": [0.0, 60.0], COL: [[0, 1], [1, 1]], BIND: [0, 3]})
    got = _handler(monkeypatch, t)()
    assert got["first"] == [1, 1, 0] and got["note_labelled"] is None


def test_a_run_without_the_column_or_a_model_without_pools_has_none(monkeypatch):
    assert _handler(monkeypatch, pa.table({"global_time": [0.0]}))() == {"none": True}
    t = pa.table({"global_time": [0.0], COL: [[0, 1]]})
    assert _handler(monkeypatch, t, facts={})() == {"none": True}
