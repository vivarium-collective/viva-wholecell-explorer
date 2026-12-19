"""The chat's answers hold for every local emitter v2ecoli writes: parquet (test_browser_ask), and the
sqlite and xarray (zarr) stores the Explorer converts to parquet once -- each answer citing which
emitter wrote what it read. A run that kept nothing on disk (null, RAM) is "nothing recorded"."""
from __future__ import annotations

import pytest

from viva_wholecell_explorer import ask, measurements as measurements_mod, run_view, stores
from viva_wholecell_explorer.recorded import RecordedRun
from test_browser_stores import _emitter_db, _zarr_lineage            # noqa: E402 -- the emitters' layouts
from test_browser_ask import GAPS, expected                             # noqa: E402 -- synthetic series


def _meas(run):
    return measurements_mod.measurements(None, run_view.recorded_columns(run))


def test_a_sqlite_run_is_summarized_and_cited_as_sqlite(tmp_path):
    # the sqlite emitter writes one state per tick; a tick with no value is NaN there
    db = _emitter_db(tmp_path / "composite-runs.db", [
        {"listeners": {"mass": {"dry_mass": float("nan") if v is None else v}, "x": {"v": [1, 2]}}} for v in GAPS])
    (lin,) = stores.readable_lineages(db, tmp_path / "converted", {})
    run = RecordedRun(lin, 1, tmp_path / "derived")
    refs = ask.Refs(None)
    s, e = ask.summarize(run, refs, _meas(run), "listeners__mass__dry_mass"), expected(GAPS)
    assert s["ticks_in_window"] == e["ticks"] and s["ticks_without_value"] == e["empty"] > 0
    assert s["values"]["mean"] == pytest.approx(e["mean"]) and s["values"]["first"] == e["first"]   # not filled with 0
    assert s["cite"]["emitter"].startswith("sqlite")
    assert "list per time step" in ask.summarize(run, refs, _meas(run), "listeners__x__v")["refused"]


def test_a_zarr_run_s_molecule_count_is_summarized_and_cited_as_xarray(tmp_path):
    pytest.importorskip("zarr")
    # made-up species ids and counts, one row per tick
    ids, counts = ["SPECIES-A[c]", "SPECIES-B[c]"], [[10, 1], [11, 2], [12, 4]]
    _zarr_lineage(tmp_path / "s.zarr", ids, counts)
    (lin,) = stores.readable_lineages(tmp_path / "s.zarr", tmp_path / "conv", {}, None)
    run = RecordedRun(lin, 1, tmp_path / "derived")
    s = ask.summarize(run, ask.Refs(None), None, f"bulk:{ids[1]}")
    b = [float(row[1]) for row in counts]
    assert s["values"]["first"]["value"] == b[0] and s["values"]["last"]["value"] == b[-1]
    assert s["meaning"]["unit"] == "count" and "complex" in s["meaning"]["meaning"]
    assert s["cite"]["emitter"].startswith("xarray")
    assert "no count" in ask.summarize(run, ask.Refs(None), None, "bulk:NOPE[c]")["refused"]


def test_nothing_recorded_is_not_an_empty_answer(tmp_path):
    """null / RAM emitters leave saved states and logs only: the Explorer cannot open a generation,
    so the chat is told the run cannot be opened (never handed zeros)."""
    from viva_wholecell_explorer.workbench_runs import holds_output
    d = tmp_path / "ram_run"
    (d / "gen_dills").mkdir(parents=True)
    (d / "run.log").write_text("done\n")
    assert not holds_output(d)
    assert stores.readable_lineages(d, tmp_path / "conv", {}) == []
