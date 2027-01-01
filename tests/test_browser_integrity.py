"""A run's data is shown only as its run wrote it (viva_wholecell_explorer/integrity.py, AGENTS.md).

The Explorer fingerprints each run's output the first time it reads it, for every kind of storage
v2ecoli's emitters write: parquet files, xarray (zarr) stores and sqlite databases. Data already
read that is different later is refused; a run that grows, or whose history was cleared, is not.
"""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import integrity
from viva_wholecell_explorer.integrity import ChangedOutput, check_parquet, check_recorder, check_sqlite, check_zarr
from viva_wholecell_explorer.run_view import RunLedger
from viva_wholecell_explorer.server import Handler


@pytest.fixture(autouse=True)
def _own_fingerprints(tmp_path, monkeypatch):
    monkeypatch.setattr(integrity, "ROOT", tmp_path / "fingerprints")
    integrity._FP_CACHE.clear()


def _pq(path: Path, n=6, extra_col=False, scale=1.0):
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = {"global_time": [float(i) for i in range(n)], "listeners__mass__dry_mass": [scale * (100.0 + i) for i in range(n)]}
    if extra_col:
        cols["dnaa_estimated"] = [1.0] * n
    pq.write_table(pa.table(cols), path)
    return path


def _history(lin: Path, gens=(1, 2)):
    return [_pq(lin / "history" / f"generation={g}" / f"agent_id={'0' * g}" / "0.pq") for g in gens]


# --------------------------------------------------------------------------------------- parquet

def test_unchanged_files_pass_and_are_remembered(tmp_path):
    lin = tmp_path / "run"
    files = _history(lin)
    assert check_parquet(lin, files) == files
    assert check_parquet(lin, files) == files                     # second read, same answer
    assert integrity.first_seen(lin)


@pytest.mark.parametrize("change, says", [
    (lambda f: _pq(f, extra_col=True), "added: dnaa_estimated"),             # a column filled in
    (lambda f: _pq(f, n=9), "6 rows, now 9"),                                 # ticks added
    (lambda f: _pq(f, scale=1.01), "its values"),                             # values rewritten
])
def test_a_file_changed_after_it_was_read_is_refused(tmp_path, change, says):
    lin = tmp_path / "run"
    files = _history(lin)
    check_parquet(lin, files)
    change(files[0])
    with pytest.raises(ChangedOutput) as e:
        check_parquet(lin, files)
    assert says in str(e.value) and "Not displayed" in str(e.value)


def test_a_distilled_file_is_parquet_like_any_other(tmp_path):
    lin = tmp_path / "distilled_run"
    f = _pq(lin / "distilled.pq")
    check_parquet(lin, [f])
    _pq(f, extra_col=True)
    with pytest.raises(ChangedOutput):
        check_parquet(lin, [f])


def test_a_run_that_grows_or_is_cleared_is_not_refused(tmp_path):
    lin = tmp_path / "run"
    files = _history(lin, gens=(1,))
    check_parquet(lin, files)
    more = _history(lin, gens=(2, 3))[1:]                       # a run still being written
    assert check_parquet(lin, files + more)
    files[0].unlink()                                            # history cleared after distilling
    assert check_parquet(lin, more)


def test_forgetting_takes_the_new_output_as_first_seen(tmp_path):
    lin = tmp_path / "run"
    files = _history(lin)
    check_parquet(lin, files)
    _pq(files[0], scale=2.0)                                     # re-run into the same folder, on purpose
    integrity.forget(lin)
    assert check_parquet(lin, files)


def test_an_unreadable_file_is_refused_not_a_crash(tmp_path):
    lin = tmp_path / "run"
    f = lin / "history" / "generation=1" / "agent_id=0" / "0.pq"
    f.parent.mkdir(parents=True)
    f.write_bytes(b"not parquet")
    with pytest.raises(ChangedOutput, match="cannot be read as a parquet file"):
        check_parquet(lin, [f])


def _one_value(f: Path, at: int, by: float) -> None:
    """One value of a file changed, its size, minimum and maximum as they were."""
    t = pq.read_table(f)
    v = t["listeners__mass__dry_mass"].to_pylist()
    v[at] += by
    pq.write_table(t.set_column(1, "listeners__mass__dry_mass", pa.array(v)), f)


def test_one_value_changed_within_the_range_of_its_column_is_refused(tmp_path):
    """The size, the rows and the footer's minimum and maximum are all as before: only the contents tell."""
    lin = tmp_path / "run"
    f = _pq(lin / "history" / "generation=1" / "agent_id=0" / "0.pq")
    check_parquet(lin, [f])
    before = integrity.parquet_fingerprint(f)
    _one_value(f, 2, 0.5)
    after = integrity.parquet_fingerprint(f)
    assert {k: v for k, v in before.items() if k != "sha256"} == {k: v for k, v in after.items() if k != "sha256"}
    with pytest.raises(ChangedOutput, match="its values"):
        check_parquet(lin, [f])


def test_a_file_not_written_to_is_hashed_once(tmp_path, monkeypatch):
    lin = tmp_path / "run"
    files = _history(lin)
    check_parquet(lin, files)
    integrity._FP_CACHE.clear()                                   # as after a restart
    monkeypatch.setattr(integrity, "_sha256", lambda f: pytest.fail(f"read again: {f}"))
    assert check_parquet(lin, files) == files


def test_an_edit_that_sets_the_time_back_is_refused(tmp_path):
    import os
    lin = tmp_path / "run"
    f = _pq(lin / "history" / "generation=1" / "agent_id=0" / "0.pq")
    check_parquet(lin, [f])
    st = f.stat()
    _one_value(f, 2, 0.5)
    os.utime(f, ns=(st.st_atime_ns, st.st_mtime_ns))
    with pytest.raises(ChangedOutput):
        check_parquet(lin, [f])


def test_a_record_made_before_contents_were_hashed_gets_the_hash(tmp_path):
    lin = tmp_path / "run"
    f = _pq(lin / "history" / "generation=1" / "agent_id=0" / "0.pq")
    check_parquet(lin, [f])
    p = next(integrity.ROOT.glob("parquet_*.json"))
    rec = json.loads(p.read_text())
    del rec["stats"]
    for fp in rec["files"].values():
        del fp["sha256"]
    p.write_text(json.dumps(rec))
    assert check_parquet(lin, [f])                                 # what it holds agrees: not refused
    assert all("sha256" in fp for fp in json.loads(p.read_text())["files"].values())
    _one_value(f, 2, 0.5)
    with pytest.raises(ChangedOutput):
        check_parquet(lin, [f])


# --------------------------------------------------------------------------------- recorder files

def _recording(d: Path, created="2027-01-01T10:00:00", x=1.0):
    d.mkdir(parents=True, exist_ok=True)
    for name in ("ledger.npz", "measurements.npz"):
        np.savez(d / name, values=np.array([x, 2.0, 3.0]))
    (d / "meta.json").write_text(json.dumps({"created": created}))
    return [d / "ledger.npz", d / "measurements.npz"]


@pytest.mark.parametrize("which", [0, 1])
def test_a_recorders_file_changed_after_it_was_read_is_refused(tmp_path, which):
    d = tmp_path / "rec"
    files = _recording(d)
    check_recorder(d, files)
    check_recorder(d, files)
    np.savez(files[which], values=np.array([1.5, 2.0, 3.0]))
    with pytest.raises(ChangedOutput, match=f"my run: output modified.*{files[which].name}"):
        check_recorder(d, files, name="my run")
    integrity.forget(d)
    check_recorder(d, files)


def test_a_recording_made_again_is_first_seen_then(tmp_path):
    d = tmp_path / "rec"
    check_recorder(d, _recording(d))
    check_recorder(d, _recording(d, created="2027-01-01T11:00:00", x=7.0))


def test_what_the_explorer_works_out_from_a_run_may_be_made_again(tmp_path):
    d = tmp_path / "rec"
    run = RunLedger.__new__(RunLedger)
    run.dir, run.name, run.meta = d, "rec", {"measurements": "measurements.npz"}
    _recording(d)
    np.savez(d / "cell_series.npz", v=[1])
    run.verify_output()
    np.savez(d / "cell_series.npz", v=[2])
    run.verify_output()


def test_a_run_drawn_from_memory_is_refused_when_its_output_changed(tmp_path):
    """Most pages read the ledger in memory or a series made earlier: the run is asked before each answer."""
    d = tmp_path / "rec"
    _recording(d)
    f = _pq(d / "parquet" / "history" / "generation=1" / "agent_id=0" / "0.pq")
    run = RunLedger.__new__(RunLedger)
    run.dir, run.name, run.meta = d, "rec", {"parquet_dir": str(d / "parquet"), "generation": 1}
    h = Handler.__new__(Handler)
    h.runs = {"rec": run}
    assert h._run({"run": "rec"}) is run
    _one_value(f, 2, 0.5)
    with pytest.raises(ChangedOutput, match="^rec: output modified") as e:
        h._run({"run": "rec"})
    assert e.value.run == "rec"                                   # the page says it in place of this run only


# ------------------------------------------------------------------------------------------ zarr

def _zarr(group: Path, shape=(6,), attrs=None, chunk=b"\x01" * 40):
    (group / "dry_mass" / "c").mkdir(parents=True, exist_ok=True)
    (group / "zarr.json").write_text(json.dumps({"node_type": "group", "attributes": attrs or {"gen=1": {"agent": "0"}}}))
    (group / "dry_mass" / "zarr.json").write_text(json.dumps(
        {"node_type": "array", "shape": list(shape), "data_type": "float64", "chunk_grid": {"chunk_shape": [6]}}))
    (group / "dry_mass" / "c" / "0").write_bytes(chunk)


def test_a_zarr_store_that_grows_is_allowed(tmp_path):
    g = tmp_path / "s.zarr" / "lineage_seed=0"
    _zarr(g)
    check_zarr(g)
    _zarr(g, shape=(12,), attrs={"gen=1": {"agent": "0"}, "gen=2": {"agent": "00"}})   # a generation added
    (g / "dry_mass" / "c" / "1").write_bytes(b"\x02" * 40)
    check_zarr(g)
    _zarr(g, shape=(14,), attrs={"gen=1": {"agent": "0"}, "gen=2": {"agent": "00"}})
    (g / "dry_mass" / "c" / "1").write_bytes(b"\x04" * 40)                              # its last chunk filled up
    check_zarr(g)


@pytest.mark.parametrize("edit", [
    lambda g: (g / "dry_mass" / "c" / "0").write_bytes(b"\x01" * 44),                 # a chunk rewritten
    lambda g: (g / "dry_mass" / "c" / "0").write_bytes(b"\x03" * 40),                 # and at the same size
    lambda g: _zarr(g, attrs={"gen=1": {"agent": "1"}}),                               # an attribute changed
    lambda g: (g / "dry_mass" / "zarr.json").write_text(json.dumps(
        {"node_type": "array", "shape": [6], "data_type": "float32", "chunk_grid": {"chunk_shape": [6]}})),
])
def test_a_zarr_store_changed_after_it_was_read_is_refused(tmp_path, edit):
    g = tmp_path / "s.zarr" / "lineage_seed=0"
    _zarr(g)
    check_zarr(g)
    edit(g)
    with pytest.raises(ChangedOutput):
        check_zarr(g)


# ---------------------------------------------------------------------------------------- sqlite

def test_a_sqlite_simulation_may_continue_but_not_change(tmp_path):
    db = tmp_path / "composite-runs.db"
    rows = [(float(i), json.dumps({"mass": 100 + i})) for i in range(5)]
    check_sqlite(db, "sim-a", rows)
    check_sqlite(db, "sim-a", rows + [(5.0, json.dumps({"mass": 105}))])           # continued
    edited = list(rows)
    edited[2] = (2.0, json.dumps({"mass": 999}))
    with pytest.raises(ChangedOutput, match="values at time points already read"):
        check_sqlite(db, "sim-a", edited + [(5.0, json.dumps({"mass": 105}))])
    check_sqlite(db, "sim-b", rows)                                                  # another simulation


def test_the_sqlite_conversion_checks_before_converting(tmp_path):
    from viva_wholecell_explorer.stores import convert_sqlite_simulation
    db = tmp_path / "composite-runs.db"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE history (simulation_id TEXT, step INT, global_time REAL, state TEXT)")
    con.executemany("INSERT INTO history VALUES (?,?,?,?)",
                    [("s", i, float(i), json.dumps({"global_time": i, "listeners": {"mass": {"dry_mass": 100.0 + i}}})) for i in range(4)])
    con.commit()
    out = tmp_path / "converted"
    out.mkdir()
    convert_sqlite_simulation(db, "s", out)
    con.execute("UPDATE history SET state = ? WHERE step = 1",
                (json.dumps({"global_time": 1, "listeners": {"mass": {"dry_mass": 555.0}}}),))
    con.commit()
    con.close()
    import os
    import time
    later = time.time() + 5
    os.utime(db, (later, later))                                  # so the conversion is not "fresh"
    with pytest.raises(ChangedOutput):
        convert_sqlite_simulation(db, "s", out)


# ----------------------------------------------------------------------------------- the readers

def test_every_reader_of_a_runs_files_goes_through_the_check():
    """A parquet read of a run's output that skips check_parquet fails here."""
    root = Path(integrity.__file__).parent
    bad = []
    for f in sorted(root.glob("*.py")):
        lines = f.read_text().splitlines()
        for n, line in enumerate(lines, 1):
            code = line.split("#", 1)[0]
            reads_run = ("history_files(" in code or '"distilled.pq"' in code or 'glob("**/history/**/*.pq")' in code
                         or "/history/**/generation=" in code)
            if not reads_run or "def history_files" in code:
                continue
            # listing a lineage (generations, lengths) is not showing its data
            ctx = "\n".join(lines[max(0, n - 3):n + 1])
            # replay_generation (v2ecoli) and ledger_vecoli (vEcoli) run in the replay's own process: they
            # compare the replay just made with the original (that comparison is what says a replay
            # matched), they do not show data
            if "check_parquet" in ctx or "_checked(" in ctx or f.name in ("lineages.py", "integrity.py",
                                                                           "replay_generation.py", "ledger_vecoli.py"):
                continue
            if any(x in code for x in (".exists()", "is_file()", "distilled = lin /", "path = Path(lineage) /",
                                       "dist = Path(run_dir) /", 'return t.take(')):    # a label, not a read
                continue
            bad.append(f"{f.name}:{n}: {line.strip()}")
    assert not bad, "read a run's parquet through integrity.check_parquet:\n" + "\n".join(bad)


def test_a_changed_lineage_is_refused_when_a_generation_is_opened(tmp_path):
    from viva_wholecell_explorer import lineages
    from viva_wholecell_explorer.recorded import RecordedRun
    lin = tmp_path / "lin"
    _pq(lin / "distilled.pq")
    t = pq.read_table(lin / "distilled.pq")
    t = t.append_column("generation", pa.array([1] * t.num_rows)).append_column("agent_id", pa.array(["0"] * t.num_rows))
    pq.write_table(t, lin / "distilled.pq")
    RecordedRun(lin, 1, tmp_path / "derived")                      # first read: fingerprinted
    t2 = t.append_column("dnaa_estimated", pa.array([1.0] * t.num_rows))
    pq.write_table(t2, lin / "distilled.pq")
    lineages._META_CACHE.clear()
    with pytest.raises(ChangedOutput):
        RecordedRun(lin, 1, tmp_path / "derived")


def test_a_runner_run_run_again_is_first_seen_again(tmp_path):
    """The runner's summary records wall-clock times: a new summary means the folder holds a new run."""
    lin = tmp_path / "runner_run"
    f = _pq(lin / "distilled.pq")
    (lin / "x_summary.json").write_text(json.dumps({"gens": [{"gen": 1, "wall_seconds": 812.4}]}))
    check_parquet(lin, [f])
    _pq(f, scale=1.5)
    with pytest.raises(ChangedOutput):                            # same run, changed data
        check_parquet(lin, [f])
    (lin / "x_summary.json").write_text(json.dumps({"gens": [{"gen": 1, "wall_seconds": 799.1}]}))
    assert check_parquet(lin, [f])                                # run again: its output is new


def test_an_explorer_recording_re_recorded_is_first_seen_again(tmp_path):
    run = tmp_path / "main_seed0"
    f = _pq(run / "parquet" / "history" / "generation=1" / "agent_id=0" / "0.pq")
    (run / "meta.json").write_text(json.dumps({"created": "2026-11-18T18:29:18"}))
    check_parquet(run / "parquet", [f])
    _pq(f, scale=1.5)
    (run / "meta.json").write_text(json.dumps({"created": "2026-11-19T09:00:00"}))
    assert check_parquet(run / "parquet", [f])
