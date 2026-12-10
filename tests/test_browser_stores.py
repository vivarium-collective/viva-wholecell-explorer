"""Any emitter's output opens: zarr (xarray) stores and sqlite databases, converted to parquet."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import pytest

from viva_wholecell_explorer import stores
from viva_wholecell_explorer.lineages import lineage_meta
from viva_wholecell_explorer.recorded import RecordedRun

REDUX = Path(__file__).parent / "fixtures" / "redux_cards" / "v2ecoli_seed00.zarr"


def test_field_names_map_to_the_one_listener_that_declares_them():
    fields = [{"listener": "mass", "column": "listeners__mass__dry_mass"},
              {"listener": "replication_data", "column": "listeners__replication_data__number_of_oric"},
              {"listener": "a", "column": "listeners__a__count"}, {"listener": "b", "column": "listeners__b__count"}]
    m = stores.field_listener_map(fields)
    assert m == {"dry_mass": "mass", "number_of_oric": "replication_data"}      # "count" is ambiguous: left out


@pytest.mark.skipif(not REDUX.exists(), reason="the xarray fixture is not in this checkout")
def test_a_zarr_store_opens_as_a_lineage_with_its_listeners_named(tmp_path):
    (lin,) = stores.readable_lineages(REDUX, tmp_path / "converted", {"dry_mass": "mass", "cell_mass": "mass"})
    meta = lineage_meta(lin)
    assert meta["layout"] == "workflow" and [g["gen"] for g in meta["gens"]] == [1] and meta["kept"] == "history"
    assert meta["converted_from"] == str(REDUX.resolve())     # pages can say it came from another emitter
    run = RecordedRun(lin, 1, tmp_path / "derived")
    names = run.history_schema().names
    assert "listeners__mass__dry_mass" in names and "instantaneous_growth_rate" in names   # unmapped: its own column
    again = stores.readable_lineages(REDUX, tmp_path / "converted", {"dry_mass": "mass", "cell_mass": "mass"})
    assert [str(x) for x in again] == [str(lin)]                                         # converted once


def test_a_sqlite_database_opens_one_lineage_per_simulation(tmp_path):
    db = tmp_path / "composite-runs.db"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE history (simulation_id TEXT, step INTEGER, global_time REAL, state TEXT)")
    con.execute("CREATE TABLE simulations (simulation_id TEXT, name TEXT)")
    for sid in ("sim-a", "sim-b"):
        for step in range(3):
            con.execute("INSERT INTO history VALUES (?,?,?,?)", (sid, step, float(step), json.dumps(
                {"global_time": float(step), "listeners": {"mass": {"dry_mass": 300.0 + step}, "x": {"v": [1, 2]}}})))
    con.execute("INSERT INTO simulations VALUES ('sim-a', 'named run')")
    con.commit()
    con.close()
    lins = stores.readable_lineages(db, tmp_path / "converted", {})
    assert len(lins) == 2
    metas = sorted(lineage_meta(x)["experiment_id"] for x in lins)
    assert metas == ["named_run", "sqlite_run_sim-b"]                     # unnamed: said to be a sqlite run
    run = RecordedRun(next(x for x in lins if "named_run" in str(x)), 1, tmp_path / "derived")
    t = run.read_history(["global_time", "listeners__mass__dry_mass"])
    assert t["listeners__mass__dry_mass"].to_pylist() == [300.0, 301.0, 302.0]


def test_a_distilled_output_without_a_summary_opens(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    d = tmp_path / "out" / "distilled_only"
    d.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 60.0, 0.0, 120.0, 0.0], "generation": [5, 5, 6, 6, 6],
                             "agent_id": ["00000", "00000", "000000", "000000", "000001"],
                             "listeners__mass__dry_mass": [300.0, 600.0, 310.0, 640.0, 999.0]}), d / "distilled.pq")
    (d / "distilled_manifest.json").write_text(json.dumps({"cache_dir": "out/cache"}))
    m = lineage_meta(d)
    assert m["layout"] == "distilled" and m["kept"] == "distilled" and m["cache_dir"] == "out/cache"
    assert [(g["gen"], g["agent_id"], g["divided"], g["final_dry_mass_fg"]) for g in m["gens"]] == \
        [(5, "00000", True, 600.0), (6, "000000", None, 640.0)]          # the followed cell, not its sibling


def test_a_count_above_two_billion_is_not_wrapped(tmp_path):
    # water (~3e10 molecules) was stored as int32 and showed as a negative count
    import pyarrow as pa
    import pyarrow.parquet as pq
    d = tmp_path / "out" / "x" / "history" / "experiment_id=x" / "variant=0" / "lineage_seed=0" / "generation=1" / "agent_id=0"
    d.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 1.0], "bulk__id": [["WATER[c]", "A[c]"]] * 2,
                             "bulk__count": [[29_688_174_494, 5], [29_688_174_500, 6]]}), d / "0.pq")
    run = RecordedRun(d.parent.parent, 1, tmp_path / "derived")
    assert run.species("WATER[c]")["count"] == [29_688_174_494, 29_688_174_500]


def test_a_large_zarr_bulk_matrix_converts_in_chunks_and_names_species_once(tmp_path):
    import numpy as np
    import pyarrow.parquet as pq
    import zarr
    g = zarr.open_group(str(tmp_path / "s.zarr" / "experiment_id=e" / "variant=0" / "lineage_seed=0"), mode="w")
    g.attrs["gen=1"] = {"agent_id": "0"}
    g.create_array("time_gen=1", data=np.arange(600, dtype=float))
    b = g.create_group("bulk")
    b.create_array("id_bulk", data=np.arange(3))
    counts = np.arange(1800, dtype=np.int64).reshape(600, 3)
    b.create_array("generation=1", data=counts)
    (lin,) = stores.readable_lineages(tmp_path / "s.zarr", tmp_path / "conv", {}, ["A[c]", "B[c]", "C[c]"])
    t = pq.read_table(next(lin.rglob("0.pq")))
    got = t["bulk__count"].combine_chunks()
    assert np.array_equal(got.values.to_numpy().reshape(len(got), -1), counts)      # across chunks of ticks
    assert t["bulk__id"][0].as_py() == ["A[c]", "B[c]", "C[c]"] and t["bulk__id"][1].as_py() == []
    assert stores.readable_lineages(tmp_path / "s.zarr", tmp_path / "conv", {}, ["only", "two"])  # other model


def _zarr_lineage(root, ids, counts):
    import numpy as np
    import zarr
    g = zarr.open_group(str(root / "experiment_id=e" / "variant=0" / "lineage_seed=0"), mode="w")
    g.attrs["gen=1"] = {"agent_id": "0"}
    g.create_array("time_gen=1", data=np.arange(len(counts), dtype=float))
    b = g.create_group("bulk")
    b.create_array("id_bulk", data=np.asarray(ids))
    b.create_array("generation=1", data=np.asarray(counts, dtype=np.int64))


def test_a_zarr_store_that_names_its_species_needs_no_cache(tmp_path):
    # the emitter now writes the species ids as the bulk axis (xarray_run): they are used as they
    # are, whatever model -- or none -- the Explorer has
    import pyarrow.parquet as pq
    _zarr_lineage(tmp_path / "s.zarr", ["WATER[c]", "ATP[c]"], [[10, 1], [11, 2]])
    (lin,) = stores.readable_lineages(tmp_path / "s.zarr", tmp_path / "conv", {}, ["X", "Y", "Z"])
    assert pq.read_table(next(lin.rglob("0.pq")))["bulk__id"][0].as_py() == ["WATER[c]", "ATP[c]"]


def test_the_xarray_emitter_names_the_bulk_axis_by_species():
    import numpy as np
    from v2ecoli.library.xarray_run import extract_output_metadata_from_state
    bulk = np.zeros(3, dtype=[("id", "U10"), ("count", "i8")])
    bulk["id"] = ["A[c]", "B[c]", "C[c]"]
    view = [{"root": (), "variables": {"bulk": [{"path": "bulk", "dtype": "<i8"}]}}]
    assert extract_output_metadata_from_state({"bulk": bulk}, view) == {"bulk": ["A[c]", "B[c]", "C[c]"]}
    # a plain vector has no stable identifier for its axis, so it is OMITTED
    # (not pinned to range(N)) and takes the emitter's dynamic path instead —
    # pinning a first-tick length would crash a later length change (#954).
    assert extract_output_metadata_from_state({"bulk": np.zeros(3)}, view) == {}


def _emitter_db(path, states):
    """A database in the sqlite emitter's layout (viva_emitters SQLiteEmitter: history + simulations)."""
    con = sqlite3.connect(path)
    con.execute("CREATE TABLE history (simulation_id TEXT, step INTEGER, global_time REAL, state TEXT)")
    con.execute("CREATE TABLE simulations (simulation_id TEXT, name TEXT)")
    for step, s in enumerate(states):
        con.execute("INSERT INTO history VALUES (?,?,?,?)", ("sim", step, float(step), json.dumps(dict(s, global_time=float(step)))))
    con.execute("INSERT INTO simulations VALUES ('sim', 'run')")
    con.commit()
    con.close()
    return path


def test_sqlite_values_keep_the_type_they_were_recorded_as(tmp_path):
    """A unique index is above 2**53, which float64 cannot hold: it was shown rounded. Text (the
    medium) was dropped. Both now come through as recorded."""
    big = 576460752303426730                                  # an RNA polymerase unique index, as recorded
    db = _emitter_db(tmp_path / "composite-runs.db", [
        {"listeners": {"rnap": {"ids": [42, big], "n": 2, "on": True},
                       "fba": {"media_id": "minimal", "flux": [0.5, float("nan")], "mass": 1.25}}},
        {"listeners": {"rnap": {"ids": [big + 41], "n": 1, "on": False},
                       "fba": {"media_id": "minimal_plus_amino_acids", "flux": [1.0, 2.0], "mass": 2}}},
    ])
    (lin,) = stores.readable_lineages(db, tmp_path / "converted", {})
    t = RecordedRun(lin, 1, tmp_path / "derived").read_history(
        ["global_time"] + [f"listeners__{a}" for a in ("rnap__ids", "rnap__n", "rnap__on", "fba__media_id",
                                                        "fba__mass", "fba__flux")])
    assert t["listeners__rnap__ids"].to_pylist() == [[42, big], [big + 41]]           # exact
    assert t["listeners__rnap__n"].to_pylist() == [2, 1]
    assert t["listeners__rnap__on"].to_pylist() == [True, False]
    assert t["listeners__fba__media_id"].to_pylist() == ["minimal", "minimal_plus_amino_acids"]
    assert t["listeners__fba__mass"].to_pylist() == [1.25, 2.0]                        # mixed int/float: float
    flux = t["listeners__fba__flux"].to_pylist()
    assert flux[1] == [1.0, 2.0] and flux[0][0] == 0.5 and flux[0][1] != flux[0][1]   # NaN stays NaN, not 0


def test_a_sqlite_emitter_database_is_known_by_its_tables_not_its_name(tmp_path):
    from viva_wholecell_explorer import workbench_runs as W
    for name in ("history.db", "runs.db", "composite-runs.db", "mine.sqlite"):        # each emitter entry's name
        assert stores.is_emitter_db(_emitter_db(tmp_path / name, [{"listeners": {"m": {"x": 1.0}}}])), name
    study = tmp_path / "study_runs.db"                                                # a workbench study's runs.db
    con = sqlite3.connect(study)
    con.execute("CREATE TABLE runs_meta (run_id TEXT, params_json TEXT)")
    con.close()
    assert not stores.is_emitter_db(study) and not stores.is_emitter_db(tmp_path / "missing.db")
    run = tmp_path / "out" / "run1"
    run.mkdir(parents=True)
    _emitter_db(run / "history.db", [{"listeners": {"m": {"x": 1.0}}}])               # the emitter's default name
    seen = []
    W.STORE_READER, orig = (lambda p, rid: seen.append(Path(p).name) or []), W.STORE_READER
    try:
        W.lineages_at(run)
    finally:
        W.STORE_READER = orig
    assert seen == ["history.db"]


def test_a_conversion_from_an_older_converter_is_made_again(tmp_path):
    db = _emitter_db(tmp_path / "history.db", [{"listeners": {"m": {"i": 2**60 + 1}}}])
    (lin,) = stores.readable_lineages(db, tmp_path / "converted", {})
    stamp = Path(lin) / stores._STAMP
    old = json.loads(stamp.read_text())
    old.pop("version")                                       # as the converter before CONVERTER_VERSION wrote it
    stamp.write_text(json.dumps(old))
    assert stores.converted_lineages(db, tmp_path / "converted") is None              # stale: convert again
    stores.readable_lineages(db, tmp_path / "converted", {})
    assert stores.converted_lineages(db, tmp_path / "converted") == [Path(lin)]


def test_a_folder_no_emitter_wrote_to_says_nothing_was_recorded(tmp_path):
    """A run that stopped before its first write (or ran with the null/RAM emitter) leaves saved
    states and logs: it is "nothing recorded", not output the Explorer failed to read."""
    from viva_wholecell_explorer.workbench_runs import holds_output
    empty = tmp_path / "stopped"
    (empty / "gen_dills").mkdir(parents=True)
    (empty / "gen_dills" / "gen_1.dill").write_bytes(b"x")
    (empty / "run.log").write_text("killed\n")
    assert not holds_output(empty)
    cfg = empty / "exp" / "configuration" / "experiment_id=e"         # settings written before any tick
    cfg.mkdir(parents=True)
    (cfg / "config.pq").write_bytes(b"")
    (empty / "exp" / "success").mkdir()
    assert not holds_output(empty)                                     # still nothing recorded
    pq_run = tmp_path / "pq" / "exp" / "history" / "experiment_id=e" / "variant=0"
    pq_run.mkdir(parents=True)
    (pq_run / "1.pq").write_bytes(b"")
    assert holds_output(tmp_path / "pq")
    (tmp_path / "zr" / "e.zarr").mkdir(parents=True)
    assert holds_output(tmp_path / "zr")
    _emitter_db(tmp_path / "db" / "history.db" if (tmp_path / "db").mkdir() is None else None, [{"listeners": {}}])
    assert holds_output(tmp_path / "db")
