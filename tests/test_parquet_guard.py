"""Parquet reads in the viewer's process go one at a time (parquet_guard): concurrent ones crash
pyarrow 25 now and then. Installed, the readers still read, from any number of threads."""
from __future__ import annotations

import threading

import pyarrow as pa
import pyarrow.parquet as pq

from viva_wholecell_explorer import parquet_guard


def test_guarded_reads_still_read_from_many_threads(tmp_path):
    files = []
    for i in range(6):
        f = tmp_path / f"{i}.pq"
        pq.write_table(pa.table({"global_time": [float(i), i + 1.0], "x": [i, i * 2]}), f)
        files.append(f)
    parquet_guard.install()
    parquet_guard.install()                                    # idempotent
    got, errors = {}, []

    def read(f):
        try:
            got[f.name] = (pq.read_schema(f).names, pq.read_table(f, columns=["x"])["x"].to_pylist(),
                           pq.ParquetFile(f).metadata.num_rows)
        except Exception as e:                                 # noqa: BLE001
            errors.append(e)
    threads = [threading.Thread(target=read, args=(f,)) for f in files for _ in range(4)]
    [t.start() for t in threads]
    [t.join() for t in threads]
    assert not errors
    assert got["3.pq"] == (["global_time", "x"], [3, 6], 2)


def test_a_read_waits_while_another_holds_the_lock(tmp_path):
    f = tmp_path / "a.pq"
    pq.write_table(pa.table({"x": [1]}), f)
    parquet_guard.install()
    done = threading.Event()
    with parquet_guard.LOCK:
        t = threading.Thread(target=lambda: (pq.read_schema(f), done.set()))
        t.start()
        assert not done.wait(0.3)                              # held: the read waits
    assert done.wait(5)


def test_vecoli_history_is_read_with_its_time_column_as_global_time(tmp_path):
    """vEcoli names the time column "time"; the Explorer reads it as v2ecoli's "global_time", in the
    schema and in the tables, whether asked for by name or not. A file with global_time is untouched."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    from viva_wholecell_explorer import parquet_guard
    parquet_guard.install()
    vecoli, v2 = tmp_path / "vecoli.pq", tmp_path / "v2.pq"
    times = [0.0, 2.0, 1.0]
    pq.write_table(pa.table({"time": times, "listeners__mass__dry_mass": [3.0, 5.0, 4.0]}), vecoli)
    pq.write_table(pa.table({"global_time": times, "time": [9.0, 9.0, 9.0]}), v2)
    assert "global_time" in pq.read_schema(vecoli).names and "time" not in pq.read_schema(vecoli).names
    t = pq.read_table(vecoli, columns=["global_time", "listeners__mass__dry_mass"])
    assert t.column_names == ["global_time", "listeners__mass__dry_mass"] and t["global_time"].to_pylist() == times
    assert pq.read_table(vecoli)["global_time"].to_pylist() == times
    both = pq.read_table(v2)
    assert both["global_time"].to_pylist() == times and both["time"].to_pylist() == [9.0, 9.0, 9.0]


def _vecoli_run(root, ids, counts_per_tick):
    """A vEcoli-shaped run: history with "time" and "bulk" (counts only), and its configuration
    with the ids the counts are listed by (output_metadata__bulk)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    part = ("experiment_id=x", "variant=0", "lineage_seed=0", "generation=1", "agent_id=0")
    hist = root.joinpath("history", *part)
    conf = root.joinpath("configuration", *part)
    hist.mkdir(parents=True)
    conf.mkdir(parents=True)
    pq.write_table(pa.table({"time": [float(i) for i in range(len(counts_per_tick))],
                             "bulk": pa.array(counts_per_tick, type=pa.large_list(pa.int64()))}), hist / "1.pq")
    pq.write_table(pa.table({"output_metadata__bulk": [ids]}), conf / "config.pq")
    return hist / "1.pq"


def test_vecoli_molecule_counts_and_their_ids_are_read_as_v2ecolis(tmp_path):
    import pyarrow.parquet as pq
    from viva_wholecell_explorer import parquet_guard
    from viva_wholecell_explorer.lineages import bulk_ids
    parquet_guard.install()
    ids = ["ATP[c]", "PD03831[c]", "WATER[c]"]
    counts = [[5, 2, 9], [4, 3, 9], [6, 1, 8]]                    # not monotone
    f = _vecoli_run(tmp_path, ids, counts)
    assert {"bulk__count", "global_time"} <= set(pq.read_schema(f).names)
    t = pq.read_table(f, columns=["global_time", "bulk__count"])
    assert t["bulk__count"].to_pylist() == counts
    assert bulk_ids(f) == ids


def test_v2ecoli_bulk_ids_still_come_from_each_row(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.lineages import bulk_ids
    ids = ["A[c]", "B[c]"]
    f = tmp_path / "0.pq"
    pq.write_table(pa.table({"global_time": [0.0, 1.0], "bulk__id": [ids, ids], "bulk__count": [[1, 2], [3, 4]]}), f)
    assert bulk_ids(f) == ids


def test_a_files_fingerprint_is_the_file_as_written_not_as_read(tmp_path):
    """The integrity fingerprint names the columns the file holds, whatever the Explorer presents
    them as: reading vEcoli's "time"/"bulk" as "global_time"/"bulk__count" changes nothing."""
    from viva_wholecell_explorer import parquet_guard
    from viva_wholecell_explorer.integrity import parquet_fingerprint
    f = _vecoli_run(tmp_path, ["A[c]"], [[1], [2]])
    parquet_guard.install()
    names = parquet_fingerprint(f)["names"]
    assert "time" in names and "bulk" in names and "global_time" not in names and "bulk__count" not in names


def test_a_distilled_output_with_its_own_summary_lists_its_generations(tmp_path):
    """A folder holding only a distilled.pq and the distilling tool's distilled_summary.json (as made
    for vEcoli runs) is a lineage, read from its distilled.pq: its generations are listed."""
    import json
    import pyarrow as pa
    import pyarrow.parquet as pq
    from viva_wholecell_explorer import lineages, parquet_guard
    parquet_guard.install()
    run = tmp_path / "out" / "some_vecoli_run"
    run.mkdir(parents=True)
    gens = [3, 1, 2]                                  # out of order
    rows = [(g, float(t)) for g in gens for t in range(4)]
    pq.write_table(pa.table({"time": [t for _, t in rows], "generation": [g for g, _ in rows],
                             "listeners__mass__dry_mass": [1.0] * len(rows)}), run / "distilled.pq")
    (run / "distilled_summary.json").write_text(json.dumps({"per_generation": [{"generation": g} for g in gens]}))
    assert lineages.summary_of(run) is None
    assert run.resolve() in lineages.find_lineages(tmp_path / "out")
    meta = lineages.lineage_meta(run)
    assert sorted(g["gen"] for g in meta["gens"]) == sorted(gens)


def test_a_generation_of_a_distilled_output_without_agent_ids_opens(tmp_path):
    """A distilled.pq that keeps no agent_id (vEcoli's, distilled for comparison) still opens by
    generation: that generation's rows, in time order."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    from viva_wholecell_explorer import parquet_guard
    from viva_wholecell_explorer.recorded import RecordedRun
    parquet_guard.install()
    run = tmp_path / "out" / "distilled_run"
    run.mkdir(parents=True)
    rows = [(2, 5.0, 7.0), (1, 1.0, 3.0), (2, 4.0, 6.0), (1, 0.0, 2.0)]     # mixed generations, out of order
    pq.write_table(pa.table({"time": [r[1] for r in rows], "generation": [r[0] for r in rows],
                             "listeners__mass__dry_mass": [r[2] for r in rows]}), run / "distilled.pq")
    r = RecordedRun(run, 2, tmp_path / "derived")
    t = r.read_history(["global_time", "listeners__mass__dry_mass"])
    want = sorted((r_[1], r_[2]) for r_ in rows if r_[0] == 2)
    assert list(zip(t["global_time"].to_pylist(), t["listeners__mass__dry_mass"].to_pylist())) == want
