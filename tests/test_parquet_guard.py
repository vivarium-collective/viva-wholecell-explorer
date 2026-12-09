"""Parquet reads in the viewer's process go one at a time (parquet_guard): concurrent ones crash
pyarrow 25 now and then. Installed, the readers still read, from any number of threads."""
from __future__ import annotations

import threading

import pyarrow as pa
import pyarrow.parquet as pq

from viva_ecoli_explorer import parquet_guard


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
