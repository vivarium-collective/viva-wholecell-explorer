"""One parquet read at a time in the viewer's process.

The Explorer serves pages on several threads, and they read parquet at the same time (listing
lineages, a run's history, a replay's comparison). With pyarrow 25 (Python 3.12, macOS arm64) such
concurrent reads crash the process now and then (a segmentation fault in ``ParquetFile.__init__``,
from ``pq.read_schema``): with reads serialised, 12 starts in 12 ran clean, against 5 crashes in 9
without (2026-12-09). Until that is fixed in pyarrow, ``install()`` puts the module's readers behind
one lock; a read takes milliseconds, so pages hardly notice.

It also reads vEcoli's history as v2ecoli's: vEcoli's ParquetEmitter names the time column ``time``
where v2ecoli's names it ``global_time`` (every other column is named alike). A file with ``time``
and no ``global_time`` has ``time`` presented as ``global_time``, in its schema and in the tables
read from it; files that have ``global_time`` are read as they are. Likewise vEcoli's molecule
counts, ``bulk``, are presented as v2ecoli's ``bulk__count``; their ids are not on each row in vEcoli
(they are in the run's configuration), so ``lineages.bulk_ids`` gives them for either model.
"""
from __future__ import annotations

import functools
import threading

LOCK = threading.RLock()
_INSTALLED = False


def install() -> None:
    """Serialise pyarrow.parquet's readers in this process (once; idempotent)."""
    global _INSTALLED
    if _INSTALLED:
        return
    import pyarrow.parquet as pq

    def locked(f):
        @functools.wraps(f)
        def call(*a, **k):
            with LOCK:
                return f(*a, **k)
        return call

    raw_schema, raw_table = pq.read_schema, pq.read_table

    def read_schema(where, *a, **k):
        return _as_global_time_schema(raw_schema(where, *a, **k))

    def read_table(source, *a, columns=None, **k):
        if columns is not None and any(c in columns for c in RENAMED):
            have = raw_schema(source).names if isinstance(source, (str, bytes)) or hasattr(source, "__fspath__") else None
            if have is not None:
                back = {ours: theirs for ours, theirs in RENAMED.items() if ours not in have and theirs in have}
                columns = [back.get(c, c) for c in columns]
        return _as_global_time_table(raw_table(source, *a, columns=columns, **k))

    pq.read_schema = functools.wraps(raw_schema)(read_schema)
    pq.read_table = functools.wraps(raw_table)(read_table)
    for name in ("read_schema", "read_table", "read_metadata", "read_pandas"):
        if hasattr(pq, name):
            setattr(pq, name, locked(getattr(pq, name)))
    base = pq.ParquetFile
    for name in ("__init__", "read", "read_row_group", "read_row_groups", "iter_batches"):
        if hasattr(base, name):
            setattr(base, name, locked(getattr(base, name)))
    _INSTALLED = True


TIME, OTHER_TIME = "global_time", "time"          # v2ecoli's name for the time column; vEcoli's
RENAMED = {TIME: OTHER_TIME, "bulk__count": "bulk"}   # v2ecoli's column name -> vEcoli's


def _as_global_time_schema(schema):
    for ours, theirs in RENAMED.items():
        names = schema.names
        if ours not in names and theirs in names:
            i = names.index(theirs)
            schema = schema.set(i, schema.field(i).with_name(ours))
    return schema


def _as_global_time_table(table):
    names = table.column_names
    new = list(names)
    for ours, theirs in RENAMED.items():
        if ours not in names and theirs in names:
            new[names.index(theirs)] = ours
    return table if new == names else table.rename_columns(new)
