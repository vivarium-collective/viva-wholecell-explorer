"""One parquet read at a time in the viewer's process.

The Explorer serves pages on several threads, and they read parquet at the same time (listing
lineages, a run's history, a replay's comparison). With pyarrow 25 (Python 3.12, macOS arm64) such
concurrent reads crash the process now and then (a segmentation fault in ``ParquetFile.__init__``,
from ``pq.read_schema``): with reads serialised, 12 starts in 12 ran clean, against 5 crashes in 9
without (2026-12-09). Until that is fixed in pyarrow, ``install()`` puts the module's readers behind
one lock; a read takes milliseconds, so pages hardly notice.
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

    for name in ("read_schema", "read_table", "read_metadata", "read_pandas"):
        if hasattr(pq, name):
            setattr(pq, name, locked(getattr(pq, name)))
    base = pq.ParquetFile
    for name in ("__init__", "read", "read_row_group", "read_row_groups", "iter_batches"):
        if hasattr(base, name):
            setattr(base, name, locked(getattr(base, name)))
    _INSTALLED = True
