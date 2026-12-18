"""Tidy what the Explorer derived for runs that are gone.

Under ``<index_dir>`` the Explorer keeps regenerable copies:

* ``converted/``: zarr and sqlite runs converted to the parquet layout (stores.py), and
  single-file lineages read through a folder (a link to the file, or a copy with its columns
  renamed), each stamped with its source (``.converted_from``); removing one never touches the source;
* ``recorded/``: one generation's molecule counts as a matrix (recorded.py), stamped with its
  lineage (``source.json``);
* ``means/``: a lineage's average count of every molecule (behaviour.py), naming its lineage;
* ``baseline_output_*.json``: what the baseline model's code writes (baseline.py), one per model
  build and checkout; only the newest per model build is kept.

``tidy`` deletes a copy whose source no longer exists, a conversion left half-done by a crash,
and the superseded int32 count files. It never touches a copy whose source is still there,
a replay (``runs/``), or anything without a stamp it can read. Everything it deletes is
rebuilt on use if the source comes back.
"""
from __future__ import annotations

import json
import shutil
import time
from pathlib import Path

from viva_wholecell_explorer.recorded import LEGACY_BULK_FILES, SOURCE_FILE
from viva_wholecell_explorer.stores import _STAMP

STALE_TEMP_S = 6 * 3600          # a ".converting_" folder this old is a crash leftover
KEEP_VIEWS = 12                  # per view and model build: one per model code it was built with
KEEP_BUILDERS = 3                # staged copies of the builders (one per Explorer version)


def _size(p: Path) -> int:
    if p.is_file():
        return p.stat().st_size
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())


def _source(stamp: Path, key: str) -> "Path | None":
    try:
        v = json.loads(stamp.read_text(encoding="utf-8")).get(key)
    except (OSError, ValueError, AttributeError):
        return None
    return Path(v) if v else None


def _remove(p: Path, removed: list) -> None:
    try:
        n = _size(p)
        shutil.rmtree(p) if p.is_dir() else p.unlink()
        removed.append((p, n))
    except OSError:
        pass


def tidy(index_dir) -> list:
    """Delete derived copies whose source is gone. Returns [(path, bytes)] removed."""
    root = Path(index_dir)
    removed: list = []
    now = time.time()

    conv = root / "converted"
    if conv.is_dir():
        for top in [d for d in conv.iterdir() if d.is_dir()]:
            if top.name.startswith(".converting_"):
                if now - top.stat().st_mtime > STALE_TEMP_S:
                    _remove(top, removed)
                continue
            # the stamps are listed before any is removed: removing a folder while the walk is under it
            # breaks the walk (Python 3.11's rglob reads directories lazily)
            for stamp in list(top.rglob(_STAMP)):
                if not stamp.exists():                   # inside a folder removed for an earlier stamp
                    continue
                src = _source(stamp, "source")
                if src is not None and not src.exists():
                    _remove(stamp.parent, removed)
            # nothing left that came from a source (and not a folder a conversion just made)
            # (a single-file lineage's folder is itself the converted lineage: already removed above)
            if top.exists() and not any(top.rglob(_STAMP)) and now - top.stat().st_mtime > STALE_TEMP_S:
                _remove(top, removed)

    rec = root / "recorded"
    if rec.is_dir():
        for d in [d for d in rec.iterdir() if d.is_dir()]:
            for old in LEGACY_BULK_FILES:
                if (d / old).exists():
                    _remove(d / old, removed)
            src = _source(d / SOURCE_FILE, "lineage")
            if src is not None and not src.exists():
                _remove(d, removed)
    # the baseline reference (baseline.py) is remade when the model or this checkout's code changes:
    # keep the newest per model build, drop the older ones
    newest: dict = {}
    for f in sorted(root.glob("baseline_output_*_v*.json"), key=lambda x: x.stat().st_mtime):
        sd = f.name.split("_")[2]
        if sd in newest:
            _remove(newest[sd], removed)
        newest[sd] = f
    # views (builders.py) are kept per model code, so every edit to a checkout makes a new one:
    # keep the newest few per view and model build; and the newest few staged builders
    views: dict = {}
    for f in sorted((root / "views").glob("*_v*.json"), key=lambda x: x.stat().st_mtime, reverse=True):
        key = f.name.rsplit("_", 3)[0]                  # "<view>_<model build>"
        views.setdefault(key, []).append(f)
    for fs in views.values():
        for f in fs[KEEP_VIEWS:]:
            _remove(f, removed)
    for f in (root / "views").glob("*.tmp"):
        if now - f.stat().st_mtime > STALE_TEMP_S:
            _remove(f, removed)
    staged = sorted((d for d in (root / "builders").glob("*") if d.is_dir()),
                    key=lambda x: x.stat().st_mtime, reverse=True)
    for d in staged[KEEP_BUILDERS:]:
        _remove(d, removed)
    for jobs in (root / "runs" / ".explorer_code", root / "jobs"):    # copies of the Explorer jobs ran
        copies = sorted((d for d in jobs.glob("*") if d.is_dir()), key=lambda x: x.stat().st_mtime, reverse=True)
        for d in copies[KEEP_BUILDERS:]:
            _remove(d, removed)
    means = root / "means"
    if means.is_dir():
        for f in means.glob("*.json"):
            src = _source(f, "source")
            if src is not None and not src.exists():
                _remove(f, removed)
        for f in means.glob("*.tmp"):
            if now - f.stat().st_mtime > STALE_TEMP_S:
                _remove(f, removed)
    return removed


def tidy_in_background(index_dir, log=None) -> None:
    log = log or (lambda m: print(m, flush=True))
    import threading

    def run():
        try:
            removed = tidy(index_dir)
        except Exception as e:                    # never let tidying stop the Explorer
            log(f"[explorer] tidy of {index_dir} skipped: {type(e).__name__}: {e}")
            return
        if removed:
            mb = sum(n for _, n in removed) / 1e6
            log(f"[explorer] removed {len(removed)} derived copies of runs that are gone ({mb:,.0f} MB)")

    threading.Thread(target=run, daemon=True, name="explorer-tidy").start()
