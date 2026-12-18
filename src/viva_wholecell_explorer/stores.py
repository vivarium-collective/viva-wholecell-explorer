"""Read any emitter's output: xarray (zarr) and sqlite stores, converted once to parquet.

The Explorer's readers (lineages.py, recorded.py, run_view.py) read the parquet
emitter's layout. The model has other emitters, and a run may have used any of
them:

* **xarray** (``viva_emitters`` XArrayEmitter, single-cell or the lineage
  workflow's): a zarr store ``<x>.zarr/experiment_id=E/variant=V/lineage_seed=S/``
  with one group per recorded variable (``<var>/generation=G`` arrays, a
  ``id_<var>`` coordinate for a vector), ``time_gen=G`` for time, and per-
  generation attributes (``gen=G``: the agent and metadata;
  ``division_reached_gen=G``). Variables are named by their leaf only, so the
  listener each belongs to comes from the model's declared listener fields
  (``field_listener``); a name no listener declares, or that two share, is kept
  as a column of its own (Measurements places those by name). ``bulk`` counts
  are indexed by the model's species order (``bulk_ids``: the cache's).
  An xarray view records only the variables its config lists.
* **sqlite** (process_bigraph's SQLiteEmitter, ``emitter="sqlite"``): a
  database with ``history(simulation_id, step, global_time, state)``, where
  ``state`` is the JSON of ``global_time`` and the listeners (no bulk counts).

Each is converted to the workflow parquet layout under ``dest``
(``<name>/history/experiment_id=/variant=/lineage_seed=/generation=/agent_id=/``),
once per source modification time, so every page reads it like any run. The
converted files are derived (regenerable). The ``null`` and RAM emitters keep
nothing on disk, so there is nothing to read.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import sqlite3
import tempfile
import threading
from pathlib import Path

import numpy as np

_STAMP = ".converted_from"
# Bumped when a conversion changes what it writes, so copies made by an older converter are made
# again. 2: sqlite keeps whole numbers as int64 (float64 rounded unique indexes above 2**53) and
# keeps text (the medium a run recorded each tick).
CONVERTER_VERSION = 2


def _safe(s: str) -> str:
    return re.sub(r"[^\w.=-]+", "_", str(s))[:120]


def _dest_for(dest: Path, source: Path, key: str) -> Path:
    h = hashlib.sha1(f"{Path(source).resolve()}|{key}".encode()).hexdigest()[:10]
    return Path(dest) / f"{_safe(Path(source).stem)}_{h}"


def _fresh(out: Path, source: Path) -> bool:
    """Converted already (``out``: the converted lineage), from this version of the source."""
    st = out / _STAMP
    if not st.exists():
        return False
    try:
        got = json.loads(st.read_text(encoding="utf-8"))
        return got.get("mtime") == _mtime(source) and got.get("version") == CONVERTER_VERSION
    except (OSError, ValueError):
        return False


def _mtime(source: Path) -> float:
    """When the source last changed. A zarr store: its group metadata (zarr.json down to the
    lineage groups, rewritten on every flush) -- not every chunk file, which a big store has
    thousands of. A sqlite database: the file and its write-ahead log."""
    source = Path(source)
    if source.is_dir():
        metas = [p for pat in ("zarr.json", "*/zarr.json", "*/*/zarr.json", "*/*/*/zarr.json") for p in source.glob(pat)]
        return max((m.stat().st_mtime for m in metas), default=source.stat().st_mtime)
    wal = source.with_name(source.name + "-wal")
    return max(source.stat().st_mtime, wal.stat().st_mtime if wal.exists() else 0.0)


STILL_WRITING_S = 120.0


def still_being_written(source) -> bool:
    """Changed in the last couple of minutes: a run still writing it. Converting it now would
    only be thrown away on the next write, so it is left until it settles."""
    import time
    try:
        return time.time() - _mtime(Path(source)) < STILL_WRITING_S
    except OSError:
        return False


def _finish(tmp: Path, out: Path, source: Path) -> Path:
    (tmp / _STAMP).write_text(json.dumps({"source": str(Path(source).resolve()), "mtime": _mtime(source),
                                          "version": CONVERTER_VERSION}), encoding="utf-8")
    if out.exists():
        shutil.rmtree(out)
    os.replace(tmp, out)                        # never a half-written conversion in place
    # the Explorer's own conversion was rewritten from a checked source: its parquet is first seen now
    from viva_wholecell_explorer.integrity import forget
    forget(out)
    return out


def _column(var: str, field_listener: dict) -> str:
    listener = field_listener.get(var)
    return f"listeners__{listener}__{var}" if listener else var


def field_listener_map(listener_fields: list) -> dict:
    """field leaf name -> its listener, from the model's declared listener
    fields (process catalog ``listener_fields``); names two listeners share
    are left out (they stay the run's own columns)."""
    seen: dict = {}
    for f in listener_fields or []:
        leaf = f["column"].split("__")[-1]
        seen.setdefault(leaf, set()).add(f["listener"])
    return {leaf: next(iter(ls)) for leaf, ls in seen.items() if len(ls) == 1}


def cache_bulk_ids(cache_dir) -> "list | None":
    """The model's bulk species, in its own order (initial_state.json)."""
    p = Path(cache_dir) / "initial_state.json" if cache_dir else None
    if p is None or not p.exists():
        return None
    try:
        b = json.loads(p.read_text(encoding="utf-8"))["bulk"]
        i = [f[0] for f in b["dtype"]].index("id")
        return [str(r[i]) for r in b["data"]]
    except (OSError, ValueError, KeyError, IndexError):
        return None


# --------------------------------------------------------------------------- xarray / zarr

def zarr_lineages(path) -> list:
    """Every lineage (``lineage_seed=S`` group) in a zarr store, or in the
    ``*.zarr`` stores directly under a folder."""
    path = Path(path)
    stores = [path] if path.suffix == ".zarr" or (path / "zarr.json").exists() and path.name.endswith(".zarr") \
        else sorted(path.glob("*.zarr")) if path.is_dir() else []
    out = []
    for st in stores:
        out += sorted(p for p in st.glob("experiment_id=*/variant=*/lineage_seed=*") if p.is_dir())
    return out


def _zarr_target(group: Path, dest: Path) -> tuple:
    """(store, its converted lineage folder) for a zarr lineage group."""
    group = Path(group)
    store = next((p for p in [group, *group.parents] if p.suffix == ".zarr"), group)
    parts = {k: v for k, v in (x.split("=", 1) for x in group.relative_to(store).parts if "=" in x)}
    exp, var, seed = parts.get("experiment_id", store.stem), parts.get("variant", "0"), parts.get("lineage_seed", "0")
    out_root = _dest_for(dest, store.parent, f"zarr|{exp}")
    return store, out_root / "history" / f"experiment_id={_safe(exp)}" / f"variant={_safe(var)}" / f"lineage_seed={_safe(seed)}"


def _sqlite_target(db: Path, sim_id: str, dest: Path) -> Path:
    name = None
    try:
        con = sqlite3.connect(_ro_uri(db), uri=True)
        try:
            row = con.execute("SELECT name FROM simulations WHERE simulation_id = ?", (sim_id,)).fetchone()
            name = row[0] if row else None
        finally:
            con.close()
    except sqlite3.Error:
        pass
    exp = _safe(name or f"sqlite_run_{str(sim_id)[:8]}")     # the emitter may leave its name unset
    return _dest_for(dest, db, sim_id) / "history" / f"experiment_id={exp}" / "variant=0" / "lineage_seed=0"


def _file_target(f: Path, dest: Path) -> Path:
    return _dest_for(dest, f, "lineage-file")


def convert_lineage_file(f: Path, dest: Path) -> Path:
    """A single-file lineage (lineages.is_lineage_file) -> a folder holding it as ``distilled.pq``, so
    every page reads it as a distilled lineage. Its columns already named as the Explorer names recorded
    paths (``a__b__c``): the folder links to the file, nothing is copied. Named by dots (``a.b.c``): a copy
    with each such path joined by ``__`` instead, values as they are."""
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.lineages import _STORE_PATH
    f = Path(f).resolve()
    out = _file_target(f, dest)
    if _fresh(out, f) and out.is_dir():
        return out
    from viva_wholecell_explorer.integrity import check_parquet
    (f,) = check_parquet(f.parent, [f])          # as the run wrote it, before it is read through a copy
    names = pq.read_schema(f).names
    dotted = {n: n.replace(".", "__") for n in names if _STORE_PATH.match(n) and n.replace(".", "__") not in names}
    tmp = Path(tempfile.mkdtemp(dir=dest, prefix=".converting_"))
    try:
        if dotted:                               # the file checked just above (check_parquet)
            t = pq.read_table(f)
            pq.write_table(t.rename_columns([dotted.get(c, c) for c in t.column_names]), tmp / "distilled.pq")
        else:                                    # the file checked above (check_parquet); read through it
            os.symlink(f, tmp / "distilled.pq")
        return _finish(tmp, out, f)
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


def converted_lineages(path, dest, sim_id=None) -> "list | None":
    """The converted lineages for ``path`` if every one is already converted
    from its current version; None if any still needs converting."""
    path, dest = Path(path), Path(dest)
    from viva_wholecell_explorer.lineages import is_lineage_file
    if is_lineage_file(path):
        out = _file_target(path.resolve(), dest)
        return [out] if out.is_dir() and _fresh(out, path.resolve()) else None
    if path.is_file() and path.suffix in (".db", ".sqlite", ".sqlite3"):
        targets = [(path, _sqlite_target(path, s, dest)) for s in ([sim_id] if sim_id else sqlite_simulations(path))]
    else:
        targets = [_zarr_target(g, dest) for g in zarr_lineages(path)]
    if any(not (lin.is_dir() and _fresh(lin, src)) for src, lin in targets):
        return None
    return [lin for _, lin in targets]


BULK_CHUNK = 256                                # ticks of the bulk matrix in memory at a time


def _write_with_bulk(path: Path, cols: dict, n: int, sub, key: str, bulk_ids) -> None:
    """Write a generation with its molecule counts, a chunk of ticks at a time, so a long
    generation's (ticks x ~16,000) matrix is never all in memory as Python objects. The
    species ids are written once, in the first row (readers take them from row 0), not
    repeated on every tick."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    arr = sub[key]
    width = int(arr.shape[1])
    ids = [str(x) for x in sub["id_bulk"][:]] if "id_bulk" in sub.array_keys() else [str(i) for i in range(width)]
    # named by the model's species order only when the run's count of species is the model's:
    # another model (another order) keeps its numeric ids rather than wrong names
    if bulk_ids is not None and len(ids) == len(bulk_ids) and all(i.lstrip("-").isdigit() for i in ids):
        ids = [bulk_ids[int(i)] if 0 <= int(i) < len(bulk_ids) else i for i in ids]
    id_values = pa.array(ids, type=pa.string())
    writer = None
    try:
        for lo in range(0, n, BULK_CHUNK):
            hi = min(n, lo + BULK_CHUNK)
            block = np.asarray(arr[lo:hi], dtype=np.int64)
            counts = pa.ListArray.from_arrays(pa.array(np.arange(0, (hi - lo) * width + 1, width, dtype=np.int32)),
                                              pa.array(block.ravel()))
            first = lo == 0
            offs = np.full(hi - lo + 1, width if first else 0, dtype=np.int32)
            offs[0] = 0
            id_col = pa.ListArray.from_arrays(pa.array(offs), id_values if first else pa.array([], type=pa.string()))
            table = pa.table({**{k: v.slice(lo, hi - lo) for k, v in cols.items()},
                              "bulk__count": counts, "bulk__id": id_col})
            if writer is None:
                writer = pq.ParquetWriter(path, table.schema)
            writer.write_table(table)
    finally:
        if writer is not None:
            writer.close()


def convert_zarr_lineage(group: Path, dest: Path, field_listener: dict, bulk_ids: "list | None" = None) -> Path:
    """One zarr lineage group -> a workflow-layout parquet lineage under
    ``dest``. Returns the converted ``lineage_seed=S`` folder."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    import zarr
    group = Path(group)
    # the stores of one experiment in one folder (a workflow writes one per variant and seed) go
    # under one root, so its seeds sit side by side as a workflow lineage's do
    store, lineage = _zarr_target(group, dest)
    if _fresh(lineage, store) and lineage.is_dir():
        return lineage
    from viva_wholecell_explorer.integrity import check_zarr
    check_zarr(group)                 # what was already converted is unchanged, before converting again
    g = zarr.open_group(str(group), mode="r")
    attrs = dict(g.attrs)
    gens = sorted(int(k.split("=", 1)[1]) for k in g.array_keys() if k.startswith("time_gen="))
    variables = sorted(k for k in g.group_keys())
    tmp = Path(tempfile.mkdtemp(dir=dest, prefix=".converting_"))
    try:
        for gen in gens:
            t = np.asarray(g[f"time_gen={gen}"][:], dtype=float)
            n = len(t)
            if not n:
                continue
            cols = {"global_time": pa.array(t)}
            bulk = None
            for v in variables:
                if v == "global_time":
                    continue
                sub = g[v]
                key = f"generation={gen}"
                if key not in sub.array_keys():
                    continue
                if v == "bulk":
                    bulk = (sub, key)                     # written below, a chunk of ticks at a time
                    continue
                a = np.asarray(sub[key][:])[:n]
                name = _column(v, field_listener)
                if a.ndim == 1:
                    cols[name] = pa.array(a.astype(float) if a.dtype.kind in "fiub" else a)
                elif a.ndim == 2 and a.dtype.kind in "fiub":
                    flat = a.astype(float)
                    cols[name] = pa.ListArray.from_arrays(
                        pa.array(np.arange(0, flat.size + 1, flat.shape[1] or 1, dtype=np.int32)[: len(flat) + 1]),
                        pa.array(flat.ravel()))
            meta = attrs.get(f"gen={gen}") or {}
            agent = str(meta.get("agent_id") or "0" * gen)
            d = tmp / f"generation={gen}" / f"agent_id={_safe(agent)}"
            d.mkdir(parents=True, exist_ok=True)
            if bulk is None:
                pq.write_table(pa.table(cols), d / "0.pq")
            else:
                _write_with_bulk(d / "0.pq", cols, n, *bulk, bulk_ids)
        (tmp / "zarr_attrs.json").write_text(json.dumps(attrs, default=str), encoding="utf-8")
        lineage.parent.mkdir(parents=True, exist_ok=True)
        return _finish(tmp, lineage, store)
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


# --------------------------------------------------------------------------- sqlite

def _ro_uri(db) -> str:
    """A read-only sqlite URI, escaped (a path with # or ? in it otherwise opens nothing)."""
    return Path(db).resolve().as_uri() + "?mode=ro"


def sqlite_simulations(db) -> list:
    """The simulations in a sqlite emitter database (ids with history)."""
    try:
        con = sqlite3.connect(_ro_uri(db), uri=True)
        try:
            return [r[0] for r in con.execute("SELECT DISTINCT simulation_id FROM history")]
        finally:
            con.close()
    except sqlite3.Error:
        return []


def _flatten(d: dict, pre: str = "") -> dict:
    out = {}
    for k, v in d.items():
        key = f"{pre}__{k}" if pre else str(k)
        if isinstance(v, dict):
            out.update(_flatten(v, key))
        else:
            out[key] = v
    return out


def _sqlite_column(vals: list):
    """One recorded field, every tick, as an arrow column of the type it was recorded as: whole
    numbers stay int64 (a unique index is above 2**53, which float64 cannot hold exactly), other
    numbers float64, text stays text, and lists of numbers likewise. None where a tick did not
    record it. None (left out) for anything else, which then reads as not recorded."""
    import pyarrow as pa
    num = (int, float)
    present = [v for v in vals if v is not None]
    if not present:
        return None
    if all(isinstance(v, bool) for v in present):
        return pa.array(vals, type=pa.bool_())
    if all(isinstance(v, int) and not isinstance(v, bool) for v in present):
        return pa.array(vals, type=pa.int64())
    if all(isinstance(v, num) for v in present):
        return pa.array([None if v is None else float(v) for v in vals], type=pa.float64())
    if all(isinstance(v, str) for v in present):
        return pa.array(vals, type=pa.string())
    if all(isinstance(v, list) for v in present):
        items = [x for v in present for x in v]
        if all(isinstance(x, bool) for x in items) and items:
            return pa.array(vals, type=pa.list_(pa.bool_()))
        if all(isinstance(x, int) and not isinstance(x, bool) for x in items):
            return pa.array(vals, type=pa.list_(pa.int64()))
        if all(isinstance(x, num) for x in items):
            return pa.array([None if v is None else [float(x) for x in v] for v in vals], type=pa.list_(pa.float64()))
        if all(isinstance(x, str) for x in items):
            return pa.array(vals, type=pa.list_(pa.string()))
    return None


def is_emitter_db(path) -> bool:
    """A sqlite database a sqlite emitter wrote, whatever its file name (``history.db`` by the
    emitter's default, ``composite-runs.db`` from ``build_composite``, ``runs.db`` from
    v2ecoli's ``sqlite_emitter()``): it has a ``history`` table of ``simulation_id`` and ``state``.
    A workbench study's runs.db (``runs_meta`` only) is not one."""
    path = Path(path)
    if not (path.is_file() and path.suffix in (".db", ".sqlite", ".sqlite3")):
        return False
    try:
        con = sqlite3.connect(_ro_uri(path), uri=True)
        try:
            cols = {r[1] for r in con.execute("PRAGMA table_info(history)")}
        finally:
            con.close()
    except sqlite3.Error:
        return False
    return {"simulation_id", "state"} <= cols


def convert_sqlite_simulation(db: Path, sim_id: str, dest: Path) -> Path:
    """One simulation of a sqlite emitter database -> a workflow-layout
    parquet lineage (one generation, listeners only). Returns its folder."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    db = Path(db)
    lineage = _sqlite_target(db, sim_id, dest)
    if _fresh(lineage, db) and lineage.is_dir():
        return lineage
    con = sqlite3.connect(_ro_uri(db), uri=True)
    try:
        rows = con.execute("SELECT global_time, state FROM history WHERE simulation_id = ? ORDER BY step",
                           (sim_id,)).fetchall()
    finally:
        con.close()
    from viva_wholecell_explorer.integrity import check_sqlite
    check_sqlite(db, sim_id, rows)    # the ticks already read are unchanged, before converting again
    recs = []
    for gt, state in rows:
        try:
            s = json.loads(state)
        except ValueError:
            continue
        flat = _flatten({k: v for k, v in s.items() if k != "global_time"})
        flat["global_time"] = float(gt if gt is not None else s.get("global_time", 0.0))
        recs.append(flat)
    keys = sorted({k for r in recs for k in r})
    cols = {}
    for k in keys:
        col = _sqlite_column([r.get(k) for r in recs])
        if col is not None:
            cols[k] = col
    tmp = Path(tempfile.mkdtemp(dir=dest, prefix=".converting_"))
    try:
        d = tmp / "generation=1" / "agent_id=0"
        d.mkdir(parents=True, exist_ok=True)
        pq.write_table(pa.table(cols), d / "0.pq")
        lineage.parent.mkdir(parents=True, exist_ok=True)
        return _finish(tmp, lineage, db)
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


# --------------------------------------------------------------------------- any store

_LOCKS: dict = {}
_LOCKS_GUARD = threading.Lock()


def _lock_for(path: Path) -> threading.Lock:
    with _LOCKS_GUARD:
        return _LOCKS.setdefault(str(Path(path).resolve()), threading.Lock())


def readable_lineages(path, dest, field_listener: dict, bulk_ids: "list | None" = None, sim_id=None) -> list:
    """The parquet lineages for any emitter's output at ``path`` (converting a
    zarr store or a sqlite database, once). [] when ``path`` is none of these.
    One conversion of a source at a time (the Explorer serves requests in
    parallel): a second caller waits, then finds it converted."""
    path = Path(path)
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    with _lock_for(path):
        return _readable(path, dest, field_listener, bulk_ids, sim_id)


def _readable(path: Path, dest: Path, field_listener: dict, bulk_ids, sim_id) -> list:
    from viva_wholecell_explorer.lineages import is_lineage_file
    if is_lineage_file(path):
        return [convert_lineage_file(path, dest)]
    if path.is_file() and path.suffix in (".db", ".sqlite", ".sqlite3"):
        sims = [sim_id] if sim_id else sqlite_simulations(path)
        return [convert_sqlite_simulation(path, s, dest) for s in sims]
    groups = zarr_lineages(path)
    return [convert_zarr_lineage(g, dest, field_listener, bulk_ids) for g in groups]
