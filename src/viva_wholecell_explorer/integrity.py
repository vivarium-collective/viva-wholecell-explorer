"""Show a run's data only as its run wrote it (viva_wholecell_explorer/AGENTS.md).

v2ecoli's emitters record nothing about their own files, and the Explorer does not change how the
model runs. So the Explorer fingerprints a run's output the first time it reads it, keeps that in
its own folder, and refuses the run anywhere it would be read once data it already saw is
different -- a value filled in, a column or a tick added to what was there. One check per kind of
storage the emitters write:

* **parquet** (any ``*.pq``: the runner's history, workflow output, a distilled file, the
  Explorer's own conversions): per file, its size, rows, columns and a digest of its footer
  (which carries every column's minimum and maximum per row group, so most value edits change it
  even at the same size).
* **xarray** (a zarr store): a hash of every ``zarr.json`` (names, shapes, types) and the size of
  every chunk file (compressed, so an edited chunk almost always changes size).
* **sqlite**: per simulation, its number of ticks and a hash of every tick's row.

What a run legitimately does is allowed: a run still being written adds files, chunks and ticks
(recorded when first seen), and a run whose per-tick history was cleared after distilling loses
files (forgotten; a removed file cannot show an invented value). What is not: a file, chunk or
tick already seen that is now different.

Limits, stated where the result is shown: an edit made before the Explorer first read a run
cannot be told from the run's own output; and this is a guard against filling gaps, not against
someone who rewrites the fingerprints as well.
"""
from __future__ import annotations

import hashlib
import json
import os
import threading
import time
from pathlib import Path

ROOT: "Path | None" = None          # <index dir>/fingerprints, set by the server; tests set their own
_LOCK = threading.Lock()
_FP_CACHE: dict = {}                 # (path, size, mtime_ns) -> parquet fingerprint


class ChangedOutput(ValueError):
    """Data the Explorer already read for this run is now different: the run is shown nowhere."""


WHY_TAIL = ("It is no longer the run's own output, so it is not shown. Record or replay the run to see its "
            "data. If the folder was meant to hold a new run (re-run into the same place), clear the "
            "Explorer's fingerprint of it: python -m viva_wholecell_explorer.integrity --forget <path>.")


def _root() -> Path:
    return Path(ROOT) if ROOT else Path("out/browser/fingerprints")


def _record_path(kind: str, key: str) -> Path:
    return _root() / f"{kind}_{hashlib.sha1(key.encode()).hexdigest()[:16]}.json"


def _load(kind: str, key: str) -> "dict | None":
    try:
        return json.loads(_record_path(kind, key).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _save(kind: str, key: str, rec: dict) -> None:
    """Temp-write, then swap: never a half-written record in place."""
    p = _record_path(kind, key)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(f".{os.getpid()}.{threading.get_ident()}.tmp")
    tmp.write_text(json.dumps(rec, sort_keys=True), encoding="utf-8")
    os.replace(tmp, p)


def forget(path) -> None:
    """Drop what was recorded about ``path`` (the Explorer rewrote its own conversion of it, or a
    run was meant to be re-run into the same folder)."""
    key = str(Path(path).resolve())
    for kind in ("parquet", "zarr"):
        try:
            _record_path(kind, key).unlink()
        except OSError:
            pass
    for p in _root().glob("sqlite_*.json") if _root().is_dir() else []:
        try:
            if json.loads(p.read_text(encoding="utf-8")).get("db") == key:
                p.unlink()
        except (OSError, ValueError):
            pass


def _now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%S")


def _diff(what: str, rec_files: dict, now: dict) -> list:
    """Entries already recorded whose fingerprint differs now (removed ones are not differences)."""
    out = []
    for rel, fp in rec_files.items():
        cur = now.get(rel)
        if cur is not None and cur != fp:
            fields = [k for k in sorted(set(fp) | set(cur)) if fp.get(k) != cur.get(k)]
            detail = []
            if "rows" in fields:
                detail.append(f"{fp['rows']:,} rows, now {cur['rows']:,}")
            if "columns" in fields:
                added = [c for c in cur.get("names", []) if c not in fp.get("names", [])]
                gone = [c for c in fp.get("names", []) if c not in cur.get("names", [])]
                detail.append("columns " + ", ".join(x for x in (
                    f"added: {', '.join(added[:4])}{' …' if len(added) > 4 else ''}" if added else "",
                    f"missing: {', '.join(gone[:4])}{' …' if len(gone) > 4 else ''}" if gone else "") if x)
                    if added or gone else "columns reordered")
            if not detail:       # same rows and columns: the values in it were changed
                detail.append("its values" + (f": {fp['bytes']:,} bytes, now {cur['bytes']:,}"
                                              if "bytes" in fields else ""))
            out.append(f"{rel} ({'; '.join(detail)})")
    return out


def _refuse(name: str, what: str, rec: dict, changed: list) -> None:
    shown = "; ".join(changed[:3]) + (f"; and {len(changed) - 3} more" if len(changed) > 3 else "")
    raise ChangedOutput(f"{name}: data the Explorer first read on {rec.get('first_seen', '?').replace('T', ' ')} "
                        f"has changed since ({what}): {shown}. " + WHY_TAIL)


# ---------------------------------------------------------------------------------------- parquet

def run_signature(group) -> "str | None":
    """What changes only when the run is run again, where its layout records one: the runner's
    ``<id>_summary.json`` (every generation's wall-clock time) or an Explorer recording's
    ``meta.json`` (its ``created`` time). A different signature means the folder holds a new run,
    so its output is first seen now; the same signature with different data means the data was
    changed. Workflow output, zarr stores and sqlite databases record nothing of the kind: for
    those a deliberate re-run into the same place needs ``--forget``."""
    g = Path(group)
    for d in (g, g.parent):
        for f in sorted(d.glob("*_summary.json")):
            return "summary:" + hashlib.sha256(f.read_bytes()).hexdigest()
        m = d / "meta.json"
        if m.is_file():
            try:
                created = json.loads(m.read_text(encoding="utf-8")).get("created")
            except (OSError, ValueError):
                created = None
            if created:
                return f"created:{created}"
    return None


def parquet_fingerprint(f: Path) -> dict:
    import pyarrow.parquet as pq
    st = f.stat()
    ck = (str(f), st.st_size, st.st_mtime_ns)
    fp = _FP_CACHE.get(ck)
    if fp is None:
        md = pq.read_metadata(f)
        names = list(md.schema.to_arrow_schema().names)      # the file as written (not parquet_guard's reading)
        foot = md.to_dict()
        foot.pop("created_by", None)
        fp = {"bytes": st.st_size, "rows": md.num_rows, "names": names,
              "columns": hashlib.sha1("\x00".join(names).encode()).hexdigest()[:16],
              "footer": hashlib.sha256(json.dumps(foot, sort_keys=True, default=str).encode()).hexdigest()}
        _FP_CACHE[ck] = fp
    return fp


def check_parquet(group, files) -> list:
    """``files`` (parquet, all under ``group``: a lineage or a run's output folder) as their run
    wrote them, or ChangedOutput. Files seen before must be unchanged; files not seen before are
    recorded now. Returns ``files``, so a reader writes ``for f in check_parquet(d, files)``."""
    files = [Path(f) for f in files]
    if not files:
        return files
    group = Path(group).resolve()
    key = str(group)
    now = {}
    for f in files:
        try:
            rel = str(Path(f).resolve().relative_to(group))
        except ValueError:
            rel = str(Path(f).resolve())
        try:
            fp = parquet_fingerprint(Path(f))
        except (OSError, ValueError) as e:
            raise ChangedOutput(f"{group.name}: {rel} cannot be read as a parquet file ({e}). " + WHY_TAIL)
        now[rel] = fp
    sig = run_signature(group)
    with _LOCK:
        rec = _load("parquet", key)
        if rec is not None and sig and rec.get("signature") and rec["signature"] != sig:
            rec = None                     # the run was run again: its new output is first seen now
        rec = rec or {"path": key, "first_seen": _now(), "files": {}, "signature": sig}
        changed = _diff("parquet", rec["files"], now)
        if changed:
            _refuse(group.name, "parquet files", rec, changed)
        new = {r: fp for r, fp in now.items() if r not in rec["files"]}
        if new or rec.get("signature") != sig:
            rec["files"].update(new)
            rec["signature"] = rec.get("signature") or sig
            _save("parquet", key, rec)
    return files


def first_seen(group) -> "str | None":
    """When the Explorer first read this run's parquet output (what its checks compare against)."""
    rec = _load("parquet", str(Path(group).resolve()))
    return rec.get("first_seen") if rec else None


# ------------------------------------------------------------------------------------ xarray (zarr)

def zarr_fingerprint(group: Path) -> dict:
    out = {}
    for p in sorted(Path(group).rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(group))
        if p.name in ("zarr.json", ".zarray", ".zgroup", ".zattrs", ".zmetadata"):
            out[rel] = {"bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
        else:
            out[rel] = {"bytes": p.stat().st_size}
    return out


def check_zarr(group) -> None:
    """A zarr lineage group as its run wrote it, before it is converted, or ChangedOutput. A chunk
    already seen must keep its size. A metadata file may change only as the store grows: an
    array's shape may get longer and attributes may be added (a new generation's), but its type,
    chunking, codecs and every attribute already there must not change."""
    group = Path(group).resolve()
    key = str(group)
    now = zarr_fingerprint(group)
    meta_now = {r: _meta_parts(group / r) for r, fp in now.items() if "sha256" in fp}
    with _LOCK:
        rec = _load("zarr", key) or {"path": key, "first_seen": _now(), "files": {}, "meta": {}}
        chunks_then = {r: fp for r, fp in rec["files"].items() if "sha256" not in fp}
        changed = _diff("zarr", chunks_then, now)
        for r, then in rec.get("meta", {}).items():
            cur = meta_now.get(r)
            if cur is not None and not _grew_only(then, cur):
                changed.append(f"{r} (its metadata)")
        if changed:
            _refuse(group.name, "zarr chunks and metadata", rec, changed)
        rec["files"] = {**rec["files"], **now}
        rec["meta"] = {**rec.get("meta", {}), **meta_now}
        _save("zarr", key, rec)


def _meta_parts(p: Path) -> dict:
    """A zarr metadata file split into what may change as the store grows (shape; new attributes)
    and what may not (everything else; each attribute already there)."""
    try:
        m = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"unreadable": True}
    h = lambda x: hashlib.sha256(json.dumps(x, sort_keys=True, default=str).encode()).hexdigest()[:16]
    attrs = m.get("attributes") if isinstance(m.get("attributes"), dict) else {}
    if p.name == ".zattrs":                      # zarr v2: the file is the attributes
        attrs, m = m, {}
    rest = {k: v for k, v in m.items() if k not in ("shape", "attributes")}
    return {"shape": m.get("shape"), "rest": h(rest), "attrs": {k: h(v) for k, v in attrs.items()}}


def _grew_only(then: dict, cur: dict) -> bool:
    if then.get("unreadable") or cur.get("unreadable") or then.get("rest") != cur.get("rest"):
        return False
    a, b = then.get("shape"), cur.get("shape")
    if a != b and not (isinstance(a, list) and isinstance(b, list) and len(a) == len(b)
                       and all(y >= x for x, y in zip(a, b))):
        return False
    return all(cur.get("attrs", {}).get(k) == v for k, v in then.get("attrs", {}).items())


# ------------------------------------------------------------------------------------------ sqlite

def check_sqlite(db, sim_id: str, rows: list) -> None:
    """One simulation of a sqlite emitter database as it was first read: its first n ticks (n as
    then) unchanged, or ChangedOutput. More ticks than then (a run continued) are allowed."""
    db = Path(db).resolve()
    key = f"{db}|{sim_id}"
    with _LOCK:
        rec = _load("sqlite", key)
        def digest(rs):
            h = hashlib.sha256()
            for r in rs:
                h.update(json.dumps(r, default=str).encode())
                h.update(b"\x00")
            return h.hexdigest()
        if rec is not None:
            n = rec["n"]
            if len(rows) < n or digest(rows[:n]) != rec["sha256"]:
                what = (f"{n:,} time steps, now {len(rows):,}" if len(rows) < n else "the values of time steps already read")
                raise ChangedOutput(f"{sim_id} in {db.name}: the simulation the Explorer first read on "
                                    f"{rec.get('first_seen', '?').replace('T', ' ')} has changed since ({what}). " + WHY_TAIL)
        if rec is None or len(rows) > rec["n"]:
            _save("sqlite", key, {"db": str(db), "sim": sim_id, "n": len(rows), "sha256": digest(rows),
                                  "first_seen": (rec or {}).get("first_seen") or _now()})


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Forget the Explorer's fingerprint of a run's output "
                                             "(after it was meant to be re-run into the same folder).")
    ap.add_argument("--forget", required=True, help="the run's output folder, zarr group or sqlite database")
    ap.add_argument("--root", help="the fingerprints folder (default: out/browser/fingerprints)")
    a = ap.parse_args()
    if a.root:
        ROOT = Path(a.root)
    forget(a.forget)
    print(f"forgot {a.forget}")
