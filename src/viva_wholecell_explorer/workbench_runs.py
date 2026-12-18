"""Every run the workbench knows about, for the Explorer.

The workbench records each study's runs in ``<study>/runs.db`` (table
``runs_meta``: ``run_id``, ``params_json`` -- cache_dir, out_dir, seed,
start_gen, generations, perturbations, resume_dill --, ``emitter_path``,
``manifest_json``, ``status``) and names them in ``<study>/study.yaml`` (its
``runs`` list: run_id, variant, seed, note). This reads both, read-only, for
every workspace the Explorer knows, and turns each run into the lineage(s) its
output holds (``lineages.py``), labelled by study, variant and seed.

A long lineage is often run in segments, each resuming from the previous one's
saved state (``resume_dill: out/<prev>/gen_dills/genN.dill``). Those segments
are linked into a chain, so a lineage can be followed across all of them.

Nothing here writes: the databases are opened ``mode=ro``.
"""
from __future__ import annotations

import json
import sqlite3
import os
from pathlib import Path

from viva_wholecell_explorer import lineages as lineages_mod


def workspace_of(p) -> "Path | None":
    """The workspace root (the folder with workspace.yaml) a path lies in."""
    p = Path(p).resolve()
    for d in [p] + list(p.parents):
        if (d / "workspace.yaml").exists():
            return d
    return None


def study_dirs(ws: Path) -> list:
    """Every study folder in ``ws``: those in ``studies/`` (or ``workspace/studies/``), and those inside
    an investigation (``[workspace/]investigations/<inv>/studies/<study>``)."""
    ws = Path(ws)
    bases = [ws / "workspace" / "studies", ws / "studies"]
    for inv in (ws / "workspace" / "investigations", ws / "investigations"):
        if inv.is_dir():
            bases += [d / "studies" for d in sorted(inv.iterdir()) if (d / "studies").is_dir()]
    out = []
    for base in bases:
        if base.is_dir():
            out += [d for d in sorted(base.iterdir()) if d.is_dir() and ((d / "runs.db").exists() or (d / "study.yaml").exists())]
    return out


def _params(v) -> dict:
    """A run's ``params``, which study.yaml keeps as a mapping or as a JSON string."""
    if isinstance(v, str):
        try:
            v = json.loads(v)
        except ValueError:
            return {}
    return v if isinstance(v, dict) else {}


def recorded_locations(entry: dict) -> list:
    """Where a study.yaml run entry records its output, from the fields that name a path, in order:
    ``out_dir``, ``parquet``; ``emitter`` as a path, or its ``path`` / ``distilled`` / ``store``; and in
    ``params``, ``out_dir`` and ``paths`` (a pattern that may name several lineages, with ``{a,b}``
    choices and ``*`` wildcards). Only what a field names: a path written in a note is not read."""
    em = entry.get("emitter")
    params = _params(entry.get("params"))
    cands = [entry.get("out_dir"), entry.get("parquet")]
    cands += [em] if isinstance(em, str) else [em.get(k) for k in ("path", "distilled", "store")] if isinstance(em, dict) else []
    cands += [params.get("out_dir"), params.get("paths")]
    out = []
    for c in cands:
        for v in (c if isinstance(c, list) else [c]):
            if isinstance(v, str) and v.strip() and v.strip().lower() != "none" and v not in out:
                out.append(v)
    return out


def _braces(pattern: str) -> list:
    """``a_{0,1}_{x,y}`` -> the four names it stands for (shell brace choices; nested ones too)."""
    i = pattern.find("{")
    if i < 0:
        return [pattern]
    depth = 0
    for j in range(i, len(pattern)):
        depth += {"{": 1, "}": -1}.get(pattern[j], 0)
        if depth == 0:
            break
    else:
        return [pattern]
    parts, depth, start, body = [], 0, 0, pattern[i + 1:j]
    for k, ch in enumerate(body):
        depth += {"{": 1, "}": -1}.get(ch, 0)
        if ch == "," and depth == 0:
            parts.append(body[start:k])
            start = k + 1
    parts.append(body[start:])
    return [x for part in parts for x in _braces(pattern[:i] + part + pattern[j + 1:])]


def _existing(location: str, bases) -> list:
    """The paths a recorded location names that are on this machine: the folder itself, or each one a
    pattern matches. A file names its folder (``.../distilled.pq``), except a sqlite store, which is
    the file itself."""
    loc = location.split(" (")[0].strip()          # 'path (a note)' as some records write it
    found = []
    for one in _braces(loc):
        c = Path(one)
        for base in ([None] if c.is_absolute() else bases):
            full = c if base is None else Path(base) / c
            hits = sorted(Path(full.anchor).glob(str(full.relative_to(full.anchor)))) if any(
                ch in one for ch in "*?[") else ([full] if full.exists() else [])
            for h in hits:
                # a file names its folder, unless it is the store or the lineage itself
                h = h if h.is_dir() or h.suffix in (".db", ".sqlite", ".sqlite3") \
                    or lineages_mod.is_lineage_file(h) else h.parent
                if h.resolve() not in found:
                    found.append(h.resolve())
            if hits:
                break
    return found


def _yaml_runs(study: Path) -> tuple:
    """(title, {run_id: {variant, seed, note, status}}) from study.yaml; its
    investigation is recorded in _INVESTIGATION."""
    y = study / "study.yaml"
    inv = study.parent.parent.name if study.parent.name == "studies" and study.parent.parent.parent.name == "investigations" else None
    _INVESTIGATION[str(study)] = inv
    if not y.exists():
        return study.name, {}
    try:
        import yaml
        doc = yaml.safe_load(y.read_text(encoding="utf-8")) or {}
    except Exception:            # an unreadable study.yaml: the runs still show, unlabelled
        return study.name, {}
    if doc.get("investigation"):
        _INVESTIGATION[str(study)] = str(doc["investigation"])
    runs = {}
    for r in doc.get("runs") or []:
        rid = r.get("run_id") or r.get("name") if isinstance(r, dict) else None     # both spellings are used
        if rid:
            em = r.get("emitter")
            runs[str(rid)] = dict({k: r.get(k) for k in ("variant", "seed", "note", "status", "generations",
                                                           "cache_dir", "out_dir", "parquet", "start_gen",
                                                           "perturbations")},
                                  note=r.get("note") or r.get("description"),
                                  emitter=em.get("path") if isinstance(em, dict) else em,
                                  locations=recorded_locations(r),
                                  started_at=next((t for t in (_when(r.get(k)) for k in
                                                   ("started_at", "started_at_iso", "meta_started_at")) if t), None))
    return doc.get("title") or doc.get("name") or study.name, runs


def _when(v) -> "float | None":
    """A run's start as study.yaml records it -- epoch seconds, or an ISO date or date-time (often
    quoted: '2026-06-11') -- as epoch seconds; None when it records none or it can't be read."""
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return float(v)
    if isinstance(v, str) and v.strip():
        t = v.strip()
        try:
            return float(t)
        except ValueError:
            pass
        import datetime as _dt
        try:
            return _dt.datetime.fromisoformat(t.replace("Z", "+00:00")).timestamp()
        except ValueError:
            return None
    if hasattr(v, "isoformat"):                       # yaml reads an unquoted date as a date object
        import datetime as _dt
        d = v if isinstance(v, _dt.datetime) else _dt.datetime(v.year, v.month, v.day)
        return d.timestamp()
    return None


def _resolve_out(ws: Path, db: Path, run_id: str, params: dict, emitter: "str | None") -> "Path | None":
    for cand in (params.get("out_dir"), emitter):
        if not cand:
            continue
        c = Path(cand)
        for p in ([c] if c.is_absolute() else [ws / c, db.parent / c]):
            if p.is_dir():
                return p.resolve()
            if p.is_file():                      # emitter_path may name a file (distilled.pq)
                return p.parent.resolve()
    p = ws / "out" / run_id
    return p.resolve() if p.is_dir() else None


def _segment_of(ws: Path, resume: "str | None") -> "Path | None":
    """The folder a run resumed from: out/<prev>/gen_dills/genN.dill -> out/<prev>."""
    if not resume:
        return None
    p = Path(resume)
    p = p if p.is_absolute() else ws / p
    if p.parent.name == "gen_dills":
        return p.parent.parent.resolve()
    return None


_CACHE: dict = {}
_INVESTIGATION: dict = {}          # study folder -> its investigation (study.yaml, or the folder it is in)


def study_runs(ws: Path) -> list:
    """Every run of every study in workspace ``ws`` (memoized per runs.db mtime)."""
    ws = Path(ws).resolve()
    out, epoch = [], _EPOCH[0]
    for sd in study_dirs(ws):
        db = sd / "runs.db"
        key = (str(db), db.stat().st_mtime if db.exists() else 0, (sd / "study.yaml").exists() and (sd / "study.yaml").stat().st_mtime)
        if key in _CACHE:
            out += _CACHE[key]
            continue
        title, named = _yaml_runs(sd)
        rows, unread = [], False
        if db.exists():
            try:
                con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
                try:
                    cols = {r[1] for r in con.execute("PRAGMA table_info(runs_meta)")}
                    # only what this runs.db has: older/minimal ones lack status, emitter_path, ...
                    sel = ["run_id"] + [c for c in ("params_json", "status", "emitter_path", "label", "started_at")
                                        if c in cols]
                    got = con.execute(f"SELECT {', '.join(sel)} FROM runs_meta").fetchall()
                finally:
                    con.close()
            except sqlite3.Error:
                got, sel = [], []
                unread = True              # a runs.db being written can refuse a moment: not cached
            for row in got:
                r = dict(zip(sel, row))
                try:
                    params = json.loads(r.get("params_json") or "{}") or {}
                except ValueError:
                    params = {}
                rid = str(r["run_id"])
                y = named.get(rid, {})
                outp = _resolve_out(ws, db, rid, params, r.get("emitter_path"))
                lins = lineages_at(outp, rid)
                rows.append({
                    "workspace": str(ws), "study": sd.name, "study_title": title, "run_id": rid,
                    "investigation": _INVESTIGATION.get(str(sd)),
                    "variant": y.get("variant") or _variant_from(params), "seed": y.get("seed", params.get("seed")),
                    "note": y.get("note") or r.get("label"), "status": y.get("status") or r.get("status"),
                    "cache_dir": params.get("cache_dir"), "start_gen": params.get("start_gen"),
                    "generations": params.get("generations") or y.get("generations"),
                    "perturbations": params.get("perturbations") or {},
                    "out": str(outp) if outp else None, "lineages": lins,
                    # where the run said its output went, whether or not it is here
                    "recorded_at": params.get("out_dir") or r.get("emitter_path"),
                    "resumes": str(_segment_of(ws, params.get("resume_dill"))) if params.get("resume_dill") else None,
                    "started_at": r.get("started_at") or y.get("started_at"),
                })
        # runs the study.yaml records that no runs.db has: a clean clone has no runs.db (it is not
        # committed), so these are the study's runs there -- listed, and opened if their output is here
        seen = {r["run_id"] for r in rows}
        for rid, y in named.items():
            if rid in seen:
                continue
            outp, lins = None, []
            for loc in y.get("locations") or []:
                here = _existing(loc, (ws, sd))
                if not here:
                    continue
                outp = outp or here[0]
                for h in here:                     # a pattern may name several lineages
                    lins += [x for x in lineages_at(h, rid) if x not in lins]
                if lins:
                    break
            if not lins:
                # as for a run the workbench lists (workspace_runs): its own folder under out/
                own = ws / "out" / rid
                got = lineages_at(own, rid) if own.is_dir() else []
                if got:
                    outp, lins = own.resolve(), got
            rows.append({
                "workspace": str(ws), "study": sd.name, "study_title": title, "run_id": rid,
                "investigation": _INVESTIGATION.get(str(sd)), "variant": y.get("variant"), "seed": y.get("seed"),
                "note": y.get("note"), "status": y.get("status"), "cache_dir": y.get("cache_dir"),
                "start_gen": y.get("start_gen"), "generations": y.get("generations"),
                "perturbations": y.get("perturbations") or {}, "out": str(outp) if outp else None,
                "lineages": lins, "resumes": None, "started_at": y.get("started_at"), "source": "study.yaml",
                # where the study says its output went (so it reads "not on this machine", not "none")
                "store_path": next((v for v in y.get("locations") or [] if is_location(v)),
                                   next((v for v in (y.get("out_dir"), y.get("parquet"), y.get("emitter"))
                                         if isinstance(v, str) and v and v.lower() != "none"), None))})
        if _EPOCH[0] == epoch and not unread:
            _CACHE[key] = rows
        out += rows
    return out


def _study_investigation(ws: Path, study: "str | None") -> "str | None":
    if not study:
        return None
    for sd in study_dirs(ws):
        if sd.name == study:
            if str(sd) not in _INVESTIGATION:
                _yaml_runs(sd)
            return _INVESTIGATION.get(str(sd))
    return None


def _variant_from(params: dict) -> "str | None":
    """No variant named in study.yaml: describe the run by what it perturbed."""
    p = params.get("perturbations") or {}
    return ", ".join(f"{k}={v}" for k, v in sorted(p.items())) if p else None


def _sim_rows(ws: Path) -> list:
    """The workbench's own list of every simulation in ``ws``
    (vivarium_workbench.lib.simulations_index.list_simulations -- read-only):
    Composite Explorer runs, every study's runs.db (both layouts, and studies
    inside investigations), the workspace run log .pbg/runs.jsonl, and parquet /
    zarr stores. [] when the workbench is not installed."""
    try:
        from vivarium_workbench.lib import simulations_index as si
    except Exception:            # the workbench is not installed here: study runs.db only
        return []
    # no warnings.catch_warnings() here: it changes the warning filters of the whole process, and
    # this runs in a background thread, so it swallowed other threads' warnings while it ran. The
    # Explorer silences the workbench's warnings once, at start-up (server._quiet_warnings).
    try:
        return si.list_simulations(Path(ws))
    except Exception:            # a broken workspace record: what runs.db has still shows
        return []


def _locate(ws: Path, p) -> "Path | None":
    if not p:
        return None
    c = Path(str(p).split(" (")[0])          # 'path (a note)' as some records write it
    for q in ([c] if c.is_absolute() else [ws / c]):
        if q.is_dir():
            return q.resolve()
        if q.is_file():                       # a sqlite store or a single-file lineage is the file itself;
            keep = q.suffix in (".db", ".sqlite", ".sqlite3") or lineages_mod.is_lineage_file(q)
            return q.resolve() if keep else q.parent.resolve()     # anything else, its folder
    return None


# Reads another emitter's output (an xarray/zarr store, a sqlite database) as parquet lineages:
# set by the server (stores.readable_lineages with the model's listener fields and species order);
# None leaves such output "on disk, not readable here".
STORE_READER = None


def lineages_at(outp, run_id: "str | None" = None) -> list:
    """The lineages a run's output holds, whatever emitter wrote it: a parquet
    lineage itself, the lineages in a folder, or (through STORE_READER) a zarr
    store or sqlite database, converted once."""
    if outp is None:
        return []
    outp = Path(outp)
    if outp.is_dir():
        if lineages_mod.lineage_meta(outp) is not None:
            return [str(outp)]
        got = [x["path"] for x in lineages_mod.container_lineages(outp)]
        # single-file lineages beside them (one parquet file per lineage), each read through a folder
        # of the Explorer's own (stores.convert_lineage_file)
        files = lineages_mod.lineage_files_in(outp) if STORE_READER is not None else []
        for f in files:
            try:
                got += [str(p) for p in STORE_READER(f, None) if str(p) not in got]
            except Exception:               # noqa: BLE001 -- that file stays unread; the others still open
                import traceback
                traceback.print_exc()
        if got or files:
            return got
    if STORE_READER is None:
        return []
    try:
        if outp.is_file():
            return [str(p) for p in STORE_READER(outp, run_id)]
        found = []
        for f in [*outp.glob("*.zarr"), *outp.glob("*/*.zarr")] or ([outp] if outp.suffix == ".zarr" else []):
            found += STORE_READER(f, None)
        from viva_wholecell_explorer.stores import is_emitter_db
        dbs = [f for pat in ("*.db", "*/*.db", "*.sqlite", "*/*.sqlite", "*.sqlite3", "*/*.sqlite3")
               for f in outp.glob(pat) if is_emitter_db(f)]                  # any name: by its tables
        for f in dbs:
            found += STORE_READER(f, run_id if run_id and run_id in _sqlite_ids(f) else None)
        return [str(p) for p in found]
    except Exception:                       # noqa: BLE001 -- an unreadable store stays "not readable here"
        import traceback
        traceback.print_exc()
        return []


def holds_output(folder, depth: int = 6) -> bool:
    """Whether any emitter wrote into ``folder``: a parquet history file, a zarr store or a sqlite
    emitter database, up to ``depth`` folders down. A run that stopped before its first write,
    or ran with an emitter that keeps nothing on disk (null, RAM), leaves at most its saved
    states (``gen_dills``) and logs: "nothing recorded", not "not readable"."""
    from viva_wholecell_explorer.stores import is_emitter_db
    root = Path(folder)
    if root.is_file():
        return root.suffix in (".pq", ".parquet") or is_emitter_db(root)
    if not root.is_dir():
        return False
    base = len(root.parts)
    for d, dirs, files in os.walk(root):
        # a parquet run's configuration/ and success/ trees are its settings and a done-marker,
        # written before (and after) any tick: they are not recorded data
        dirs[:] = [x for x in dirs if x not in ("configuration", "success")]
        if any(x.endswith(".zarr") for x in dirs):
            return True
        if any(f.endswith((".pq", ".parquet")) or (f.endswith((".db", ".sqlite", ".sqlite3")) and is_emitter_db(Path(d) / f))
               for f in files):
            return True
        if len(Path(d).parts) - base >= depth:
            dirs[:] = []
    return False


def _sqlite_ids(db) -> set:
    from viva_wholecell_explorer.stores import sqlite_simulations
    return set(sqlite_simulations(db))


_REG: dict = {}
_BUSY: set = set()
# another emitter's store (zarr, sqlite) being converted, or why it could not be: path -> state
STORE_STATUS: dict = {}


_EPOCH = [0]      # bumped by forget(): a list read before it must not be cached after it


def forget() -> None:
    """Drop the cached run lists, so they are read again (a store just converted). A list
    still being read when this is called is not cached: it was read before the change."""
    _EPOCH[0] += 1
    _REG.clear()
    _CACHE.clear()


_STORE_SUFFIXES = (".db", ".sqlite", ".sqlite3", ".zarr", ".parquet", ".pq")


def is_location(value) -> bool:
    """Whether a recorded store value says WHERE a run's output went (a path, a store file, a
    remote uri), not only which KIND of emitter wrote it: study.yaml runs often carry
    ``emitter: parquet`` or ``emitter: sqlite`` and nothing else. Such a run has output
    somewhere but no recorded location ("no location recorded"), which is not the same as
    output recorded at a path that is not on this machine ("not on this machine")."""
    if not isinstance(value, str) or not value.strip():
        return False
    v = value.strip().split(" (")[0]          # 'path (a note)' as some records write it
    return "/" in v or "\\" in v or "://" in v or v.lower().endswith(_STORE_SUFFIXES)


def store_state(path) -> "str | None":
    """The conversion state of a run's output (a store, or a folder holding stores)."""
    if not path:
        return None
    p = str(Path(path).resolve())
    for k, v in STORE_STATUS.items():
        if k == p or k.startswith(p.rstrip("/") + "/"):
            return v
    return None
_LOCK = __import__("threading").Lock()


def _reg_key(ws: Path):
    log = ws / ".pbg" / "runs.jsonl"
    files = [d / n for d in study_dirs(ws) for n in ("runs.db", "study.yaml") if (d / n).exists()]
    return (str(ws), log.stat().st_mtime if log.exists() else 0, tuple((str(f), f.stat().st_mtime) for f in files))


def cached(ws: Path) -> "list | None":
    """The workspace's runs if already read (and unchanged since), else None."""
    return _REG.get(_reg_key(Path(ws).resolve()))


def warm(workspaces):
    """Read the workspaces' runs in the background (the workbench's listing parses
    every study.yaml once per run: ~30 s for a workspace of 300 runs)."""
    import threading
    for ws in dict.fromkeys(Path(w).resolve() for w in workspaces if w):
        with _LOCK:
            if str(ws) in _BUSY or cached(ws) is not None:
                continue
            _BUSY.add(str(ws))

        def go(ws=ws):
            try:
                workspace_runs(ws)
            finally:
                _BUSY.discard(str(ws))
        threading.Thread(target=go, daemon=True).start()


def busy() -> list:
    return sorted(_BUSY)


def workspace_runs(ws: Path) -> list:
    """Every run the workbench lists for ``ws``, each with where its data is and
    whether the Explorer can open it. Rows: the study-runs fields plus
    ``data`` -- "opens" | "on disk, not readable here" | "nothing recorded" | "not on this machine"
    | "no output recorded" -- and ``store_path`` / ``emitter`` as recorded."""
    ws = Path(ws).resolve()
    key = _reg_key(ws)
    if key in _REG:
        return _REG[key]
    epoch = _EPOCH[0]
    by_id: dict = {}
    for r in study_runs(ws):
        by_id.setdefault(r["run_id"], []).append(r)

    def detail_of(rid, study=None):
        """A run's entry in the studies. One id can be in two studies (a later study reusing a run):
        the entry of the study the workbench names, else the one whose output is here, else the first."""
        got = by_id.get(rid) or []
        return next((r for r in got if study and r.get("study") == study), None) \
            or next((r for r in got if r.get("lineages")), None) or (got[0] if got else None)
    used = set()                                 # (study, run id) of the entries listed
    out, seen = [], set()
    for sim in _sim_rows(ws):
        rid = str(sim.get("run_id"))
        cfg = sim.get("config") or {}
        studies = [x.get("name") if isinstance(x, dict) else x for x in (sim.get("studies") or [])]
        study = sim.get("study_slug") or (studies[0] if studies else None)
        if rid in seen or (study, rid) in used:
            continue
        seen.add(rid)
        d = detail_of(rid, study)
        if d is None and study and rid.startswith(study + ":"):
            # one run under two ids: a study with no runs.db lists its runs in study.yaml by name,
            # and the workbench ids each "<study>:<name>" (simulations_index._study_run_uid). Keep the
            # workbench's id (its run buttons use it) and the study's details, and find the output
            # as for any run the workbench reports
            y = detail_of(rid[len(study) + 1:], study)
            if y is not None and y.get("study") == study:
                used.add((study, y["run_id"]))
                d = dict(y, run_id=rid)
                if not d.get("lineages"):
                    outp = _locate(ws, sim.get("store_path")) or _locate(ws, cfg.get("out_dir")) \
                        or _locate(ws, f"out/{rid.split(':')[-1]}")
                    if outp:
                        d.update(out=str(outp), lineages=lineages_at(outp, rid))
                d["generations"] = d.get("generations") or cfg.get("generations") or cfg.get("n_generations")
                d["status"] = d.get("status") or sim.get("status")
                d["started_at"] = d.get("started_at") or sim.get("started_at")
        if d is None:
            outp = _locate(ws, sim.get("store_path")) or _locate(ws, cfg.get("out_dir")) \
                or _locate(ws, f"out/{rid.split(':')[-1]}")
            lins = lineages_at(outp, rid)
            pert = cfg.get("perturbations") or {}
            d = {"workspace": str(ws), "study": study or "(no study)", "study_title": study or "(no study)",
                 "run_id": rid, "variant": _variant_from({"perturbations": pert}) or cfg.get("condition") or cfg.get("media"),
                 "seed": cfg.get("seed"), "note": sim.get("label") if sim.get("label") != rid else None,
                 "status": sim.get("status"), "cache_dir": cfg.get("cache_dir"), "start_gen": cfg.get("start_gen"),
                 "generations": cfg.get("generations") or cfg.get("n_generations"), "perturbations": pert,
                 "out": str(outp) if outp else None, "lineages": lins, "resumes": None,
                 # where the run said its output went, whether or not it is here
                 "recorded_at": cfg.get("out_dir") if is_location(cfg.get("out_dir")) else None,
                 "started_at": sim.get("started_at")}
        else:
            used.add((d.get("study"), rid))
            d = dict(d)
            if not d.get("study") or d["study"] == "(no study)":
                d["study"] = study or d["study"]
        d["investigation"] = sim.get("investigation_slug") or d.get("investigation") or _study_investigation(ws, d.get("study"))
        d["emitter"] = sim.get("emitter")
        d["store_path"] = sim.get("store_path")
        d["source"] = sim.get("source")
        d["config"] = {k: v for k, v in cfg.items() if not isinstance(v, (dict, list)) or k in ("conditions",)}
        out.append(d)
    for rid, rows in by_id.items():              # in a runs.db (or study.yaml) the workbench's list did not report
        for d in rows:
            if rid in seen or (d.get("study"), rid) in used:
                continue
            used.add((d.get("study"), rid))
            out.append(dict(d, emitter=None, store_path=d.get("store_path"), source=d.get("source") or "runs.db",
                            config={}))
            break                                # one listing per run id, as the workbench lists it
    for d in out:
        st = None if d.get("lineages") else store_state(d.get("out"))
        if st and not st.startswith("failed"):
            d["data"] = st                                   # "converting" / "still being written"
            continue
        if st:
            d["data_reason"] = st                            # why it could not be read
        d["data"] = ("opens" if d.get("lineages") else
                     ("on disk, not readable here" if holds_output(d["out"]) else "nothing recorded") if d.get("out") else
                     "not on this machine" if (is_location(d.get("store_path")) or is_location(d.get("recorded_at"))) else
                     "no output recorded" if (d.get("emitter") in ("none", None) and not d.get("store_path")) else
                     "no location recorded")
    # not kept if a store was converted meanwhile (read again next time), or if one is still being
    # written: nothing marks the moment it settles, so it is looked at again on the next read
    if _EPOCH[0] == epoch and not any(d.get("data") == "still being written" for d in out):
        _REG[key] = out
    return out


def registry(workspaces) -> list:
    out = []
    for ws in dict.fromkeys(Path(w).resolve() for w in workspaces if w):
        out += workspace_runs(ws)
    return out


def chains(runs: list) -> dict:
    """run output folder -> its lineage as a chain of segment folders: every
    ancestor it resumed from (back to the first), itself, then the segments that
    continue it while there is only one. Runs often branch from a shared settled
    ancestor, so this is a path through a tree, one per run."""
    by_out = {r["out"]: r for r in runs if r.get("out")}
    child: dict = {}
    for r in runs:
        if r.get("resumes") and r.get("out"):
            child.setdefault(r["resumes"], []).append(r["out"])
    out = {}
    for o in by_out:
        back, cur = [o], o
        while by_out.get(cur, {}).get("resumes") in by_out and by_out[cur]["resumes"] not in back:
            cur = by_out[cur]["resumes"]
            back.append(cur)
        chain, cur = list(reversed(back)), o
        while len(child.get(cur, [])) == 1 and child[cur][0] not in chain:
            cur = child[cur][0]
            chain.append(cur)
        if len(chain) > 1:
            out[o] = chain
    return out


def run_for(lineage, runs: list) -> "dict | None":
    """The workbench run a lineage folder belongs to (its lineages may be listed relative to
    the Explorer's folder: a store converted under its index folder)."""
    p = str(Path(lineage).resolve())

    def mine(r):
        if p == r.get("out"):
            return True
        return any(p == str(Path(x["path"] if isinstance(x, dict) else x).resolve()) for x in r.get("lineages") or [])
    return next((r for r in runs if mine(r)), None)


def _variant_key(r: dict):
    """What makes two runs the same experiment but for the seed: study, variant
    (as named, else what was perturbed), the model build (cache) and where the
    run starts."""
    v = r.get("variant") or json.dumps(r.get("perturbations") or {}, sort_keys=True)
    return (r.get("study"), v, r.get("start_gen"), Path(r["cache_dir"]).name if r.get("cache_dir") else None)


# what makes two runner lineages the same setup: everything in their run_config but the seed (and
# the names and paths derived from it). Each must be recorded; a lineage missing one is not grouped.
_SETUP_KEYS = ("cache_fingerprint", "perturbations", "start_gen", "generations", "max_min", "resume_dill")


def _runner_setup(d: Path):
    """(setup, seed) of a runner lineage from its ``*_summary.json``, or None if it does not say."""
    summ = next(Path(d).glob("*_summary.json"), None)
    if summ is None:
        return None
    try:
        cfg = json.loads(summ.read_text(encoding="utf-8")).get("run_config") or {}
    except (OSError, ValueError):
        return None
    code = ((cfg.get("run_identity") or {}).get("code") or {})
    if cfg.get("seed") is None or not code.get("commit") or code.get("dirty") is None \
            or any(k not in cfg for k in _SETUP_KEYS) or not cfg.get("cache_fingerprint"):
        return None
    setup = json.dumps([cfg[k] for k in _SETUP_KEYS] + [code.get("commit"), code.get("dirty"), code.get("diff_sha256")], sort_keys=True)
    return setup, cfg["seed"]


def seed_set(lineage, runs: list) -> dict:
    """The seeds of the variant a lineage belongs to, one lineage per seed (this
    one for its own seed). Workflow output: the ``lineage_seed=*`` folders beside
    it. Workbench runs: the runs of the same study and variant that start at the
    same generation. A runner lineage, too: the lineages beside it that ran the
    identical setup (``_SETUP_KEYS``, code commit) with another seed (a study may
    list only some of its seeds).
    ``{"variant", "study", "seeds": [{seed, path, label}]}``."""
    d = Path(lineage).resolve()
    me = lineages_mod.lineage_meta(d)
    if me is None:
        return {"variant": None, "study": None, "seeds": []}
    own = {"seed": me.get("seed"), "path": str(d), "label": me["label"]}
    by_seed: dict = {}
    variant = study = None
    if me["layout"] == "workflow":
        variant = f"variant {me['variant']}"
        for x in sorted(d.parent.glob("lineage_seed=*")):
            m = lineages_mod.lineage_meta(x)
            if m is not None and m["kept"] != "saved states only":
                by_seed.setdefault(m["seed"], {"seed": m["seed"], "path": str(x.resolve()), "label": m["label"]})
    r = run_for(d, runs)
    if r is not None:
        variant, study, key = r.get("variant") or variant, r.get("study"), _variant_key(r)
        for x in runs:
            if _variant_key(x) != key or x.get("seed") is None:
                continue
            for p in x.get("lineages") or []:
                m = lineages_mod.lineage_meta(p)
                if m is None or m["kept"] == "saved states only":
                    continue
                # one lineage per seed: a workflow run holds every seed, a runner run one
                s = m["seed"] if m["layout"] == "workflow" else x.get("seed")
                by_seed.setdefault(s, {"seed": s, "path": str(Path(p).resolve()), "label": x.get("run_id") or m["label"]})
    if me["layout"] != "workflow":
        mine = _runner_setup(d)
        if mine is not None:
            for x in sorted(d.parent.iterdir()):
                if x == d or not x.is_dir():
                    continue
                o = _runner_setup(x)
                if o is None or o[0] != mine[0] or o[1] == mine[1]:
                    continue
                m = lineages_mod.lineage_meta(x)
                if m is not None and m["kept"] != "saved states only":
                    by_seed.setdefault(o[1], {"seed": o[1], "path": str(x.resolve()), "label": m["label"]})
    by_seed[own["seed"]] = own                  # its own seed is always this lineage
    def _k(x):
        return (0, int(x)) if str(x).lstrip("-").isdigit() else (1, str(x))
    return {"variant": variant, "study": study, "seeds": [by_seed[k] for k in sorted(by_seed, key=_k)]}
