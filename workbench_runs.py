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
from pathlib import Path

from v2ecoli.browser import lineages as lineages_mod


def workspace_of(p) -> "Path | None":
    """The workspace root (the folder with workspace.yaml) a path lies in."""
    p = Path(p).resolve()
    for d in [p] + list(p.parents):
        if (d / "workspace.yaml").exists():
            return d
    return None


def study_dirs(ws: Path) -> list:
    out = []
    for base in (ws / "workspace" / "studies", ws / "studies"):
        if base.is_dir():
            out += [d for d in sorted(base.iterdir()) if d.is_dir() and ((d / "runs.db").exists() or (d / "study.yaml").exists())]
    return out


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
        doc = yaml.safe_load(y.read_text()) or {}
    except Exception:            # an unreadable study.yaml: the runs still show, unlabelled
        return study.name, {}
    if doc.get("investigation"):
        _INVESTIGATION[str(study)] = str(doc["investigation"])
    runs = {}
    for r in doc.get("runs") or []:
        if isinstance(r, dict) and r.get("run_id"):
            runs[str(r["run_id"])] = {k: r.get(k) for k in ("variant", "seed", "note", "status", "generations")}
    return doc.get("title") or doc.get("name") or study.name, runs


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
    out = []
    for sd in study_dirs(ws):
        db = sd / "runs.db"
        key = (str(db), db.stat().st_mtime if db.exists() else 0, (sd / "study.yaml").exists() and (sd / "study.yaml").stat().st_mtime)
        if key in _CACHE:
            out += _CACHE[key]
            continue
        title, named = _yaml_runs(sd)
        rows = []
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
            for row in got:
                r = dict(zip(sel, row))
                try:
                    params = json.loads(r.get("params_json") or "{}") or {}
                except ValueError:
                    params = {}
                rid = str(r["run_id"])
                y = named.get(rid, {})
                outp = _resolve_out(ws, db, rid, params, r.get("emitter_path"))
                lins = []
                if outp is not None:
                    lins = [str(outp)] if lineages_mod.lineage_meta(outp) is not None else \
                        [x["path"] for x in lineages_mod.container_lineages(outp)]
                rows.append({
                    "workspace": str(ws), "study": sd.name, "study_title": title, "run_id": rid,
                    "investigation": _INVESTIGATION.get(str(sd)),
                    "variant": y.get("variant") or _variant_from(params), "seed": y.get("seed", params.get("seed")),
                    "note": y.get("note") or r.get("label"), "status": y.get("status") or r.get("status"),
                    "cache_dir": params.get("cache_dir"), "start_gen": params.get("start_gen"),
                    "generations": params.get("generations") or y.get("generations"),
                    "perturbations": params.get("perturbations") or {},
                    "out": str(outp) if outp else None, "lineages": lins,
                    "resumes": str(_segment_of(ws, params.get("resume_dill"))) if params.get("resume_dill") else None,
                    "started_at": r.get("started_at"),
                })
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
    import warnings
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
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
        if q.is_file():
            return q.parent.resolve()
    return None


_REG: dict = {}
_BUSY: set = set()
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
    ``data`` -- "opens" | "on disk, not readable here" | "not on this machine"
    | "no output recorded" -- and ``store_path`` / ``emitter`` as recorded."""
    ws = Path(ws).resolve()
    key = _reg_key(ws)
    if key in _REG:
        return _REG[key]
    detail = {r["run_id"]: r for r in study_runs(ws)}
    out, seen = [], set()
    for sim in _sim_rows(ws):
        rid = str(sim.get("run_id"))
        if rid in seen:
            continue
        seen.add(rid)
        cfg = sim.get("config") or {}
        studies = [x.get("name") if isinstance(x, dict) else x for x in (sim.get("studies") or [])]
        study = sim.get("study_slug") or (studies[0] if studies else None)
        d = detail.get(rid)
        if d is None:
            outp = _locate(ws, sim.get("store_path")) or _locate(ws, cfg.get("out_dir")) \
                or _locate(ws, f"out/{rid.split(':')[-1]}")
            lins = []
            if outp is not None:
                lins = [str(outp)] if lineages_mod.lineage_meta(outp) is not None else \
                    [x["path"] for x in lineages_mod.container_lineages(outp)]
            pert = cfg.get("perturbations") or {}
            d = {"workspace": str(ws), "study": study or "(no study)", "study_title": study or "(no study)",
                 "run_id": rid, "variant": _variant_from({"perturbations": pert}) or cfg.get("condition") or cfg.get("media"),
                 "seed": cfg.get("seed"), "note": sim.get("label") if sim.get("label") != rid else None,
                 "status": sim.get("status"), "cache_dir": cfg.get("cache_dir"), "start_gen": cfg.get("start_gen"),
                 "generations": cfg.get("generations") or cfg.get("n_generations"), "perturbations": pert,
                 "out": str(outp) if outp else None, "lineages": lins, "resumes": None,
                 "started_at": sim.get("started_at")}
        else:
            d = dict(d)
            if not d.get("study") or d["study"] == "(no study)":
                d["study"] = study or d["study"]
        d["investigation"] = sim.get("investigation_slug") or d.get("investigation") or _study_investigation(ws, d.get("study"))
        d["emitter"] = sim.get("emitter")
        d["store_path"] = sim.get("store_path")
        d["source"] = sim.get("source")
        d["config"] = {k: v for k, v in cfg.items() if not isinstance(v, (dict, list)) or k in ("conditions",)}
        out.append(d)
    for rid, d in detail.items():                # in a runs.db the workbench's list did not report
        if rid not in seen:
            out.append(dict(d, emitter=None, store_path=None, source="runs.db", config={}))
    for d in out:
        d["data"] = ("opens" if d.get("lineages") else
                     "on disk, not readable here" if d.get("out") else
                     "no output recorded" if (d.get("emitter") in ("none", None) and not d.get("store_path")) else
                     "not on this machine")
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
    """The workbench run a lineage folder belongs to."""
    p = str(Path(lineage).resolve())
    return next((r for r in runs if p == r.get("out") or p in r.get("lineages", [])), None)


def _variant_key(r: dict):
    """What makes two runs the same experiment but for the seed: study, variant
    (as named, else what was perturbed), the model build (cache) and where the
    run starts."""
    v = r.get("variant") or json.dumps(r.get("perturbations") or {}, sort_keys=True)
    return (r.get("study"), v, r.get("start_gen"), Path(r["cache_dir"]).name if r.get("cache_dir") else None)


def seed_set(lineage, runs: list) -> dict:
    """The seeds of the variant a lineage belongs to, one lineage per seed (this
    one for its own seed). Workflow output: the ``lineage_seed=*`` folders beside
    it. Workbench runs: the runs of the same study and variant that start at the
    same generation. ``{"variant", "study", "seeds": [{seed, path, label}]}``."""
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
    by_seed[own["seed"]] = own                  # its own seed is always this lineage
    def _k(x):
        return (0, int(x)) if str(x).lstrip("-").isdigit() else (1, str(x))
    return {"variant": variant, "study": study, "seeds": [by_seed[k] for k in sorted(by_seed, key=_k)]}
