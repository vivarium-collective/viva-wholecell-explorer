"""The Explorer's comparison routes: groups of runs compared (comparisons.py) served over HTTP.

GET  /api/comparisons                          saved comparisons, the groups the runs already form, the runs
GET  /api/comparison?name=                     a saved comparison's results
GET  /api/comparison.csv?name=                 its results as CSV, the methods line first
GET  /api/comparison-molecule?name=&species=   one molecule: every sample's value by group, each contrast
POST /api/comparison        {spec, save}       results of a comparison (kept when ``save``)
POST /api/comparison-delete {name}             a saved comparison removed

The POSTs are taken only from the Explorer's own page on this machine (``chat.allowed``).
"""
from __future__ import annotations

import json
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from viva_wholecell_explorer import comparisons as cmp_mod
from viva_wholecell_explorer import lineages as lineages_mod
from viva_wholecell_explorer import samples as samples_mod

FOLDER: "Path | None" = None        # main() sets it: <workspace>/.explorer/comparisons, else <index-dir>/comparisons
_VALUES: dict = {}                  # (sample key, settings, when it last changed) -> its values
_RESULTS: dict = {}                 # (spec, its samples' stamps) -> results
_LOCK = threading.Lock()


def store() -> cmp_mod.Store:
    return cmp_mod.Store(FOLDER or Path(".explorer") / "comparisons")


def _stamp(x: dict) -> float:
    """When a sample last changed: its newest generation folder or file (a lineage still growing is read again)."""
    if x.get("lineage"):
        p = Path(x["lineage"])
        times = [q.stat().st_mtime for q in p.rglob("*.pq")] if p.is_dir() else []
        return max(times or [0.0])
    return 0.0


def _volume(h, lineage) -> "tuple | None":
    """(column, unit) of the volume the lineage's model declares (its whole-cell spec), or None."""
    from viva_wholecell_explorer_builders import whole_cell
    family = None
    meta = lineages_mod.lineage_meta(lineage) or {}
    cache = meta.get("cache_dir")
    if cache and Path(cache).is_absolute() and h.models is not None:
        key = h.models.key_of(Path(cache).resolve())
        if key not in (None, "this"):
            family = getattr(h.models.compared[key], "family", None)
    if family is None:
        family = h._family()
    return samples_mod.volume_column(whole_cell(family)) if family else None


def _reader(h, settings: dict):
    key_s = json.dumps(settings, sort_keys=True)

    def read(x: dict) -> dict:
        k = (cmp_mod.sample_key(x), key_s, _stamp(x))
        with _LOCK:
            got = _VALUES.get(k)
        if got is None:
            if x.get("lineage"):
                if lineages_mod.lineage_meta(x["lineage"]) is None:
                    raise samples_mod.NotRecorded("no lineage there (moved or deleted?)")
                got = samples_mod.lineage_values(x["lineage"], settings, _volume(h, x["lineage"]))
            else:
                run = h._run({"run": x["run"]})
                if run is None:
                    raise samples_mod.NotRecorded("no run of that name")
                got = samples_mod.run_values(run, settings)
            with _LOCK:
                _VALUES[k] = got
        return got
    return read


def results(h, spec: dict) -> dict:
    spec = cmp_mod.normalize(spec)
    every = [x for g in spec["groups"] for x in g["samples"]]
    key = (json.dumps(spec, sort_keys=True), tuple(_stamp(x) for x in every))
    with _LOCK:
        hit = _RESULTS.get(key)
    if hit is not None:
        return hit
    read = _reader(h, spec["value"])
    # every sample read at once: a long full history takes seconds each
    got: dict = {}

    def one(x):
        try:
            got[cmp_mod.sample_key(x)] = read(x)
        except Exception:                    # noqa: BLE001 -- said in the results, read again below
            pass
    with ThreadPoolExecutor(max_workers=min(8, len(every))) as pool:
        list(pool.map(one, every))
    res = cmp_mod.compute(spec, read)
    with _LOCK:
        _RESULTS[key] = res
    return res


def _names(h, res: dict) -> dict:
    """species -> {entity id, name} for the molecules the index knows (the page links them)."""
    from viva_wholecell_explorer.behaviour import entity_of_species
    out = {}
    for s in res["molecules"]:
        e = entity_of_species(s)
        ent = (h.index.entries.get(e) if h.index is not None else None) or {}
        nm = ent.get("name") or ent.get("common_name")
        out[s] = {"id": e, **({"name": nm} if nm and nm != e else {}),
                  **({"gene": ent["gene"]["symbol"]} if (ent.get("gene") or {}).get("symbol") else {})}
    return out


def get(h, path: str, qs: dict):
    from viva_wholecell_explorer import server as server_mod
    try:
        if path == "/api/comparisons":
            lins = server_mod.discover_lineages(server_mod.LINEAGE_ROOTS, h.runs)
            reg = server_mod.run_registry(wait=False)
            groups = cmp_mod.auto_groups(lins, lambda p: server_mod.wb_runs.seed_set(p, reg),
                                          lambda p: (lineages_mod.lineage_meta(p) or {}).get("kept"))
            return h._json({"saved": store().list(), "candidates": groups, "presets": cmp_mod.PRESETS,
                            "folder": str(store().folder), "runs": sorted(r.name for r in h.runs.values()),
                            "value": {"at": list(samples_mod.AT), "per": list(samples_mod.PER)}})
        name = qs.get("name", "")
        spec = store().get(name)
        res = results(h, spec)
        if path == "/api/comparison":
            return h._json(dict(res, names=_names(h, res), slug=cmp_mod.slug(name)))
        if path == "/api/comparison.csv":
            body = cmp_mod.to_csv(res).encode()
            h.send_response(200)
            h.send_header("Content-Type", "text/csv; charset=utf-8")
            h.send_header("Content-Disposition", f'attachment; filename="comparison-{cmp_mod.slug(name)}.csv"')
            h.send_header("Content-Length", str(len(body)))
            h.end_headers()
            h.wfile.write(body)
            return None
        if path == "/api/comparison-molecule":
            read = _reader(h, res["spec"]["value"])
            values = {}
            for g in res["spec"]["groups"]:
                for x in g["samples"]:
                    try:
                        values[cmp_mod.sample_key(x)] = read(x)
                    except Exception:        # noqa: BLE001 -- listed as not read in the results already
                        pass
            return h._json(cmp_mod.molecule(res, values, qs.get("species", "")))
    except FileNotFoundError:
        return h._json({"error": f"no saved comparison {qs.get('name', '')!r}"}, 404)
    except KeyError:
        return h._json({"error": f"{qs.get('species', '')!r} is not in this comparison"}, 404)
    except ValueError as e:
        return h._json({"error": str(e)}, 400)
    return h._json({"error": "not found"}, 404)


def post(h, path: str, body: dict):
    from viva_wholecell_explorer import chat
    if not chat.allowed(h):
        return h._json({"error": "only the Explorer's own page may do this"}, 403)
    try:
        if path == "/api/comparison":
            spec = cmp_mod.normalize(body.get("spec") or {})
            saved = None
            if body.get("save"):
                saved = store().save(spec)["slug"]
            res = results(h, spec)
            return h._json(dict(res, names=_names(h, res), slug=saved))
        if path == "/api/comparison-delete":
            return h._json({"deleted": store().delete(str(body.get("name") or ""))})
    except ValueError as e:
        return h._json({"error": str(e)}, 400)
    return h._json({"error": "not found"}, 404)
