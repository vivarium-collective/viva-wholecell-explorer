"""The Explorer's comparison routes: variants compared (comparisons.py) served over HTTP.

GET  /api/comparisons                          saved comparisons, the variants the runs already form, the runs
GET  /api/comparison?name=                     a saved comparison's results
GET  /api/comparison.csv?name=                 its results as CSV, the methods line first
GET  /api/comparison-contributions?name=&species=   what each process contributed to its differences (contributions.py)
     ?name=&summary=1                          what contributed most to each difference, counted
     ...&contrast=&process=                    the level below one of them (contribution_steps.py)
GET  /api/contributions?run=&cmp=&id=          the same for the two sides of Compare with
GET  /api/comparison-molecule?name=&species=   one molecule: every sample's value by variant, each contrast
POST /api/comparison        {spec, save}       results of a comparison (kept when ``save``)
POST /api/comparison-delete {name}             a saved comparison removed

The POSTs are taken as every POST is (server.do_POST: this computer only, and from a browser only the
Explorer's own page), so they also work inside the workbench, whose forwarder drops the page's Origin.
"""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from viva_wholecell_explorer import comparisons as cmp_mod
from viva_wholecell_explorer import lineages as lineages_mod
from viva_wholecell_explorer import samples as samples_mod
from viva_wholecell_explorer import contribution_steps as steps_mod
from viva_wholecell_explorer import contributions as contrib_mod
from viva_wholecell_explorer import run_view
from viva_wholecell_explorer import totals as totals_mod
from viva_wholecell_explorer import versions as versions_mod
from viva_wholecell_explorer.endings import is_cut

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
    from viva_wholecell_explorer import units
    family, repo = None, None
    meta = lineages_mod.lineage_meta(lineage) or {}
    cache = meta.get("cache_dir")
    if cache and Path(cache).is_absolute() and h.models is not None:
        key = h.models.key_of(Path(cache).resolve())
        if key not in (None, "this"):
            family, repo = getattr(h.models.compared[key], "family", None), units.repo_of(h.models.compared[key])
    if family is None:
        family, repo = h._family(), units.repo_of(getattr(h, "model", None))
    return samples_mod.volume_column(units.whole_cell(family, repo)) if family else None


def _run_decl(h, run) -> "tuple | None":
    """(column, unit) of the volume a run's model declares, or None."""
    from viva_wholecell_explorer import units
    model = h.models.for_run(run) if h.models is not None else None
    family = getattr(model, "family", None)
    if not family:
        family, model = h._family(), getattr(h, "model", None)
    return samples_mod.volume_column(units.whole_cell(family, units.repo_of(model))) if family else None


_HAS_VOLUME: dict = {}              # run name -> whether it kept its volume


def records_volume(h, x: dict) -> bool:
    """Whether a sample, a lineage or a single run, kept the volume its concentrations need."""
    if x.get("lineage"):
        return samples_mod.records_volume(x["lineage"], _volume(h, x["lineage"]))
    run = h._run({"run": x["run"]})
    if run is None:
        return False
    if run.name not in _HAS_VOLUME:
        _HAS_VOLUME[run.name] = samples_mod.run_volume(run, _run_decl(h, run)) is not None
    return _HAS_VOLUME[run.name]


def _lacks_volume(h, name: str) -> bool:
    """Whether a run is known to have kept no volume. One whose output was modified is not read, and does not stop the
    others from being listed: a comparison that uses it is refused, with the reason."""
    try:
        return not records_volume(h, {"run": name})
    except lineages_mod.ChangedOutput:
        return False


def _gens(x: dict, settings: dict) -> tuple:
    """The generations of a sample that count. A run's summary can show that its last one divided after its data
    files stopped changing, so what is kept of a sample is kept for these generations."""
    meta = lineages_mod.lineage_meta(x["lineage"]) if x.get("lineage") else None
    try:
        return tuple(g["gen"] for g in samples_mod._gens(meta, settings)) if meta else ()
    except samples_mod.NotRecorded:
        return ()


def _declared(h) -> dict:
    """What the model's ``whole_cell`` module declares; {} for none."""
    from viva_wholecell_explorer import units
    family = h._family() if getattr(h, "models", None) is not None and hasattr(h, "_family") else None
    return (units.spec_for(h) or {}) if family else {}


def model_versions(h, spec: dict) -> dict:
    """versions.check of a comparison's replicates."""
    def one(x):
        try:
            return versions_mod.of(h, x)
        except Exception:                    # noqa: BLE001 -- a run that cannot be read is said to be so in the results
            return None
    return versions_mod.check([(g["name"], [one(x) for x in g["samples"]]) for g in spec["groups"]],
                              [(c, [g for g, w in ws.items() if w]) for c, ws in cmp_mod.contrasts(spec).items()],
                              _declared(h).get("code") or ())


def _wanted(h) -> list:
    """The columns the proteins' and complexes' totals need beside the molecule counts (totals.wanted), as the model declares them."""
    decl = _declared(h).get("totals")
    return totals_mod.wanted(decl, h.regulation()) if decl else []


VALUES_VERSION = 4                  # of the values kept on disk (1, 2: behaviour.py's averages)


_PARTS: dict = {}                   # (lineage, settings, when it changed) -> its generations' values, read this session


def _lineage_values(h, x: dict, settings: dict) -> tuple:
    """(samples.lineage_values, with the columns the totals need; each generation's fingerprint), kept in the index directory while the lineage is unchanged: a long one takes
    seconds to read, and is read once rather than on every start of the Explorer."""
    vol = _volume(h, x["lineage"])
    extra, digests = _wanted(h), {}
    if h.models is None:
        return samples_mod.lineage_values(x["lineage"], settings, vol, extra, digests), digests
    key = {"source": str(Path(x["lineage"]).resolve()), "settings": settings, "volume": list(vol or ()),
           "extra": hashlib.sha1(json.dumps(extra).encode()).hexdigest()}
    now = {"changed": _stamp(x), "gens": list(_gens(x, settings))}
    f = (Path(h.models.default.index_dir) / "means"
         / f"{hashlib.sha1(json.dumps(key, sort_keys=True).encode()).hexdigest()[:16]}_v{VALUES_VERSION}.json")
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
        if all(d.get(k) == v for k, v in {**key, **now}.items()):
            return dict(zip(d["ids"], d["values"])), {int(g): v for g, v in d["digests"].items()}
    except (OSError, ValueError, KeyError, TypeError):
        pass
    # the same lineage over fewer generations: from the values just read, not its files again
    plain = {k: v for k, v in settings.items() if k != "skip"}
    at = (key["source"], json.dumps(plain, sort_keys=True), key["extra"], now["changed"], _gens(x, plain))
    with _LOCK:
        parts = _PARTS.get(at)
    left = [g for g in now["gens"] if parts and g in parts["gens"]]
    if parts and settings.get("skip") and left == now["gens"]:
        got = samples_mod.mean_of(parts["names"], [parts["gens"][g] for g in left])
        digests = {g: parts["digests"][g] for g in left}
    else:
        parts = {}
        got = samples_mod.lineage_values(x["lineage"], settings, vol, extra, digests, parts)
        if parts and not settings.get("skip"):
            with _LOCK:
                _PARTS[at] = dict(parts, digests=dict(digests))
                while len(_PARTS) > 12:                 # a few lineages' worth: enough for the comparison being made
                    _PARTS.pop(next(iter(_PARTS)))
    try:
        f.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=f.parent, suffix=".tmp")
        with os.fdopen(fd, "w") as fh:
            json.dump({**key, **now, "ids": list(got), "values": list(got.values()), "digests": digests}, fh)
        os.replace(tmp, f)                         # never a half-written file in place
    except OSError:
        pass                                       # an unwritable index directory: just not kept
    return got, digests


def _read(h, settings: dict):
    """sample -> {"values": species -> value, "totals": the proteins' and complexes' totals (totals.every_copy), "how": where
    they come from, None without them, "digests": a lineage's generations' fingerprints}."""
    key_s = json.dumps(settings, sort_keys=True)

    def read(x: dict) -> dict:
        k = (cmp_mod.sample_key(x), key_s, _stamp(x), _gens(x, settings))
        with _LOCK:
            got = _VALUES.get(k)
        if got is None:
            if x.get("lineage"):
                if lineages_mod.lineage_meta(x["lineage"]) is None:
                    raise samples_mod.NotRecorded("no lineage there (moved or deleted?)")
                got, digests = _lineage_values(h, x, settings)
            else:
                run = h._run({"run": x["run"]})
                if run is None:
                    raise samples_mod.NotRecorded("no run of that name")
                got, digests = samples_mod.run_values(run, settings, _run_decl(h, run), _wanted(h)), {}
            values, extra = totals_mod.split(got)
            tot, how = totals_mod.every_copy(values, extra, h.regulation()) if extra else ({}, None)
            got = {"values": values, "totals": tot, "how": how, "digests": digests}
            with _LOCK:
                _VALUES[k] = got
        return got
    return read


def _reader(h, settings: dict):
    """sample -> species -> value, the proteins' and complexes' totals among them."""
    read = _read(h, settings)
    return lambda x: (lambda g: {**g["values"], **g["totals"]})(read(x))


_TRAJ: dict = {}                    # (sample key, per, generations, when it last changed) -> (ids, bins × species)


def _trajectory_reader(h, settings: dict):
    """A sample's every molecule through the cell cycle (samples.lineage_trajectories), read once per sample."""
    key_s = json.dumps({k: v for k, v in settings.items() if k != "at"}, sort_keys=True)

    def read(x: dict):
        k = (cmp_mod.sample_key(x), key_s, _stamp(x))
        with _LOCK:
            got = _TRAJ.get(k)
        if got is None:
            if x.get("lineage"):
                got = samples_mod.lineage_trajectories(x["lineage"], settings, _volume(h, x["lineage"]), extra=_wanted(h))
            else:
                run = h._run({"run": x["run"]})
                if run is None:
                    raise samples_mod.NotRecorded("no run of that name")
                got = samples_mod.run_trajectories(run, settings, volume=_run_decl(h, run), extra=_wanted(h))
            with _LOCK:
                _TRAJ[k] = got
        return got
    return read


def _one_molecule(h, res: dict, species: str, trajectory: bool) -> dict:
    """One molecule across a comparison: every sample's value (cmp_mod.molecule), and with ``trajectory``
    each sample's course through the cell cycle."""
    read = _reader(h, res["spec"]["value"])
    values = {}
    for g in res["spec"]["groups"]:
        for x in g["samples"]:
            try:
                values[cmp_mod.sample_key(x)] = read(x)
            except Exception:        # noqa: BLE001 -- listed as not read in the results already
                pass
    out = cmp_mod.molecule(res, values, species)
    if trajectory:
        tread = _trajectory_reader(h, res["spec"]["value"])
        reg = h.regulation() if species.endswith(totals_mod.SUFFIX) else None
        traj = []
        for g in res["spec"]["groups"]:
            for x in g["samples"]:
                try:
                    ids, m = tread(x)
                except Exception as e:  # noqa: BLE001 -- that sample has no course to draw: said so
                    traj.append({"group": g["name"], "label": x.get("label") or cmp_mod.sample_key(x), "why": str(e)})
                    continue
                course = None
                if reg is not None:             # a total: each slice of the cycle summed and checked as a value is
                    course = [totals_mod.every_copy(*totals_mod.split({i: v for i, v in zip(ids, row) if np.isfinite(v)}),
                                                        reg)[0].get(species, np.nan) for row in m]
                elif species in ids:
                    course = m[:, ids.index(species)]
                traj.append({"group": g["name"], "label": x.get("label") or cmp_mod.sample_key(x),
                             "values": None if course is None else [None if not np.isfinite(v) else run_view.sent(v)
                                                                    for v in course],
                             "why": None if course is not None else "did not record this molecule"})
        out["trajectory"] = {"bins": samples_mod.TRAJ_BINS, "samples": traj,
                             "per": res["spec"]["value"].get("per", "cell")}
    return out


_SHARES: dict = {}                  # (sample key, settings, when it last changed) -> contributions.shares


def _share_reader(h, settings: dict):
    key_s = json.dumps(settings, sort_keys=True)

    def read(x: dict) -> dict:
        if x.get("lineage"):
            raise contrib_mod.NoLedger("did not store changes by process")
        k = (cmp_mod.sample_key(x), key_s, _stamp(x))
        with _LOCK:
            got = _SHARES.get(k)
        if got is None:
            run = h._run({"run": x["run"]})
            if run is None:
                raise samples_mod.NotRecorded("no run of that name")
            got = contrib_mod.shares(run, settings, _run_decl(h, run))
            with _LOCK:
                _SHARES[k] = got
                while len(_SHARES) > 16:
                    _SHARES.pop(next(iter(_SHARES)))
        return got
    return read


def _contributions(h, res: dict, species: str) -> dict:
    value, reg = res["spec"]["value"], h.regulation() if h.regulation else None
    out, roles = contrib_mod.explain(res, species, _share_reader(h, value), _reader(h, value), reg, _declared(h).get("promoter_moves")), _roles(h)
    i = res["molecules"].index(species)
    for k, c in enumerate(out["contrasts"]):      # whether the difference was tested, and the replicates on each side
        c["test"] = res["status"][k][i]
        sides = {(c.get(e) or {}).get("name") for e in ("from", "to")}
        c["n"] = {g["name"]: g["n"] for g in res["groups"] if g["name"] in sides}
    for c in out["contrasts"]:
        for t in c.get("terms") or []:            # which of them have a level below (only between two variants)
            kind = steps_mod.kind_below(species, roles.get(t["key"]), reg) if t["process"] and c.get("from") else None
            if kind:
                t["below"] = kind
            if kind == "expression" and value["per"] == "um3":       # said beside it: else more concentrated reads as more made
                sides = _two_sides(res, c["name"])
                own, read = steps_mod.own_forms(species, reg), _share_reader(h, value)
                both = [[(contrib_mod.of_molecule(read(x), species, reg).get(t["key"], 0.0),
                          sum(steps_mod.made(h._run({"run": x["run"]}), s, t["key"]) for s in own)) for x in xs] for xs in sides[1]]
                got = steps_mod.mostly_dilution(*both)
                if got:
                    t["dilution"] = got
    return out


def _two_sides(res: dict, contrast: str) -> "tuple | None":
    """((reference, other), [their replicates compared]) of a contrast between two variants; None for another."""
    c = next((c for c in res["contrasts"] if c["name"] == contrast), None)
    w = {g: v for g, v in (c or {"weights": {}})["weights"].items() if v}
    if sorted(w.values()) != [-1, 1]:
        return None
    names = sorted(w, key=w.get)
    ok = {g["name"]: [x["ok"] for x in g["samples"]] for g in res["groups"]}
    of = {g["name"]: [x for x, good in zip(g["samples"], ok[g["name"]]) if good] for g in res["spec"]["groups"]}
    return tuple(names), [of[n] for n in names]


def _summary(h, res: dict) -> dict:
    """What contributed most to each difference of a comparison (contributions.summary)."""
    value = res["spec"]["value"]
    return {"contrasts": contrib_mod.summary(res, _share_reader(h, value), _reader(h, value), h.regulation() if h.regulation else None,
                                             _declared(h).get("promoter_moves"))}


def _roles(h) -> dict:
    """{process: the roles its model declares}, by the process's own name."""
    try:
        cat = h.catalog() or {}
    except Exception:                          # noqa: BLE001 -- no catalog: no process has a level below
        return {}
    return {p.rsplit("/", 1)[-1]: x.get("roles") or [] for p, x in (cat.get("processes") or {}).items()}


def _fluxes(h, run):
    mf = h._flux_cache.get(run.name)
    if mf is None:
        mf = h._flux_cache[run.name] = run_view.MetabolismFluxes(run)
    return mf


def _cell_mean(h, run, key: str) -> "tuple | None":
    """(a run's mean of one of the quantities its model declares, its unit); None without it."""
    from viva_wholecell_explorer import player_routes
    spec = _declared(h)
    if not spec or not run_view.CellSeries.available(run):
        return None
    cs = player_routes._series(h, run, spec)
    v = cs.series.get(key)
    return (float(np.nanmean(v)), cs.units.get(key) or "") if v is not None and np.isfinite(v).any() else None


def _steps(h, res: dict, species: str, contrast: str, process: str) -> dict:
    """The level below one process's contribution to one contrast (contribution_steps.py)."""
    reg = h.regulation() if h.regulation else None
    kind = steps_mod.kind_below(species, _roles(h).get(process), reg)
    two = _two_sides(res, contrast)
    if kind is None or two is None:
        return {"none": True}
    (ref, other), sides = two
    value = res["spec"]["value"]
    out = {"kind": kind, "from": ref, "to": other, "species": species, "process": process}
    if kind == "subunits":
        read = _reader(h, value)
        got = steps_mod.subunits([read(x) for x in sides[0]], [read(x) for x in sides[1]], reg, species)
        entries = h.index.entries if getattr(h, "index", None) is not None else {}
        for r in got["rows"]:
            x = entries.get(r["id"]) or {}
            r["name"] = x.get("short") or x.get("name") or (x.get("gene") or {}).get("symbol") or r["id"]
        return dict(out, **got)
    shares = _share_reader(h, value)
    runs = [[h._run({"run": x["run"]}) for x in xs] for xs in sides]
    if kind == "expression":
        numbers, above = [], []
        for xs, rs in zip(sides, runs):
            numbers.append([steps_mod.expression(r, h._series_of(r), reg, species, process,
                                                 contrib_mod.of_molecule(shares(x), species, reg).get(process, 0.0)) for x, r in zip(xs, rs)])
            above.append([steps_mod.upstream(r, h._series_of(r), reg, species, _cell_mean(h, r, "ppgpp")) for r in rs])
        got = steps_mod.compare_chain(*numbers)
        return dict(out, why="the steps were not recorded in every replicate") if got is None else dict(out, **got, upstream=steps_mod.pair_upstream(*above))
    per = []
    for rs in runs:
        try:
            per.append([steps_mod.reactions(_fluxes(h, r), species, contrib_mod.weights(r, value, _run_decl(h, r))) for r in rs])
        except (KeyError, OSError, TypeError, ValueError) as e:
            return dict(out, why=f"its reaction fluxes cannot be read: {e}")
    if not all(x for xs in per for x in xs):
        return dict(out, why="its reactions were not recorded at every time step of every replicate")
    mean = [{k: float(np.mean([x.get(k, 0.0) for x in xs])) for k in set().union(*xs)} for xs in per]
    rows = [{"key": k, "from": mean[0].get(k, 0.0), "to": mean[1].get(k, 0.0)} for k in set().union(*mean)]
    rows.sort(key=lambda r: -abs(r["to"] - r["from"]))
    target = [[h._homeostatic({"run": r.name, "id": species})[0] for r in rs] for rs in runs]
    t = [[x.get("target_mean") for x in xs] for xs in target]
    return dict(out, rows=rows, **({"target": {"from": float(np.mean(t[0])), "to": float(np.mean(t[1])), "unit": "mM"}}
                                   if all(v is not None for xs in t for v in xs) else {}))


def side_contributions(h, qs: dict):
    """``/api/contributions?run=&cmp=&id=`` (or Multiseed's ``vsl``): the molecule's difference between the two sides of
    Compare with, split by process (contributions.py), for each of its species the two sides compare."""
    from viva_wholecell_explorer.behaviour import entity_of_species
    sides = h._compare_sides(qs)
    if sides is None:
        return h._json({"none": True})
    try:
        res, _ = side_marks(h, sides)
        if qs.get("process"):                    # the level below one process, for one species
            return h._json(_steps(h, res, qs.get("species", ""), res["contrasts"][0]["name"], qs["process"]))
        mine = [m for m in res["molecules"] if entity_of_species(m) == qs.get("id", "")]
        return h._json({"here": sides["groups"][0]["name"], "there": sides["groups"][1]["name"],
                        "species": [_contributions(h, res, m) for m in mine]} if mine else {"none": True})
    except ValueError as e:
        return h._json({"none": True, "why": str(e)})


def fields(h) -> list:
    """Every cell property a comparison can test, for the builder: the generation time; the quantities the
    model's whole-cell spec declares (``default`` True, unless its panel says ``compare_default`` False); every single-number field its listeners record (by
    area). Array fields (one value per gene, say) are not offered: they are not one number per tick."""
    from viva_wholecell_explorer import measurements as measurements_mod
    from viva_wholecell_explorer import units
    out = [{"key": k, "label": lab, "unit": u, "group": "Every lineage", "default": True}
           for k, (lab, u) in samples_mod.GEN_PROPERTIES.items()]
    seen = set()
    spec = units.spec_for(h) if h._family() else None
    for p in (spec or {}).get("panels") or []:
        for x in p.get("series") or []:
            if x.get("column") and x["column"] not in seen and (not x.get("reduce") or x["reduce"] in samples_mod.REDUCE):
                seen.add(x["column"])
                key = "col:" + x["column"] + (f"|{x['reduce']}" if x.get("reduce") else "")
                out.append({"key": key, "label": x.get("label") or x["key"], "unit": x.get("unit", ""),
                            "group": "The whole cell (declared by the model)",
                            "default": p.get("compare_default", True),     # listed, not ticked, where the model says
                            **({"note": f"{x['reduce']} over the array it records, as the model declares"} if x.get("reduce") else {})})
    try:
        cat = h.catalog() if getattr(h, "catalog", None) else None
    except Exception:                          # noqa: BLE001 -- no catalog: the declared ones only
        cat = None
    for a in measurements_mod.measurements(cat, None).get("areas") or []:
        for L in a.get("listeners") or []:
            for f in L.get("fields") or []:
                if f.get("array") or f["column"] in seen:
                    continue
                seen.add(f["column"])
                out.append({"key": "col:" + f["column"], "label": f.get("label") or f["column"], "unit": f.get("unit", ""),
                            "group": a["area"], "listener": L.get("label") or L.get("name"), "default": False})
    return out


def _mark_units(h, used: list, items: list) -> None:
    """Marks the compared properties the page must say have no unit (run_view.no_unit's rule), by how the first sample
    that opens stores them, or by its values where it stores every number as a decimal. Means cannot tell: a
    count's mean is no whole number."""
    from viva_wholecell_explorer import run_view
    bare = [x for x in items if not x.get("unit") and x["key"].startswith("col:")]
    for x in used if bare else []:
        try:
            if x.get("lineage"):
                found = run_view.stored_decimals(run_view.lineage_schema(x["lineage"]))
            else:
                run = h._run({"run": x["run"]})
                found = run_view.stored_decimals(run_view.history_schema(run))
                if found is None:
                    found = {c["column"] for g in run_view.recorded_columns(run)["groups"] for c in g["columns"] if c["no_unit"]}
        except Exception:                      # noqa: BLE001 -- this sample cannot be read: the next one says
            continue
        if found is not None:
            for p in bare:
                p["no_unit"] = samples_mod._split(p["key"])[0] in found
            return


def _labels(h) -> dict:
    try:
        return {f["key"]: (f["label"], f["unit"]) for f in fields(h)}
    except Exception:                          # noqa: BLE001 -- the keys stand in for labels
        return {}


def _prop_reader(h, settings: dict):
    key_s = json.dumps(settings, sort_keys=True)

    def read(x: dict, keys: list) -> dict:
        k = (cmp_mod.sample_key(x), key_s, tuple(keys), _stamp(x), "props")
        with _LOCK:
            got = _VALUES.get(k)
        if got is None:
            if x.get("lineage"):
                got = samples_mod.lineage_properties(x["lineage"], settings, keys)
            else:
                run = h._run({"run": x["run"]})
                if run is None:
                    raise samples_mod.NotRecorded("no run of that name")
                got = samples_mod.run_properties(run, settings, keys)
            with _LOCK:
                _VALUES[k] = got
        return got
    return read


def kind_of(h, totals: bool = False):
    """species -> its kind (comparisons.KINDS), from what the model says of it: a protein its regulation lists
    as a monomer, a complex or a metabolite by its index entry's kind, an RNA a transcription unit or an entry
    whose kind names RNA; anything else is "other". With ``totals`` in use, the free copies of a protein, or of a
    complex that can be elsewhere too, are a kind of their own."""
    from viva_wholecell_explorer import catalog as catalog_mod
    from viva_wholecell_explorer.behaviour import entity_of_species
    try:
        reg = h.regulation() if getattr(h, "regulation", None) else {}
    except Exception:                          # noqa: BLE001 -- no regulation view: kinds by the index alone
        reg = {}
    reg = reg or {}
    mons = set(reg.get("monomers") or {})
    held = totals_mod.elsewhere(reg) if totals else set()
    tus = {str(t.get("id", "")).split("[")[0] for t in reg.get("tus") or []}
    entries = h.index.entries if getattr(h, "index", None) is not None else {}

    def of(species):
        e = entity_of_species(species)
        k = str((entries.get(e) or {}).get("kind") or "").lower()
        total = species.endswith(totals_mod.SUFFIX)          # of the same kind as the molecule itself
        if e in held and not total:
            return "free"
        if e in mons:
            return "free" if totals and not total else "proteins"
        if "complex" in k:
            return "complexes"
        if k in catalog_mod.METABOLITE_KINDS:
            return "metabolites"
        if e in tus or "rna" in k:
            return "rnas"
        return "other"
    return of


def shared_gens(groups: list) -> set:
    """The generations that are one and the same simulation in two or more replicates of a variant (``groups``: each
    variant's lineages' fingerprints): seeds can share their start. Counted, they would pass for agreement."""
    out = set()
    for g in groups:
        seen: dict = {}
        for d in g:
            for gen, mark in d.items():
                seen.setdefault((gen, mark), []).append(1)
        out |= {gen for (gen, _), n in seen.items() if len(n) > 1}
    return out


def _gens_word(gens) -> str:
    return f"generation{'s' if len(gens) != 1 else ''} {', '.join(map(str, sorted(gens)))}"


def prepare(h, spec: dict) -> tuple:
    """(the value settings with the shared generations left out, the methods' note of it)."""
    read, value = _read(h, spec["value"]), spec["value"]
    every = [x for g in spec["groups"] for x in g["samples"]]

    def one(x):                                  # every sample read at once: a long full history takes seconds each
        try:
            return read(x)
        except Exception:                    # noqa: BLE001 -- said in the results, read again there
            return None
    with ThreadPoolExecutor(max_workers=min(8, len(every))) as pool:
        got = dict(zip(map(cmp_mod.sample_key, every), pool.map(one, every)))
    marks = [[(got[cmp_mod.sample_key(x)] or {}).get("digests") or {} for x in g["samples"]] for g in spec["groups"]]
    same = shared_gens(marks)
    if not same:
        return value, []
    if any(d and set(d) <= same for g in marks for d in g):
        return value, [["Warning", f"Replicates are the same simulation in {_gens_word(same)}, so they are not independent"]]
    return dict(value, skip=sorted(same)), [["Shared generations", f"{_gens_word(same).capitalize()} excluded: the same simulation in two or more replicates"]]


def _single_runs(h, spec: dict) -> list:
    """Where lineages and single runs are compared: a methods row naming, per variant, the single runs' generations, since
    the generations window applies to lineages only (a run is the one generation it recorded). Empty otherwise."""
    every = [x for g in spec["groups"] for x in g["samples"]]
    if not (any(x.get("lineage") for x in every) and any(x.get("run") for x in every)):
        return []
    said = []
    for g in spec["groups"]:
        gens = []
        for x in g["samples"]:
            if x.get("run"):
                run = h._run({"run": x["run"]})
                gen = (getattr(run, "meta", {}) or {}).get("generation") if run is not None else None
                gens.append("not recorded" if gen is None else str(gen))
        if gens:
            n = len(gens)
            said.append(f"{g['name']}: {'one run' if n == 1 else f'{n} runs'}, generation "
                        + (gens[0] if len(set(gens)) == 1 else ", ".join(gens)))
    return [["Single runs", "; ".join(said) + ". The generations window applies to lineages only"]] if said else []


def _said(h, ids: list) -> str:
    """Proteins by gene symbol, the first few."""
    entries = h.index.entries if getattr(h, "index", None) is not None else {}
    names = [((entries.get(i) or {}).get("gene") or {}).get("symbol") or i for i in ids]
    return ", ".join(names[:6]) + (f" and {len(names) - 6} more" if len(names) > 6 else "")


def results(h, spec: dict) -> dict:
    spec = cmp_mod.normalize(spec)
    every = [x for g in spec["groups"] for x in g["samples"]]
    key = (json.dumps(spec, sort_keys=True), tuple((_stamp(x), _gens(x, spec["value"])) for x in every))
    with _LOCK:
        hit = _RESULTS.get(key)
    if hit is not None:
        return hit
    value, notes = prepare(h, spec)
    notes = notes + _single_runs(h, spec)
    ver = model_versions(h, spec)
    if ver["row"]:
        notes = [["Model version", ver["row"]]] + notes
    read = _read(h, value)
    got = []
    for x in every:
        try:
            got.append(read(x))
        except Exception:                    # noqa: BLE001 -- said in the results, read again below
            pass
    # totals when every replicate has them, for the proteins that have one in all of them: else free copies, said so
    both = set.intersection(*(set(g["totals"]) for g in got)) if got else set()
    if both:
        none, summed = (sorted({i for g in got for i in g["how"][k]}) for k in ("none", "summed"))
        notes = notes + [["Proteins", "Total copies (free, in complexes, in active machinery, on promoters): the model's "
                          f"listener, cross-checked against the count of every form ({sum(m + totals_mod.SUFFIX in both for m in h.regulation()['monomers']) - len(summed):,} confirmed"
                          + (f"; summed from their forms instead: {_said(h, summed)}" if summed else "")
                          + (f"; no total: {_said(h, none)}" if none else "") + ")"]]
        kind = kind_of(h, True)
        held = {c for c in totals_mod.elsewhere(h.regulation()) if kind(c + totals_mod.SUFFIX) == "complexes"}
        if held:
            n = sum(c + totals_mod.SUFFIX in both for c in held)
            lost = sorted(c for c in held if c + totals_mod.SUFFIX not in both)
            notes = notes + [["Complexes", f"Total copies, summed from every form (no listener records them): {n:,} also occur in "
                              "larger complexes, in active machinery or on promoters; the others only free"
                              + (f"; no total: {_said(h, lost)}" if lost else "")]]
    elif any(p in g["values"] for g in got for p in _free_species(h)):
        notes = notes + [["Proteins and complexes", "Free copies only (not in complexes): a total was not recorded in every replicate"]]

    def values(x):
        g = read(x)
        return {**g["values"], **{k: v for k, v in g["totals"].items() if k in both}}
    res = cmp_mod.compute(spec, values, _prop_reader(h, value), _labels(h) if spec["properties"] else None,
                          kind_of(h, bool(both)), notes)
    res["versions"] = ver
    _mark_units(h, [x for g in spec["groups"] for x in g["samples"]], res.get("properties") or [])
    res["spec"]["value"] = value                 # with the generations left out, for what is read later
    with _LOCK:
        _RESULTS[key] = res
    return res


def _free_species(h) -> list:
    return [s for m in (h.regulation() or {}).get("monomers") or {} for s, _ in ((h.regulation().get("membership") or {}).get(m) or [])[:1]]


def _names(h, res: dict) -> dict:
    """species -> {entity id, name} for the molecules the index knows (the page links them)."""
    from viva_wholecell_explorer.behaviour import entity_of_species
    out, has = {}, {s for s in res["molecules"] if s.endswith(totals_mod.SUFFIX)}
    for s in res["molecules"]:
        e = entity_of_species(s)
        ent = (h.index.entries.get(e) if h.index is not None else None) or {}
        nm = ent.get("name") or ent.get("common_name")
        out[s] = {"id": e, **({"name": nm} if nm and nm != e else {}),
                  **({"form": "total" if s.endswith(totals_mod.SUFFIX) else "free"} if e + totals_mod.SUFFIX in has else {}),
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
            return h._json({"saved": store().list(), "candidates": groups, "presets": cmp_mod.PRESETS, "fields": fields(h), "kinds": cmp_mod.KINDS,
                            "folder": str(store().folder), "runs": sorted(r.name for r in h.runs.values()),
                            "no_volume": sorted(r.name for r in h.runs.values() if _lacks_volume(h, r.name)),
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
            return h._json(_one_molecule(h, res, qs.get("species", ""), qs.get("trajectory") == "1"))
        if path == "/api/comparison-contributions" and qs.get("summary"):
            return h._json(_summary(h, res))
        if path == "/api/comparison-contributions":
            return h._json(_steps(h, res, qs.get("species", ""), qs.get("contrast", ""), qs["process"]) if qs.get("process")
                           else _contributions(h, res, qs.get("species", "")))
    except FileNotFoundError:
        return h._json({"error": f"no saved comparison {qs.get('name', '')!r}"}, 404)
    except KeyError:
        return h._json({"error": f"{qs.get('species', '')!r} is not in this comparison"}, 404)
    except ValueError as e:
        return h._json({"error": str(e)}, 400)
    return h._json({"error": "not found"}, 404)


def post(h, path: str, body: dict):
    """Who may: the server's check on every POST (mcp.own_host, mcp.own_page): this computer only, and from a browser only
    the Explorer's own page. A request with no Origin is accepted, as on the other POSTs: inside the workbench the page's
    requests arrive through its forwarder, which does not pass Origin on."""
    try:
        if path == "/api/comparison":
            spec = cmp_mod.normalize(body.get("spec") or {})
            saved = None
            if body.get("save"):
                saved = store().save(spec)["slug"]
            res = results(h, spec)
            return h._json(dict(res, names=_names(h, res), slug=saved))
        if path == "/api/comparison-molecule":           # an unsaved comparison: its spec, as it was compared
            res = results(h, cmp_mod.normalize(body.get("spec") or {}))
            return h._json(_one_molecule(h, res, str(body.get("species") or ""), bool(body.get("trajectory"))))
        if path == "/api/comparison-contributions":
            res = results(h, cmp_mod.normalize(body.get("spec") or {}))
            if body.get("summary"):
                return h._json(_summary(h, res))
            sp = str(body.get("species") or "")
            return h._json(_steps(h, res, sp, str(body.get("contrast") or ""), str(body["process"])) if body.get("process")
                           else _contributions(h, res, sp))
        if path == "/api/comparison-delete":
            return h._json({"deleted": store().delete(str(body.get("name") or ""))})
    except KeyError:
        return h._json({"error": f"{body.get('species', '')!r} is not in this comparison"}, 404)
    except ValueError as e:
        return h._json({"error": str(e)}, 400)
    return h._json({"error": "not found"}, 404)


def side_spec(h, sides: dict, properties=()) -> dict:
    """The comparison that the two sides of Compare with or Multiseed (``h._compare_sides``) are, with Compare
    variants' own defaults: concentrations when every sample, a lineage or a single run, recorded its volume, else
    counts per cell; complete generations, unless a side has none."""
    def whole(x):
        if x.get("lineage"):
            return any(samples_mod._whole(g) for g in (lineages_mod.lineage_meta(x["lineage"]) or {}).get("gens") or [])
        return not is_cut(getattr(h._run({"run": x["run"]}), "ends", None))
    every = [x for g in sides["groups"] for x in g["samples"]]
    um3 = all(records_volume(h, x) for x in every)
    return cmp_mod.normalize({
        "name": "compare with", "groups": sides["groups"], "properties": list(properties),
        "design": {"preset": "reference", "reference": sides["groups"][1]["name"]},
        "value": {"per": "um3" if um3 else "cell",
                  "incomplete": any(not any(map(whole, g["samples"])) for g in sides["groups"])}})


_MARKS: dict = {}                   # results' identity -> (results, marks)


def side_marks(h, sides: dict) -> tuple:
    """(results, marks) of the two sides compared as Compare variants compares them: the marks are the same
    molecules it shows as different (behaviour.marks). Raises ValueError when a side could not be read."""
    from viva_wholecell_explorer import behaviour
    res = results(h, side_spec(h, sides))
    hit = _MARKS.get(id(res))
    if hit is None or hit[0] is not res:
        hit = _MARKS[id(res)] = (res, behaviour.marks(res, h.index))
    return hit


def side_measurements(h, qs: dict):
    """Every single-number field the model's listeners record (and the generation time), compared between the
    two sides of Compare with or Multiseed (``h._compare_sides``), for the Measurements pages and cards: per
    column, each side's mean, the change (a ratio, or a difference for a quantity that can be 0 or below), and
    when a side has two or more samples its 95% CI and q. Also the two sides, to open them as a comparison."""
    sides = h._compare_sides(qs)
    if sides is None:
        return h._json({"none": True})
    fl = fields(h)
    keys = [f["key"] for f in fl]
    try:
        spec = side_spec(h, sides, keys)
    except ValueError as e:
        return h._json({"none": True, "why": str(e)})
    used = [x for g in spec["groups"] for x in g["samples"]]
    groups_of = [g["name"] for g in spec["groups"] for _ in g["samples"]]
    value, _ = prepare(h, spec)                   # the same generations as the molecules
    got = cmp_mod.properties(spec, used, groups_of, _prop_reader(h, value), _labels(h))
    by_column, gen = {}, None
    here, there = (g["name"] for g in spec["groups"])
    for p in got["items"]:
        g = {x["name"]: x for x in p.get("groups") or []}
        c = (p.get("contrasts") or [None])[0]
        row = {"label": p["label"], "unit": p["unit"], "scale": p.get("scale"),
               "here": g.get(here), "there": g.get(there), "change": c, "missing": p.get("missing"),
               "reduce": samples_mod._split(p["key"])[1] if p["key"].startswith("col:") else None}
        if p["key"] == samples_mod.GEN_TIME:
            gen = row
        else:
            by_column[samples_mod._split(p["key"])[0]] = row
    tested = any((r.get("change") or {}).get("status") == "tested" for r in by_column.values())
    ver = model_versions(h, spec)
    brief = ver["brief"]
    from viva_wholecell_explorer import behaviour
    runs = not any(x.get("lineage") for x in used)
    key = behaviour.key_rows(samples_mod.describe_brief(dict(value, per="cell"), runs).replace("count", "value").replace("Count", "Value").replace(" (equal weight)", ""),
                             tuple(len(g["samples"]) for g in spec["groups"]), tested, "Student's t-test", spec["stats"]["alpha"])
    return h._json({"mode": sides["mode"], "groups": sides["groups"], "here": here, "there": there,
                    "tested": tested, "key": key, "warning": ver["warning"], "by_column": by_column, "generation_time": gen,
                    "methods": got["methods"] + (f" {brief}" if brief else ""), "alpha": spec["stats"]["alpha"], "value": spec["value"]})
