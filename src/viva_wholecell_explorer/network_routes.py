"""The Metabolic network page: the model's own reaction network, drawn whole, with a run's fluxes on it.

GET /api/metabolic-network?run=            the network laid out (network.py: groups, reaction and metabolite nodes,
                                           lines), what each reaction names as its cofactors, the names of what is
                                           drawn, and the run: its times, which reactions carry flux and the most each
                                           carries
GET /api/metabolic-network-frames?run=&i=&n=  those reactions' net fluxes at ticks i .. i+n-1

The cofactors and how reactions can be grouped come from the model's whole-cell declaration (METABOLIC_NETWORK); the
pathways from a list made on this machine (its declared file in the index folder's local/), never shipped. The layout
is the model build's, the same for every run of it: made once, then kept beside the model's other views.
"""
from __future__ import annotations

import hashlib
import json
import threading
from pathlib import Path

import numpy as np

from viva_wholecell_explorer import network, run_view

MAX_FRAMES = 120
_LAYOUTS: dict = {}               # (build, pathways) -> the network and its layout
_FLUX: dict = {}                  # run name -> (reactions carrying flux, their net fluxes, tick by tick)
_LOCK = threading.Lock()


def _spec(h):
    from viva_wholecell_explorer_builders import whole_cell
    return (whole_cell(h._family()) or {}).get("metabolic_network")


def _pathways(model, spec) -> "tuple[dict | None, Path | None]":
    p = (spec.get("pathways") or {}).get("file")
    path = Path(model.index_dir).resolve() / "local" / p if p else None
    if path is None or not path.exists():
        return None, path
    return json.loads(path.read_text(encoding="utf-8")), path


def _network(h, run, spec):
    """The model build's network and its layout (made once a build and pathway list, kept on disk)."""
    model = h.models.for_run(run)
    pw, path = _pathways(model, spec)
    sha = (model.index.meta.get("sim_data_sha256") or "")[:16]
    tag = hashlib.sha256(path.read_bytes()).hexdigest()[:8] if pw else "none"
    key = (sha, tag)
    with _LOCK:
        if key in _LAYOUTS:
            return _LAYOUTS[key]
        met = model.facts().get("metabolism") or {}
        if not met.get("reaction_stoich"):
            raise LookupError(f"{h._model_name()} gives no metabolic reactions to draw")
        net = network.reactions(met["reaction_stoich"], met.get("base_reaction") or {}, spec.get("cofactors"))
        kept = Path(model.index_dir).resolve() / "views" / f"network_layout_{sha}_{tag}_{network.LAYOUT_VERSION}.json"
        if kept.exists():
            lay = json.loads(kept.read_text(encoding="utf-8"))
        else:
            lay = network.layout(net, network.groups(net, pw))
            kept.parent.mkdir(parents=True, exist_ok=True)
            kept.write_text(json.dumps(lay), encoding="utf-8")
        got = _LAYOUTS[key] = {"net": net, "layout": lay, "pathways": pw}
        return got


def _flux(h, run, net):
    with _LOCK:
        if run.name not in _FLUX:
            mf = h._flux_cache.get(run.name) or run_view.MetabolismFluxes(run)
            h._flux_cache[run.name] = mf
            names, v = network.net_flux(net, mf.rxn_ids, mf.flux_t)
            _FLUX[run.name] = (names, v, mf.row_time)
        return _FLUX[run.name]


def _on_maps(h, net) -> dict:
    """Which of the model's metabolic maps (its METABOLISM_MAP, the Metabolism page's) draw each reaction:
    {"titles": [map title], "by": {reaction: [map index]}}; nothing when it declares no maps."""
    from viva_wholecell_explorer import metabolism_routes
    from viva_wholecell_explorer_builders import whole_cell
    spec = (whole_cell(h._family()) or {}).get("metabolism_map")
    if not spec:
        return {}
    base = Path(spec["dir"])
    mapping = metabolism_routes._read(base / spec["mapping"])["reactions"]
    drawn = [{r["bigg_id"] for r in metabolism_routes._read(base / m["file"])[1]["reactions"].values()} for m in spec["maps"]]
    out = {}
    for b, r in net.items():
        hits = {bigg for e, _ in r["entries"] for bigg, _ in mapping.get(e, [])}
        ks = [k for k, d in enumerate(drawn) if hits & d]
        if ks:
            out[b] = ks
    return {"titles": [m["title"] for m in spec["maps"]], "by": out, "label": spec.get("label"), "about": spec.get("about")}


def get(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    if not spec:
        return h._json({"error": f"{h._model_name()} declares no metabolic network to draw"}, 404)
    if not run_view.MetabolismFluxes.available(run):
        return h._json({"error": "this run kept no reaction fluxes (record it with parquet output)"}, 404)
    try:
        got = _network(h, run, spec)
    except LookupError as e:
        return h._json({"error": str(e)}, 404)
    net, lay, pw = got["net"], got["layout"], got["pathways"]
    names, v, times = _flux(h, run, net)
    ent = h.index.entries
    short = lambda i: (ent.get(i) or {}).get("short") or (ent.get(i) or {}).get("name") or i      # noqa: E731
    shown = {network.species_base(m[0]) for sec in lay["sections"] for m in sec["mnodes"]} | set(net)
    peak = np.nanmax(np.abs(v), axis=1) if len(v) else np.zeros(0)
    make = (spec.get("pathways") or {}).get("make")
    on_maps = _on_maps(h, net)
    model = h.models.for_run(run)
    return h._json({
        "run": run.name, "layout": lay,
        "cofactors": {r: [network.species_base(c) for c in net[r]["cofactors"]] for r in net},
        "entries": {r: [e for e, _ in net[r]["entries"]] for r in net},
        "names": {i: short(i) for i in shown},
        "pathways": {"source": pw.get("source"), "made": pw.get("made")} if pw else None,
        "pathways_how": None if pw else (make.format(index_dir=str(Path(model.index_dir).resolve())) if make else None),
        "pathways_source": (spec.get("pathways") or {}).get("source"),
        "time": [float(t) for t in times], "active": names, "peak": [float(x) for x in peak],
        "on_maps": on_maps,
        "unit": spec.get("flux_unit") or "",
        "categories": spec.get("categories") or [],
    })


def frames(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    if not spec:
        return h._json({"error": "no metabolic network"}, 404)
    try:
        i, n = int(qs.get("i", 0)), min(MAX_FRAMES, max(1, int(qs.get("n", 60))))
    except ValueError:
        return h._json({"error": "i and n are tick numbers"}, 400)
    names, v, times = _flux(h, run, _network(h, run, spec)["net"])
    i = max(0, min(i, len(times) - 1))
    rows = v[:, i:i + n].T
    # 4 significant digits; a tick not recorded is None, never 0
    return h._json({"i": i, "rows": [[None if not np.isfinite(x) else 0 if x == 0 else float(f"{x:.4g}") for x in r]
                                     for r in rows.tolist()]})
