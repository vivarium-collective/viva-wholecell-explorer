"""The Metabolic network page: the model's own reaction network, drawn whole, with a run's fluxes on it.

GET /api/metabolic-network?run=            the network laid out (network.py: groups, reaction and metabolite nodes,
                                           lines), what each reaction names as its cofactors, the names of what is
                                           drawn, and the run: its times, which reactions carry flux and the most each
                                           carries (with no run, or a run that kept no fluxes: the network alone)
GET /api/metabolic-network-frames?run=&i=&n=  those reactions' net fluxes at ticks i .. i+n-1

The reactions are the model's metabolism as its builder gives it (model facts), else the metabolic reactions of the
model's name index, which every model has. The cofactors and how reactions can be grouped come from the model's
whole-cell declaration (METABOLIC_NETWORK) where it makes one; else the cofactors are the metabolites most reactions
share (network.common) and the reactions are grouped by how they connect. The pathways come from a list made on this
machine (its declared file in the index folder's local/), never shipped. The layout is the model build's, the same for
every run of it: made once, then kept beside the model's other views.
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


def _reactions(model) -> "tuple[dict, dict]":
    """The model's metabolic reactions: (entry -> stoichiometry, entry -> the reaction it is an entry of). Its
    builder's own account where it gives one (each direction and enzyme's copy an entry), else its name index's."""
    met = model.facts().get("metabolism") or {}
    if met.get("reaction_stoich"):
        return met["reaction_stoich"], met.get("base_reaction") or {}
    rx = {rid: r for rid, r in model.index.reactions.items() if r.get("type") == "metabolic" and r.get("stoich")}
    return {rid: r["stoich"] for rid, r in rx.items()}, {rid: r.get("base") or rid for rid, r in rx.items()}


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
        stoich, base = _reactions(model)
        if not stoich:
            raise LookupError(f"{h._model_name()} gives no metabolic reactions to draw")
        net = network.reactions(stoich, base, spec.get("cofactors") or network.common(stoich))
        # the metabolites' formulas, where the model's name index gives them (what a reaction's line pairs by): part
        # of what the kept layout is made from
        formulas = {b: e["formula"] for b, e in model.index.entries.items() if e.get("formula")}
        ftag = hashlib.sha256(json.dumps(sorted(formulas.items())).encode("utf-8")).hexdigest()[:6] if formulas else "nof"
        kept = Path(model.index_dir).resolve() / "views" / f"network_layout_{sha}_{tag}_{ftag}_{network.LAYOUT_VERSION}.json"
        if kept.exists():
            lay = json.loads(kept.read_text(encoding="utf-8"))
        else:
            lay = network.layout(net, network.groups(net, pw), formulas)
            kept.parent.mkdir(parents=True, exist_ok=True)
            kept.write_text(json.dumps(lay), encoding="utf-8")
        got = _LAYOUTS[key] = {"net": net, "layout": lay, "pathways": pw}
        return got


def _kept(run) -> bool:
    """Whether the run kept reaction fluxes: in a flux file of its own, or in its output's FBA listener."""
    return run is not None and (run_view.ReactionFluxes.available(run) or run_view.MetabolismFluxes.available(run))


def _flux(h, run, net):
    """(reactions carrying flux, their net fluxes tick by tick, the ticks' times, the fluxes' unit or None)."""
    with _LOCK:
        if run.name not in _FLUX:
            if run_view.ReactionFluxes.available(run):
                mf = run_view.ReactionFluxes(run)
                unit = mf.unit or None
            else:
                mf = h._flux_cache.get(run.name) or run_view.MetabolismFluxes(run)
                h._flux_cache[run.name] = mf
                unit = None
            names, v = network.net_flux(net, mf.rxn_ids, mf.flux_t)
            _FLUX[run.name] = (names, v, mf.row_time, unit)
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
    if run is None and qs.get("run"):
        return h._json(*h._no_run(qs))
    spec = _spec(h) or {}
    try:
        got = _network(h, run, spec)
    except LookupError as e:
        return h._json({"error": str(e)}, 404)
    net, lay, pw = got["net"], got["layout"], got["pathways"]
    kept = _kept(run)
    # the run's fluxes; with none (no run open, or one that kept none), the network alone, saying why
    names, v, times, unit = _flux(h, run, net) if kept else ([], np.zeros((0, 0)), [], None)
    why = None if kept else ("No run selected: network shown without reaction fluxes." if run is None
                             else f"{run.name}: reaction fluxes not recorded; network shown without fluxes.")
    ent = h.index.entries
    short = lambda i: (ent.get(i) or {}).get("short") or (ent.get(i) or {}).get("name") or i      # noqa: E731
    shown = {network.species_base(m[0]) for sec in lay["sections"] for m in sec["mnodes"]} | set(net)
    peak = np.fmax.reduce(np.abs(v), axis=1) if len(v) else np.zeros(0)
    steady = network.unchanging(v)
    make = (spec.get("pathways") or {}).get("make")
    on_maps = _on_maps(h, net)
    model = h.models.for_run(run)
    return h._json({
        "run": run.name if run else None, "layout": lay, "no_flux": why,
        # every flux the same at every tick of the run: said on the page, so playing it is not taken for broken
        "steady": steady,
        "cofactors": {r: [network.species_base(c) for c in net[r]["cofactors"]] for r in net},
        "entries": {r: [e for e, _ in net[r]["entries"]] for r in net},
        "names": {i: short(i) for i in shown},
        "pathways": {"source": pw.get("source"), "made": pw.get("made")} if pw else None,
        "pathways_how": None if pw else (make.format(index_dir=str(Path(model.index_dir).resolve())) if make else None),
        "pathways_source": (spec.get("pathways") or {}).get("source"),
        "time": [float(t) for t in times], "start_s": run.meta.get("start_time_s") if run else None, "active": names, "peak": [float(x) for x in peak],
        "on_maps": on_maps,
        "unit": spec.get("flux_unit") or unit or "",
        "categories": spec.get("categories") or [],
    })


def frames(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h) or {}
    if not _kept(run):
        return h._json({"error": f"{run.name}: reaction fluxes not recorded"}, 404)
    try:
        i, n = int(qs.get("i", 0)), min(MAX_FRAMES, max(1, int(qs.get("n", 60))))
    except ValueError:
        return h._json({"error": "time step index (i) and count (n) must be integers"}, 400)
    names, v, times, _ = _flux(h, run, _network(h, run, spec)["net"])
    i = max(0, min(i, len(times) - 1))
    rows = v[:, i:i + n].T
    # 4 significant digits; a tick not recorded is None, never 0
    return h._json({"i": i, "rows": [[None if not np.isfinite(x) else 0 if x == 0 else float(f"{x:.4g}") for x in r]
                                     for r in rows.tolist()]})
