"""The Metabolism page: a run's reaction fluxes, tick by tick, on maps of the cell's metabolism.

GET /api/metabolism-map?run=&map=    one of the maps the model declares (its drawing), and for each reaction drawn
                                     on it the run's net flux at every tick, the model's reactions it is, and the
                                     reactions carrying flux that it does not draw

The maps, the mapping from the model's reactions to the maps' and the fluxes' unit come from the model's whole-cell
declaration (``METABOLISM_MAP``); the fluxes are the ones the run recorded (run_view.MetabolismFluxes). A drawn
reaction the model has none of is said so, never given a flux; one the model has but that carries none is zero.
"""
from __future__ import annotations

import json
import threading
from pathlib import Path

import numpy as np

from viva_wholecell_explorer import run_view

OFF_LISTED = 60                  # reactions not on the map, listed beside it with their fluxes (the largest)
_MAPS: dict = {}                 # file -> its drawing, read once
_LOCK = threading.Lock()


def _spec(h):
    from viva_wholecell_explorer_builders import whole_cell
    return (whole_cell(h._family()) or {}).get("metabolism_map")


def _read(path: Path):
    with _LOCK:
        if str(path) not in _MAPS:
            _MAPS[str(path)] = json.loads(path.read_text(encoding="utf-8"))
        return _MAPS[str(path)]


def _drawing(escher) -> dict:
    """An Escher map, cut to what the page draws: its canvas, its nodes (``t``: "m" a metabolite, "k" a marker a
    reaction's segments meet at), its reactions (their segments, label, and each metabolite's side) and its free text."""
    body = escher[1]
    nodes = {k: {"t": "m" if n["node_type"] == "metabolite" else "k", "x": round(n["x"], 1), "y": round(n["y"], 1),
                 **({"id": n.get("bigg_id"), "name": n.get("name"), "lx": round(n.get("label_x", n["x"]), 1),
                     "ly": round(n.get("label_y", n["y"]), 1), "p": bool(n.get("node_is_primary"))}
                    if n["node_type"] == "metabolite" else {})}
             for k, n in body["nodes"].items()}
    pt = lambda b: None if not b else [round(b["x"], 1), round(b["y"], 1)]
    reactions = [{"id": r["bigg_id"], "name": r.get("name") or r["bigg_id"], "rev": bool(r.get("reversibility")),
                  "lx": round(r.get("label_x", 0), 1), "ly": round(r.get("label_y", 0), 1),
                  "mets": {m["bigg_id"]: m["coefficient"] for m in r.get("metabolites", [])},
                  "genes": [g.get("name") or g.get("bigg_id") for g in r.get("genes", [])],
                  "seg": [[s["from_node_id"], s["to_node_id"], pt(s.get("b1")), pt(s.get("b2"))]
                          for s in r["segments"].values()]}
                 for r in body["reactions"].values()]
    return {"canvas": body["canvas"], "nodes": nodes, "reactions": reactions,
            "text": [{"x": t["x"], "y": t["y"], "text": t["text"]} for t in body.get("text_labels", {}).values()]}


def _sig(a, digits=4):
    """Rounded to 4 significant digits, so a page of every tick stays small; 0 stays 0, and a tick not recorded
    (NaN, infinity) is None, never 0."""
    return [None if not np.isfinite(v) else 0 if v == 0 else float(f"{v:.{digits}g}") for v in a.tolist()]


def drawn_fluxes(rxn_ids, flux_t, mapping: dict, drawn: set) -> "tuple[dict, dict]":
    """Each drawn reaction the model has: its net flux at every tick (the model's reactions it is, added, each turned
    to the direction drawn), and those reactions ({id, dir, total}). A model reaction that matches several drawn ones
    counts toward the first only; a drawn reaction the model has none of is absent (it has no flux, not a zero one)."""
    of = {}
    for j, rid in enumerate(rxn_ids):
        hits = [(b, d) for b, d in mapping.get(rid, []) if b in drawn]
        if hits:
            of.setdefault(hits[0][0], []).append((j, hits[0][1], rid))
    total = np.nansum(np.abs(flux_t), axis=1)
    flux, members = {}, {}
    for b, js in of.items():
        net = np.zeros(flux_t.shape[1])
        for j, d, _ in js:
            net = net + d * flux_t[j].astype(np.float64)          # a tick one of them did not record: NaN, kept
        flux[b] = net
        members[b] = [{"id": rid, "dir": d, "total": float(total[j])} for j, d, rid in sorted(js, key=lambda x: -total[x[0]])]
    return flux, members


def get(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    if not spec:
        return h._json({"error": f"{h._model_name()} declares no metabolic maps"}, 404)
    if not run_view.MetabolismFluxes.available(run):
        return h._json({"error": "reaction fluxes not recorded for this run (requires Parquet output)"}, 404)
    try:
        k = int(qs.get("map") or 0)
        entry = spec["maps"][k]
    except (ValueError, IndexError):
        return h._json({"error": "map index out of range"}, 404)
    base = Path(spec["dir"])
    mapping = _read(base / spec["mapping"])
    drawing = _drawing(_read(base / entry["file"]))
    mf = h._flux_cache.get(run.name)
    if mf is None:
        mf = h._flux_cache[run.name] = run_view.MetabolismFluxes(run)
    drawn = {r["id"] for r in drawing["reactions"]}
    net, members = drawn_fluxes(mf.rxn_ids, mf.flux_t, mapping["reactions"], drawn)
    flux = {b: _sig(v) for b, v in net.items()}
    index = {rid: j for j, rid in enumerate(mf.rxn_ids)}
    on = {index[m["id"]] for ms in members.values() for m in ms}
    total = np.nansum(np.abs(mf.flux_t), axis=1)
    active = [j for j in range(len(mf.rxn_ids)) if total[j] > 0]
    off = sorted((j for j in active if j not in on), key=lambda j: -total[j])
    all_flux = float(total[active].sum()) or 1.0
    exchange = [{"id": m, "series": _sig(mf.ex_t[i].astype(np.float64))}
                for m, i in sorted(mf.ex_ids.items()) if np.nansum(np.abs(mf.ex_t[i])) > 0 or np.isnan(mf.ex_t[i]).all()]      # never recorded: said, not left out
    # a metabolite drawn on the map: the model's compound(s) it is, to open their pages
    met_of = {}
    for c, b in mapping["metabolites"].items():
        met_of.setdefault(b, []).append(c)
    return h._json({
        "run": run.name, "maps": [m["title"] for m in spec["maps"]], "map": k, "title": entry["title"],
        "label": spec.get("label"), "about": spec.get("about"),
        "source": spec.get("source"), "cite": spec.get("cite"), "matched": spec.get("matched"), "unit": spec.get("flux_unit", ""),
        "time": [float(t) for t in mf.row_time], "start_s": run.meta.get("start_time_s"), "drawing": drawing, "flux": flux, "members": members,
        "metabolites": {b: met_of[b] for b in {n["id"].rsplit("_", 1)[0] for n in drawing["nodes"].values()
                                               if n.get("id")} if b in met_of},
        "coverage": {"active": len(active), "on": len([j for j in on if total[j] > 0]),
                     # steps at which some flux was not recorded: the share above is of what was
                     **({"missing": gaps} if (gaps := int(np.isnan(mf.flux_t).any(axis=0).sum())) else {}),
                     "flux_on": float(total[[j for j in on if total[j] > 0]].sum()) / all_flux,
                     "drawn": len(drawn), "drawn_in_model": len(members)},
        "off": [{"id": mf.rxn_ids[j], "total": float(total[j]), "series": _sig(mf.flux_t[j].astype(np.float64))}
                for j in off[:OFF_LISTED]],
        "off_more": max(0, len(off) - OFF_LISTED),
        "exchange": exchange})
