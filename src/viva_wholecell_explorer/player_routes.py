"""The Cell player: a recorded run tick by tick, for the page that plays it.

GET /api/player?run=                 the run's verified ticks, the whole-cell quantities its model declares at each
                                     (as the whole-cell page reads them), what its chromosome records, its geometry
GET /api/player-frames?run=&i=&n=    the chromosome at ticks i .. i+n-1: where each fork and each listed thing
                                     (RNA polymerases, bound factors ...) sits, and the events of that tick
GET /api/player-focus?run=&id=       one protein followed through the run: its gene's units on the chromosome,
                                     and at every tick each step from gene to protein that the run recorded

What a model's chromosome records, and which quantities are its size, machinery and mass, come from its
whole-cell declaration (``CHROMOSOME``, ``CELL``): the viewer names no column of its own. Only the verified
ticks are served, each as recorded: nothing between two ticks is made up.
"""
from __future__ import annotations

import threading

import numpy as np

from viva_wholecell_explorer import run_view

MAX_FRAMES = 60                 # frames per request: a second or so of playing
_TABLES: dict = {}              # run name -> (row by time, {column: list array})
_LOCK = threading.Lock()


def _spec(h):
    from viva_wholecell_explorer_builders import whole_cell
    return whole_cell(h._family())


def _series(h, run, spec):
    cs = h._cell_cache.get(run.name)
    if cs is None:
        cs = h._cell_cache[run.name] = run_view.CellSeries(run, spec)
    return cs


def _columns(chrom: dict) -> list:
    out = []
    f = chrom.get("forks") or {}
    out += [c for c in (f.get("coordinate"), f.get("domain")) if c]
    for x in (chrom.get("layers") or []) + (chrom.get("events") or []):
        out += [c for c in (x.get("coordinate"), x.get("domain"), x.get("unit"), x.get("which")) if c]
    return list(dict.fromkeys(out))


def _rnd(a):
    return [None if not np.isfinite(v) else round(float(v), 6) for v in a]


def meta(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    if spec is None:
        return h._json({"error": f"{h._model_name()} declares no whole-cell quantities to play"}, 404)
    if not run_view.CellSeries.available(run):
        return h._json({"error": "this run kept no listener history to play (record it with parquet output)"}, 404)
    cs = _series(h, run, spec)
    chrom = spec.get("chromosome") or {}
    labels = {x["key"]: x["label"] for x in run_view.CellSeries.quantities(spec)}
    return h._json({
        "run": run.name, "time": _rnd(cs.time), "series": {k: _rnd(v) for k, v in cs.series.items()},
        "units": cs.units, "labels": labels,
        "panels": [{"title": p["title"], "unit": p.get("unit", ""), "keys": [x["key"] for x in p["series"]]}
                   for p in spec["panels"]],
        "cell": spec.get("cell") or {},
        "chromosome": {"forks": (chrom.get("forks") or {}).get("label"),
                       "layers": [{"key": x["key"], "label": x["label"]} for x in chrom.get("layers") or []],
                       "events": [{"key": x["key"], "label": x["label"], "about": x.get("about")} for x in chrom.get("events") or []],
                       "copied_fraction": chrom.get("copied_fraction"),
                       "origin": chrom.get("origin"), "terminus": chrom.get("terminus")},
        "replichores": h._replichores(run), "divided": bool(run.meta.get("divided"))})


def _table(run, chrom: dict):
    with _LOCK:
        hit = _TABLES.get(run.name)
    if hit is not None:
        return hit
    cols = _columns(chrom)
    if not cols:
        hit = ({}, {}, [])
    else:
        t = run_view.history_table(run, ["global_time"] + cols)
        have = [c for c in cols if c in t.column_names]
        row_of = {float(x): i for i, x in enumerate(t["global_time"].to_numpy())}
        hit = (row_of, {c: t[c].combine_chunks() for c in have}, [c for c in cols if c not in have])
    with _LOCK:
        _TABLES[run.name] = hit
    return hit


def _at(arrays, col, r):
    if not col or col not in arrays:
        return None
    v = arrays[col][r].as_py()
    return v if isinstance(v, list) else ([] if v is None else [v])


def frames(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    if spec is None or not run_view.CellSeries.available(run):
        return h._json({"error": "nothing to play for this run"}, 404)
    chrom = spec.get("chromosome") or {}
    cs = _series(h, run, spec)
    try:
        i0 = max(0, int(qs.get("i", 0)))
        n = max(1, min(MAX_FRAMES, int(qs.get("n", 1))))
    except ValueError:
        return h._json({"error": "i and n must be whole numbers"}, 400)
    row_of, arrays, missing = _table(run, chrom)
    f = chrom.get("forks") or {}
    out = []
    for i in range(i0, min(i0 + n, len(cs.time))):
        t = float(cs.time[i])
        r = row_of.get(t)
        fr: dict = {"i": i, "t": t}
        if r is None:                      # this tick's lists were not kept: said, never borrowed from another
            fr["not_recorded"] = True
            out.append(fr)
            continue
        c, d = _at(arrays, f.get("coordinate"), r), _at(arrays, f.get("domain"), r)
        if c is not None:
            fr["forks"] = {"c": c, "d": d if d is not None and len(d) == len(c) else None}
        fr["layers"] = {}
        for x in chrom.get("layers") or []:
            c, d = _at(arrays, x.get("coordinate"), r), _at(arrays, x.get("domain"), r)
            if c is not None:
                fr["layers"][x["key"]] = L = {"c": c, "d": d if d is not None and len(d) == len(c) else None}
                # which unit each is on, and which factor it is, when the model records them
                for k, col in (("u", x.get("unit")), ("w", x.get("which"))):
                    v = _at(arrays, col, r)
                    if v is not None and len(v) == len(c):
                        L[k] = v
        fr["events"] = {}
        for x in chrom.get("events") or []:
            c = _at(arrays, x.get("coordinate"), r)
            if c is not None:
                fr["events"][x["key"]] = c
        out.append(fr)
    return h._json({"run": run.name, "frames": out, "not_recorded": missing})


# --------------------------------------------------------------------------- #
# one protein, followed
# --------------------------------------------------------------------------- #

_FOCUS: dict = {}               # (run name, protein id) -> the answer


def _ticks_of(series, idx, key, i):
    """One entity's values of a per-tick quantity at the player's ticks; None where the tick did not record it
    (never 0), and None for the whole when the run did not record the quantity at all."""
    if series is None or key not in series.a or i is None or i < 0:
        return None
    s, have = series._series(key, i)
    s, have = s[idx], have[idx]
    return [round(float(v), 6) if ok else None for v, ok in zip(s, have)]


def _protein(h, reg, series, run, idx, eid):
    """One protein from its gene, at the player's ticks (idx: their rows in run.times): its gene's units, the
    factors with an effect on them, and each step the run recorded (the rest named as not recorded)."""
    from viva_wholecell_explorer import regulation as regm
    from viva_wholecell_explorer.regulation import base_of
    r = regm._resolve(reg, eid)
    m = reg["monomers"][eid]
    c = m["cistron"]
    cc = reg["cistrons"][c]
    tus = r["tus"]

    def tu_sum(k):
        per = [_ticks_of(series, idx, k, u) for u in tus]
        if not per or any(p is None for p in per):
            return None
        return [None if any(p[j] is None for p in per) else sum(p[j] for p in per) for j in range(len(idx))]

    # the protein, every copy and its free copies, after each tick (verified counts)
    total, _ = series.protein_total(eid)
    free = np.zeros(len(total))
    have_free = False
    for sid, k in reg["membership"].get(eid, []):
        if base_of(sid) == eid:
            x = run.bulk_counts(sid)
            if x is not None and k:
                free += k * np.asarray(x[:len(total)], float)
                have_free = True
    steps = [
        {"key": "copies", "label": "gene copies", "kind": "count", "v": _ticks_of(series, idx, "c_copies", c)},
        {"key": "promoters", "label": "promoters of its units", "kind": "count", "v": tu_sum("copies")},
        {"key": "starts", "label": "transcription starts", "kind": "event", "v": _ticks_of(series, idx, "c_init", c)},
        {"key": "mrna", "label": "mRNA", "kind": "count", "v": _ticks_of(series, idx, "mrna", cc["mrna_pos"])},
        {"key": "mrna_full", "label": "finished mRNA", "kind": "count", "v": _ticks_of(series, idx, "c_full", cc["mrna_pos"])},
        {"key": "mrna_partial", "label": "mRNA being made", "kind": "count",
         "v": _ticks_of(series, idx, "c_partial", cc["mrna_pos"])},
        {"key": "tl_starts", "label": "translation starts", "kind": "event", "v": _ticks_of(series, idx, "p_init", m["index"])},
        {"key": "ribosomes", "label": "ribosomes making it", "kind": "count", "v": _ticks_of(series, idx, "p_ribo", m["index"])},
        {"key": "protein", "label": "protein", "kind": "count", "v": _at_rows(total, idx) if len(total) else None},
        {"key": "protein_free", "label": "free", "kind": "count", "v": _at_rows(free, idx) if have_free else None},
    ]
    entry = h.index.entries.get(eid) or {}
    gene = (entry.get("gene") or {}).get("symbol") or cc["gene_id"]
    return {
        "id": eid, "name": entry.get("short") or entry.get("name") or eid, "gene": gene,
        "units": [{"index": u, "id": reg["tus"][u]["id"], "coordinate": reg["tus"][u]["coordinate"],
                   "forward": reg["tus"][u]["forward"], "length": reg["tus"][u]["length"], "gene": gene} for u in tus],
        "factors": {str(tf["index"]): {"id": tf["id"], "gene": tf["gene"]} for tf in reg["tfs"]
                    if any(x["tf"] == tf["index"] for u in tus for x in reg["tus"][u]["tfs"])},
        "steps": [s for s in steps if s["v"] is not None],
        "not_recorded": [s["label"] for s in steps if s["v"] is None],
        "free": free if have_free else None,
    }


def _at_rows(a, idx):
    return [round(float(a[j]), 6) if j < len(a) else None for j in idx]


def focus(h, qs):
    """A protein followed from its gene: the units its gene is on (where, which way, how long), and at each of
    the player's ticks the gene's copies, its units' promoters, the initiations of its gene, its mRNA (finished
    and being made), the ribosomes making it and their initiations, and the protein, free and in all. Each step
    the run did not record is left out, and said; a tick a step was not recorded at is None.

    A complex is followed through its protein subunits: each subunit as a protein above (with how many the
    complex holds), and the complex itself after each tick -- every copy, its free copies, and how many more its
    free subunits could still make (the scarcest subunit, for its share, sets it)."""
    from viva_wholecell_explorer import regulation as regm
    from viva_wholecell_explorer.regulation import base_of
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    if h.regulation is None:
        return h._json({"error": f"{h._model_name()} gives no table of genes, their units and proteins to follow"}, 404)
    eid = qs.get("id", "")
    key = (run.name, eid)
    if key in _FOCUS:
        return h._json(_FOCUS[key])
    reg = h.regulation()
    r = regm._resolve(reg, eid)
    entry = h.index.entries.get(eid) or {}
    if not (r["monomer"] or r["subunits"]):
        return h._json({"error": f"{entry.get('short') or eid} is not a protein the model makes from a gene, or a "
                                 "complex of such proteins: pick a protein or a complex to follow"}, 404)
    spec = _spec(h)
    if spec is None or not run_view.CellSeries.available(run):
        return h._json({"error": "nothing to play for this run"}, 404)
    cs = _series(h, run, spec)
    pos = {float(t): k for k, t in enumerate(run.times)}
    idx = np.array([pos[float(t)] for t in cs.time], dtype=int)
    try:
        series = h._series_of(run) or regm.ExpressionSeries(run, reg, counts_only=True)
    except Exception as exc:                                    # noqa: BLE001 -- said on the page
        return h._json({"error": f"could not read the run's expression: {type(exc).__name__}: {exc}"}, 500)
    if r["monomer"]:
        out = _protein(h, reg, series, run, idx, eid)
        out.pop("free")
        out.update(kind="protein", run=run.name)
        _FOCUS[key] = out
        return h._json(out)
    # a complex: each protein subunit, then the complex itself
    subs = []
    for x in r["subunits"]:
        if x["monomer"] not in reg["monomers"]:
            continue
        p = _protein(h, reg, series, run, idx, x["monomer"])
        p["n"] = x["n"]
        subs.append(p)
    got = series.complex_total(eid)
    steps = []
    if got is not None:
        total, _ = got
        free = np.zeros(len(total))
        have_free = False
        for sid, k in reg["complex_membership"].get(eid, []):
            if base_of(sid) == eid:
                xb = run.bulk_counts(sid)
                if xb is not None and k:
                    free += k * np.asarray(xb[:len(total)], float)
                    have_free = True
        steps.append({"key": "protein", "label": "complex", "kind": "count", "v": _at_rows(total, idx) if len(total) else None})
        steps.append({"key": "protein_free", "label": "free", "kind": "count",
                      "v": _at_rows(free, idx) if have_free else None})
    # how many more its free subunits could make: the fewest whole complexes any subunit's free copies allow
    if subs and all(p["free"] is not None for p in subs):
        n = min(len(p["free"]) for p in subs)
        can = np.min(np.stack([np.floor(p["free"][:n] / max(p["n"], 1e-9)) for p in subs]), axis=0)
        steps.append({"key": "could_make", "label": "could still make", "kind": "count", "v": _at_rows(can, idx)})
    for p in subs:
        p.pop("free")
    out = {
        "kind": "complex", "id": eid, "name": entry.get("short") or entry.get("name") or eid, "gene": None, "run": run.name,
        "subunits": subs,
        "units": [u for p in subs for u in p["units"]],
        "factors": {k: v for p in subs for k, v in p["factors"].items()},
        "steps": [s for s in steps if s["v"] is not None],
        "not_recorded": ([] if got is not None else ["the complex's own copies (the model does not say where they are)"])
                        + [x["label"] for x in steps if x["v"] is None],
        "no_subunits": [x["monomer"] for x in r["subunits"] if x["monomer"] not in reg["monomers"]],
    }
    _FOCUS[key] = out
    return h._json(out)
