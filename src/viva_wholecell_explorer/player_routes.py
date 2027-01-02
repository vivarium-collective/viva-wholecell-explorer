"""The Cell player: a recorded run tick by tick, for the page that plays it.

GET /api/player?run=                 the run's verified ticks, the whole-cell quantities its model declares at each
                                     (as the whole-cell page reads them), what its chromosome records, its geometry
GET /api/player-frames?run=&i=&n=    the chromosome at ticks i .. i+n-1: where each fork and each listed thing
                                     (RNA polymerases, bound factors ...) sits, and the events of that tick
                      [&with=key]    and every binding site of that process, with what is on it (a "sites" picture)
GET /api/player-focus?run=&id=       one protein followed through the run: its gene's units on the chromosome,
                                     and at every tick each step from gene to protein that the run recorded

What a model's chromosome records, and which quantities are its size, machinery and mass, come from its
whole-cell declaration (``CHROMOSOME``, ``CELL``): the viewer names no column of its own. Only the verified
ticks are served, each as recorded: nothing between two ticks is made up.
"""
from __future__ import annotations

import threading

import numpy as np

from viva_wholecell_explorer import polymerases, run_view

MAX_FRAMES = 60                 # frames per request: a second or so of playing
_TABLES: dict = {}              # run name -> (row by time, {column: list array})
_LOCK = threading.Lock()


def _spec(h):
    from viva_wholecell_explorer import units
    return units.spec_for(h)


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
    return [None if not np.isfinite(v) else run_view.sent(v) for v in a]


def meta(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    if spec is None:
        return h._json({"error": f"{h._model_name()}: no whole-cell quantities declared"}, 404)
    if not run_view.CellSeries.available(run):
        return h._json({"error": "no listener time series recorded for this run (requires Parquet output)"}, 404)
    cs = _series(h, run, spec)
    chrom = spec.get("chromosome") or {}
    panels = run_view.panels_said(spec["panels"], cs.series, getattr(cs, "no_unit", []))
    labels = {x["key"]: x["label"] for x in run_view.CellSeries.quantities(dict(spec, panels=panels))}
    return h._json({
        "run": run.name, "time": _rnd(cs.time), "series": {k: _rnd(v) for k, v in cs.series.items()},
        "start_s": run.meta.get("start_time_s"),       # its birth, where recorded
        "units": cs.units, "labels": labels,
        "panels": [{"title": p["title"], "unit": p.get("unit", ""), "no_unit": p["no_unit"], "keys": [x["key"] for x in p["series"]]}
                   for p in panels if p.get("player", True)],      # a panel can be for the Run page only
        "cell": spec.get("cell") or {},
        # each with its label and, where the model gives one, a short form for the card's one-line key
        "chromosome": {"forks": (chrom.get("forks") or {}).get("label"),
                       "forks_short": (chrom.get("forks") or {}).get("short"),
                       "layers": [{"key": x["key"], "label": x["label"], "short": x.get("short")} for x in chrom.get("layers") or []],
                       "events": [{"key": x["key"], "label": x["label"], "short": x.get("short"), "about": x.get("about")}
                                  for x in chrom.get("events") or []],
                       "copied_fraction": chrom.get("copied_fraction"),
                       # how far the two copies have moved apart (0 to 1), where the model records it
                       "segregated_fraction": chrom.get("segregated_fraction"),
                       "origin": chrom.get("origin"), "terminus": chrom.get("terminus")},
        # where the origin is on the genome, when the model says: a place is then given in the genome's own numbering too
        "genome": h._model_facts(run).get("genome"),
        "replichores": h._replichores(run), "divided": bool(run.meta.get("divided")),
        "ends": getattr(run, "ends", None),
        # what the Process card can draw (the model's own list)
        "processes": [{"key": p["key"], "label": p["label"], "picture": p["picture"]} for p in spec.get("processes") or []]})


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


_TREES: dict = {}               # run name -> {copy: its parent copy}


def _copy_tree(run, chrom: dict) -> dict:
    """The family tree of the run's chromosome copies (domains): each copy's parent, the copy it was made from.
    Read where the run kept it (the model's own list of each copy's two children, ``chrom["tree"]``); else worked out
    from the run's history, in time order: a copy that starts having forks starts a round of replication, and the
    model numbers a round's new copies on from the highest copy number there has been, in pairs, in the order of their
    parents. A copy already being copied at the first tick: its pair is the two lowest-numbered copies above it seen
    before any new round starts (not simply the next numbers: a copy's sibling can have gone to the other daughter
    cell). Copy numbers never repeat, so one map holds for the whole run."""
    with _LOCK:
        hit = _TREES.get(run.name)
    if hit is not None:
        return hit
    f = chrom.get("forks") or {}
    T = chrom.get("tree") or {}
    lay = [x.get("domain") for x in (chrom.get("layers") or []) if x.get("domain")]
    cols = [c for c in [f.get("domain"), *lay, T.get("domains"), T.get("children"), T.get("live")] if c]
    parent: dict = {}
    if f.get("domain"):
        t = run_view.history_table(run, ["global_time", *cols])
        have = set(t.column_names)
        get = lambda c, r: (t[c][r].as_py() if c in have else None) or []      # noqa: E731
        # the starting state: the copies seen until a new round starts (forks on a copy that had none at the first tick)
        first_fd = set(get(f["domain"], 0)) if len(t) else set()
        start = set(first_fd)
        for r in range(len(t)):
            fd = set(get(f["domain"], r))
            if fd - first_fd:
                break
            start |= fd.union(*(set(get(c, r)) for c in lay))
        top, prev = -1, set()
        for r in range(len(t)):
            fd = set(get(f["domain"], r))
            seen = set(fd).union(*(set(get(c, r)) for c in lay))
            # where the run kept the model's own list: exact
            if T.get("children") in have and t[T["children"]][r].as_py() is not None:
                live = get(T.get("live"), r) if T.get("live") in have else None
                doms_r, kids_r = get(T["domains"], r), get(T["children"], r)
                lined_up = len(doms_r) == len(kids_r) and (live is None or len(live) == len(doms_r))
                for j, (dm, ch) in enumerate(zip(doms_r, kids_r) if lined_up else []):   # lists that do not line up: not read
                    if (live is None or live[j]) and ch and min(ch) >= 0:
                        for k in ch:
                            parent.setdefault(int(k), int(dm))
            # copies starting a round now: a new pair each, numbered on from the highest there has been
            has_kids = set(parent.values())
            starting = sorted(d for d in fd if d not in has_kids and (r == 0 or d not in prev))
            for d in starting:
                taken = set(parent)
                pool = sorted(x for x in start if x > d and x not in taken) if r == 0 else []
                kids = pool[:2] if len(pool) >= 2 else [max(top, d, max(parent, default=-1)) + 1 + k for k in (0, 1)]
                for k in kids:
                    parent.setdefault(k, d)
                top = max(top, *kids)
            top = max(top, *seen) if seen else top
            prev = fd
    with _LOCK:
        _TREES[run.name] = parent
    return parent


def _at(arrays, col, r):
    if not col or col not in arrays:
        return None
    v = arrays[col][r].as_py()
    return v if isinstance(v, list) else ([] if v is None else [v])


def _listed_in_full(listed, count) -> bool:
    """Whether a tick's list is the whole of what it lists: as long as the count the model declares for it, when it
    declares one and that count was recorded at the tick. A list shorter or longer than the count was not written
    for that tick (a listener's default before it first runs), and is not drawn as if it were."""
    if count is None:
        return True
    try:
        n = float(count)
    except (TypeError, ValueError):
        return True
    return n != n or round(n) == len(listed)         # a count not recorded (NaN) cannot say otherwise


def frames(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    if spec is None or not run_view.CellSeries.available(run):
        return h._json({"error": "no whole-cell time series recorded for this run"}, 404)
    chrom = spec.get("chromosome") or {}
    cs = _series(h, run, spec)
    try:
        i0 = max(0, int(qs.get("i", 0)))
        n = max(1, min(MAX_FRAMES, int(qs.get("n", 1))))
    except ValueError:
        return h._json({"error": "frame index (i) and frame count (n) must be integers"}, 400)
    row_of, arrays, missing = _table(run, chrom)
    found = polymerases.of_run(h, run, chrom)
    f = chrom.get("forks") or {}
    P = _process(h, qs.get("with", ""))
    S = _site_lists(run, P) if P and P["picture"] == "sites" else None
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
            cnt = cs.series.get(x["count"]) if x.get("count") else None
            if c is not None and not _listed_in_full(c, cnt[i] if cnt is not None else None):
                fr.setdefault("unlisted", []).append(x["key"])     # said on the page as not recorded at this tick
                continue
            if c is not None:
                fr["layers"][x["key"]] = L = {"c": c, "d": d if d is not None and len(d) == len(c) else None}
                # which unit each is on, and which factor it is, when the model records them
                for k, col in (("u", x.get("unit")), ("w", x.get("which"))):
                    v = _at(arrays, col, r)
                    if v is not None and len(v) == len(c):
                        L[k] = v
                if x.get("initiations") and "u" not in L:       # which unit each polymerase is on, worked out
                    u = polymerases.units_at(found, t, len(c))
                    if u is not None:
                        L["u"] = u
        # the copies' family tree, for the copies there are at this tick (and the new copies of those being copied)
        tree = _copy_tree(run, chrom)
        if tree:
            there = set((fr.get("forks") or {}).get("d") or []).union(*(set(L.get("d") or []) for L in fr["layers"].values()))
            there |= {k for k, p in tree.items() if p in there}
            fr["tree"] = {str(k): p for k, p in tree.items() if k in there}
        fr["events"] = {}
        for x in chrom.get("events") or []:
            c = _at(arrays, x.get("coordinate"), r)
            if c is not None:
                fr["events"][x["key"]] = c
        k = S["row_of"].get(t) if S else None
        if k is not None and S["listed"][k]:
            a, b = S["off"][k], S["off"][k + 1]
            fr["sites"] = {q: S[q][a:b].tolist() for q in ("coordinate", "domain", "pool", "form")}
        out.append(fr)
    return h._json({"run": run.name, "frames": out, "not_recorded": missing})


# --------------------------------------------------------------------------- #
# each molecule on its own: the followed units' transcripts, their polymerases and ribosomes
# --------------------------------------------------------------------------- #

_MOLECULES: dict = {}           # (run name, units) -> {tick: frame}, or {"why": ...}


def _lists(batch, name):
    """One list column of a record batch as flat values and row offsets (row r is values[o[r]:o[r+1]]), and which
    rows hold no list at all: without making a Python object of every element."""
    import numpy as np
    col = batch.column(batch.schema.get_field_index(name))
    off = col.offsets.to_numpy()
    vals = col.flatten().to_numpy(zero_copy_only=False)
    return vals, off - off[0], np.asarray(col.is_null().to_numpy(zero_copy_only=False), bool)


def _molecule_frames(run, pm: dict, units: set, row_of: dict) -> dict:
    """Every tick of the run, read once: the live transcripts of these units, the polymerases making them, and the
    ribosomes on them, each kind kept only where its live rows number exactly the count the run records of it
    that tick (else the tick says it is unlisted for that kind, never another tick's or a guess)."""
    import numpy as np
    K = pm["kinds"]
    cols = ["global_time"] + [c for k in K.values() for c in (k["live"], k["count"], *k["fields"].values())]
    unit_list = np.asarray(sorted(units), np.int64)
    out, seen = {}, False
    for b in run_view.history_batches(run, cols):
        have = set(b.schema.names)
        if not all(K[k]["live"] in have and K[k]["count"] in have and all(c in have for c in K[k]["fields"].values())
                   for k in ("rna", "rnap", "ribosome")):
            continue
        seen = True
        times = b.column(b.schema.get_field_index("global_time")).to_numpy(zero_copy_only=False)
        L = {k: _lists(b, K[k]["live"]) for k in K}
        N = {k: b.column(b.schema.get_field_index(K[k]["count"])).to_numpy(zero_copy_only=False) for k in K}
        F = {k: {f: _lists(b, c)[0] for f, c in K[k]["fields"].items()} for k in K}
        for r, t in enumerate(times):
            i = row_of.get(float(t))
            if i is None:
                continue
            fr, rows = {"i": i}, {}
            for k in K:
                vals, off, null = L[k]
                live = np.asarray(vals[off[r]:off[r + 1]], bool)
                n = N[k][r]
                ok = not null[r] and n == n and int(np.count_nonzero(live)) == int(n)
                rows[k] = off[r] + np.nonzero(live)[0] if ok else None
            if any(v is None for v in rows.values()):
                fr["unlisted"] = [k for k, v in rows.items() if v is None]
                out[i] = fr
                continue
            R, P, B = (F[k] for k in ("rna", "rnap", "ribosome"))
            rr = rows["rna"][np.isin(R["unit"][rows["rna"]], unit_list)]
            pol = {int(x): j for j, x in zip(rows["rnap"], P["id"][rows["rnap"]])}
            # ids as strings: they are 64-bit, beyond what a page's numbers hold exactly (two would read as one)
            fr["rna"] = []
            for j in rr:
                fin, q = bool(R["finished"][j]), pol.get(int(R["polymerase"][j]))
                fr["rna"].append([str(int(R["id"][j])), int(R["unit"][j]), int(R["length"][j]), fin, bool(R["translatable"][j]),
                                  *([int(P["coordinate"][q]), int(P["domain"][q])] if not fin and q is not None else [None, None])])
            ids = R["id"][rr]
            bb = rows["ribosome"][np.isin(B["mrna"][rows["ribosome"]], ids)]
            fr["ribo"] = [[str(int(B["mrna"][j])), int(B["protein"][j]), int(B["position"][j])] for j in bb]
            out[i] = fr
    return out if seen else {"why": "per-molecule output not recorded (record the run with per-molecule output)"}


def molecules(h, qs):
    """``/api/player-molecules?run=&units=3,17&i=&n=``: each molecule on its own, at the player's ticks i..i+n, for
    the followed units (their indices in the model's units): every live transcript of them (id, unit, length in nt,
    finished, translatable, and for one still being made its polymerase's coordinate and chromosome copy), and every
    ribosome on them (the transcript it is on, the protein it is making, its position on the transcript in nt).
    Transcript ids are strings: they are 64-bit integers, which a page's numbers would round together.
    ``recorded``: whether the run kept them at all."""
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    spec = _spec(h)
    pm = (spec or {}).get("per_molecule")
    if not pm:
        return h._json({"run": run.name, "recorded": False, "why": "per-molecule output not declared by this model"})
    try:
        units = frozenset(int(x) for x in (qs.get("units") or "").split(",") if x != "")
        i0 = max(0, int(qs.get("i", 0)))
        n = max(1, min(MAX_FRAMES, int(qs.get("n", 1))))
    except ValueError:
        return h._json({"error": "transcription unit indices (units), frame index (i) and frame count (n) must be integers"}, 400)
    cs = _series(h, run, spec)
    key = (run.name, units)
    with _LOCK:
        hit = _MOLECULES.get(key)
    if hit is None:
        row_of = {float(t): i for i, t in enumerate(cs.time)}
        hit = _molecule_frames(run, pm, set(units), row_of)
        with _LOCK:
            _MOLECULES[key] = hit
    if "why" in hit:
        return h._json({"run": run.name, "recorded": False, "why": hit["why"]})
    frames = [hit.get(i, {"i": i, "not_recorded": True}) for i in range(i0, min(i0 + n, len(cs.time)))]
    # the proteins the ribosomes in these frames are making: their ids and gene names, by their index in the model
    reg = h.regulation()
    by_index = {m["index"]: mid for mid, m in reg["monomers"].items()}
    made = sorted({x[1] for f in frames for x in f.get("ribo") or []})
    proteins = {}
    for k in made:
        mid = by_index.get(k)
        if mid is None:
            continue
        entry = h.index.entries.get(mid) or {}
        cc = reg["cistrons"][reg["monomers"][mid]["cistron"]]
        proteins[str(k)] = {"id": mid, "name": entry.get("short") or entry.get("name") or mid,
                            "gene": (entry.get("gene") or {}).get("symbol") or cc.get("gene_id")}
    return h._json({"run": run.name, "recorded": True, "frames": frames, "proteins": proteins})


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
    return [run_view.sent(v) if ok else None for v, ok in zip(s, have)]


_POLYSOMES: dict = {}           # (run name, units) -> {unit: [per player tick: ribosomes on each finished transcript]}


def _polysomes(run, series, units, idx):
    """The ribosomes on each full-length, translatable transcript of these units after each of the player's ticks
    (idx: their rows in run.times), as the translation deriver lists them (one count per transcript: ribosomes
    making any gene on it); None for a tick that listed none of the run's transcripts, and {} for a run without
    the lists. Read once per run and units."""
    import numpy as np
    key = (run.name, tuple(sorted(units)))
    with _LOCK:
        hit = _POLYSOMES.get(key)
    if hit is not None:
        return hit
    cols = getattr(series, "POLYSOME", None)
    out: dict = {}
    if cols:
        tick_of = {float(run.times[r]): j for j, r in enumerate(idx)}
        want = np.asarray(sorted(units), np.int64)
        per = {u: [None] * len(idx) for u in units}
        for b in run_view.history_batches(run, ["global_time", *cols]):
            if not all(c in b.schema.names for c in cols):
                continue
            t = b.column(b.schema.get_field_index("global_time")).to_numpy(zero_copy_only=False)
            tus, off, null = _lists(b, cols[0])
            nr, off2, null2 = _lists(b, cols[1])
            for r, gt in enumerate(t):
                j = tick_of.get(float(gt))
                if j is None or null[r] or null2[r] or off[r + 1] - off[r] != off2[r + 1] - off2[r]:
                    continue
                u_r, n_r = tus[off[r]:off[r + 1]], nr[off2[r]:off2[r + 1]]
                m = np.isin(u_r, want)
                for u in units:
                    per[u][j] = []
                for u, n in zip(u_r[m], n_r[m]):
                    per[int(u)][j].append(int(n))
        out = per if any(v is not None for p in per.values() for v in p) else {}
    with _LOCK:
        _POLYSOMES[key] = out
    return out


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
    free = _free(run, eid, reg["membership"].get(eid, []), None if total is None else len(total))
    steps = [
        {"key": "copies", "label": "gene copy number", "kind": "count", "v": _ticks_of(series, idx, "c_copies", c)},
        {"key": "promoters", "label": "promoters of its units", "kind": "count", "v": tu_sum("copies")},
        {"key": "starts", "label": "transcription initiations", "kind": "event", "v": _ticks_of(series, idx, "c_init", c)},
        {"key": "mrna", "label": "mRNA", "kind": "count", "v": _ticks_of(series, idx, "mrna", cc["mrna_pos"])},
        {"key": "mrna_full", "label": "full-length mRNA", "kind": "count", "v": _ticks_of(series, idx, "c_full", cc["mrna_pos"])},
        {"key": "mrna_partial", "label": "nascent mRNA", "kind": "count",
         "v": _ticks_of(series, idx, "c_partial", cc["mrna_pos"])},
        {"key": "mrna_degraded", "label": "mRNA degraded", "kind": "event", "v": _ticks_of(series, idx, "c_degraded", c)},
        {"key": "cut_short", "label": "transcripts of its units terminated prematurely", "kind": "event", "v": tu_sum("cut_short")},
        {"key": "tl_starts", "label": "translation initiations", "kind": "event", "v": _ticks_of(series, idx, "p_init", m["index"])},
        {"key": "ribosomes", "label": "translating ribosomes", "kind": "count", "v": _ticks_of(series, idx, "p_ribo", m["index"])},
        {"key": "ribosomes_partial", "label": "of which on nascent mRNA", "kind": "count",
         "v": _ticks_of(series, idx, "p_ribo_partial", m["index"])},
        {"key": "protein", "label": "protein", "kind": "count", "v": _at_rows(total, idx) if total is not None and len(total) else None},
        {"key": "protein_free", "label": "free", "kind": "count", "v": _at_rows(free, idx) if free is not None else None},
    ]
    entry = h.index.entries.get(eid) or {}
    gene = (entry.get("gene") or {}).get("symbol") or cc["gene_id"]
    place = _gene_at(h, cc)
    poly = _polysomes(run, series, tus, idx)
    return {
        "id": eid, "name": entry.get("short") or entry.get("name") or eid, "gene": gene, "where": _where(h, eid),
        "units": [{"index": u, "id": reg["tus"][u]["id"], "coordinate": reg["tus"][u]["coordinate"],
                   "forward": reg["tus"][u]["forward"], "length": reg["tus"][u]["length"], "gene": gene, "gene_at": place,
                   # this unit's own transcription starts, and its transcripts cut short by a fork, each tick
                   "starts": _ticks_of(series, idx, "init", u), "cut_short": _ticks_of(series, idx, "cut_short", u),
                   # on which chromosome copy each of them was, where the run's records tell (polymerases.py)
                   "starts_on": polymerases.starts_of(_found(h, run), u, [run.times[j] for j in idx]),
                   # the ribosomes on each of its finished transcripts, each tick (making any gene on them)
                   "polysomes": poly.get(u)}
                  for u in tus],
        "factors": {str(tf["index"]): {"id": tf["id"], "gene": tf["gene"]} for tf in reg["tfs"]
                    if any(x["tf"] == tf["index"] for u in tus for x in reg["tus"][u]["tfs"])},
        "steps": [s for s in steps if s["v"] is not None],
        "not_recorded": [s["label"] + (_lacking(series, eid) if s["key"] == "protein" else "") for s in steps if s["v"] is None],
        "free": free,
    }


def _rna(h, reg, series, run, idx, eid, c):
    """An RNA gene (not an mRNA) at the player's ticks: its gene's units and their factors, and each step the run
    recorded -- its copies, promoters and transcription starts; for an rRNA the transcripts still being made; each tick's
    RNA made mature (cut out of its precursor) and degraded; its RNA, in all, free and (a tRNA) charged."""
    from viva_wholecell_explorer.regulation import base_of
    cc = reg["cistrons"][c]
    tus = cc["tus"]

    def tu_sum(k):
        per = [_ticks_of(series, idx, k, u) for u in tus]
        if not per or any(p is None for p in per):
            return None
        return [None if any(p[j] is None for p in per) else sum(p[j] for p in per) for j in range(len(idx))]

    got = series.rna_total(cc["id"])
    total = free = charged = None
    if got is not None:
        tot, _ = got
        total = _at_rows(tot, idx) if tot is not None and len(tot) else None
        charged_sid = (reg.get("rna_charged") or {}).get(cc["id"])    # a tRNA's charged form, as the model names it
        at, upto = reg["rna_membership"][cc["id"]], None if tot is None else len(tot)
        own, chg = _free(run, cc["id"], at, upto), _summed(run, [x for x in at if x[0] == charged_sid], upto)
        free, charged = (None if x is None else _at_rows(x, idx) for x in (own, chg))
    steps = [
        {"key": "copies", "label": "gene copy number", "kind": "count", "v": _ticks_of(series, idx, "c_copies", c)},
        {"key": "promoters", "label": "promoters of its units", "kind": "count", "v": tu_sum("copies")},
        {"key": "starts", "label": "transcription initiations", "kind": "event", "v": _ticks_of(series, idx, "c_init", c)},
        {"key": "being_made", "label": "nascent", "kind": "count",
         "v": _ticks_of(series, idx, "rrna_cis", cc.get("rrna_pos", -1)) if cc.get("is_rRNA") else None},
        {"key": "made_mature", "label": "matured", "kind": "event", "v": _ticks_of(series, idx, "matured", cc.get("mature_pos", -1))},
        {"key": "degraded", "label": "degraded", "kind": "event", "v": _ticks_of(series, idx, "c_degraded", c)},
        {"key": "cut_short", "label": "transcripts of its units terminated prematurely", "kind": "event", "v": tu_sum("cut_short")},
        {"key": "rna", "label": "RNA", "kind": "count", "v": total},
        {"key": "rna_free", "label": "free", "kind": "count", "v": free},
        {"key": "rna_charged", "label": "aminoacylated", "kind": "count", "v": charged},
    ]
    entry = h.index.entries.get(eid) or {}
    gene = (entry.get("gene") or {}).get("symbol") or cc["gene_id"]
    place = _gene_at(h, cc)
    rna_kind = "rRNA" if cc.get("is_rRNA") else "tRNA" if (reg.get("rna_charged") or {}).get(cc["id"]) else "RNA"
    labels = {"being_made": "nascent", "made_mature": "matured", "degraded": "degraded"}
    return {
        "id": eid, "name": entry.get("short") or entry.get("name") or eid, "gene": gene, "rna_kind": rna_kind,
        "units": [{"index": u, "id": reg["tus"][u]["id"], "coordinate": reg["tus"][u]["coordinate"],
                   "forward": reg["tus"][u]["forward"], "length": reg["tus"][u]["length"], "gene": gene, "gene_at": place,
                   # this unit's own transcription starts, and its transcripts cut short by a fork, each tick
                   "starts": _ticks_of(series, idx, "init", u), "cut_short": _ticks_of(series, idx, "cut_short", u),
                   # on which chromosome copy each of them was, where the run's records tell (polymerases.py)
                   "starts_on": polymerases.starts_of(_found(h, run), u, [run.times[j] for j in idx])}
                  for u in tus],
        "factors": {str(tf["index"]): {"id": tf["id"], "gene": tf["gene"]} for tf in reg["tfs"]
                    if any(x["tf"] == tf["index"] for u in tus for x in reg["tus"][u]["tfs"])},
        "steps": [x for x in steps if x["v"] is not None],
        # what the run (or the model table) does not record for it; a step that does not apply (being made, for an
        # RNA other than an rRNA, which the run does not count; charged, for an RNA that is not a tRNA) is not listed
        "not_recorded": [x["label"] + (_lacking(series, cc["id"]) if x["key"] == "rna" else "")
                         for x in steps if x["v"] is None and x["key"] not in ("rna_charged",)
                         and not (x["key"] == "being_made" and not cc.get("is_rRNA"))
                         and not (x["key"] == "made_mature" and cc.get("mature_pos", -1) < 0)],
        "not_counted": [] if cc.get("is_rRNA") else ["nascent transcripts (recorded for mRNAs and rRNAs only)"],
        "labels": labels,
    }


def _found(h, run):
    return polymerases.of_run(h, run, (_spec(h) or {}).get("chromosome") or {})


def _where(h, eid) -> list:
    """The compartments the model puts a molecule in (its species' tags, from its name index), each once, in order:
    where the Cell player draws its copies."""
    seen, out = set(), []
    for c in (h.index.entries.get(eid) or {}).get("compartments") or []:
        if c["tag"] not in seen:
            seen.add(c["tag"])
            out.append({"tag": c["tag"], "label": c.get("label") or c["tag"]})
    return out


def _summed(run, members, upto=None) -> "np.ndarray | None":
    """Copies in all of these ([(species, copies in each)]), at each tick; None when the run has no count of one."""
    got = [(k, run.bulk_counts(s)) for s, k in members if k]
    if not got or any(x is None for _, x in got):
        return None
    return sum(k * np.asarray(x[:upto], float) for k, x in got)


def _free(run, eid, membership, upto=None) -> "np.ndarray | None":
    """A molecule's free copies, in every compartment it is in."""
    from viva_wholecell_explorer.regulation import base_of
    return _summed(run, [x for x in membership if base_of(x[0]) == eid], upto)


def _lacking(series, eid) -> str:
    """After the name of a total that is not given: which of the places its copies can be were not counted."""
    return f" ({'; '.join(x['where'] + ' ' + x['why'] for x in missing)})" if (missing := series.not_counted(eid)) else ""


def _at_rows(a, idx):
    return [run_view.sent(a[j]) if j < len(a) else None for j in idx]


def _other_build(h, run) -> bool:
    """The run kept its listeners (so it recorded the gene-level steps), but with a model build whose layout is not
    known to be this one's (h._same_layout): they are not read, and the page says why."""
    from viva_wholecell_explorer import regulation as regm
    return not h._same_layout(run) and regm.ExpressionSeries.available(run)


def _gene_at(h, cistron) -> "dict | None":
    """A gene's own place, as the model gives it: ``start`` (its first base transcribed, bp from the origin), ``length`` and
    ``forward``. None where the model does not say."""
    g = ((h._rna_roles() or {}).get("cistrons") or {}).get(cistron["id"]) or cistron.get("geometry")
    return {k: g[k] for k in ("start", "length", "forward")} if g and g.get("start") is not None else None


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
        return h._json({"error": f"{h._model_name()}: no gene, transcription-unit and protein table available"}, 404)
    eid = qs.get("id", "")
    key = (run.name, eid)
    if key in _FOCUS:
        return h._json(_FOCUS[key])
    reg = h.regulation()
    # a charged tRNA: followed as its tRNA, which counts the charged copies too
    charged_to = {base_of(sid): cid for cid, sid in (reg.get("rna_charged") or {}).items()}
    eid = charged_to.get(eid, eid)
    r = regm._resolve(reg, eid)
    entry = h.index.entries.get(eid) or {}
    rna_gene = None
    if not r["monomer"] and not r["subunits"] and eid in reg["cistron_index"]:
        c = reg["cistron_index"][eid]
        rna_gene = c if not reg["cistrons"][c]["is_mRNA"] else None
    if entry.get("kept_as"):                     # an amount under a name that is no single gene's own: no gene to follow it from
        return h._json({"error": f"{entry.get('short') or eid} cannot be followed from a gene. {entry['kept_as']['why']}"}, 404)
    if not (r["monomer"] or r["subunits"] or rna_gene is not None):
        return h._json({"error": f"{entry.get('short') or eid} is not a gene product: only a protein encoded by a gene, a "
                                 "complex of such proteins, or an RNA encoded by a gene (rRNA, tRNA or other RNA) can "
                                 "be followed"}, 404)
    spec = _spec(h)
    if spec is None or not run_view.CellSeries.available(run):
        return h._json({"error": "no whole-cell time series recorded for this run"}, 404)
    cs = _series(h, run, spec)
    pos = {float(t): k for k, t in enumerate(run.times)}
    idx = np.array([pos[float(t)] for t in cs.time], dtype=int)
    try:
        full = h._series_of(run)
        series = full or regm.ExpressionSeries(run, reg, counts_only=True)
    except Exception as exc:                                    # noqa: BLE001 -- said on the page
        return h._json({"error": f"gene-expression records unreadable: {run_view.said(exc)}"}, 500)
    # the run's gene-level listeners are there but were written against another build of the model (one that may
    # number its genes and units differently): they are not read, and the page says so -- not that they are missing
    other_build = full is None and _other_build(h, run)
    if rna_gene is not None:
        out = _rna(h, reg, series, run, idx, eid, rna_gene)
        out.update(kind="rna", run=run.name, other_build=other_build, where=_where(h, eid))
        _FOCUS[key] = out
        return h._json(out)
    if r["monomer"]:
        out = _protein(h, reg, series, run, idx, eid)
        out.pop("free")
        out.update(kind="protein", run=run.name, other_build=other_build)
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
        free = _free(run, eid, reg["complex_membership"].get(eid, []), None if total is None else len(total))
        steps.append({"key": "protein", "label": "complex", "kind": "count", "v": _at_rows(total, idx) if total is not None and len(total) else None})
        steps.append({"key": "protein_free", "label": "free", "kind": "count",
                      "v": _at_rows(free, idx) if free is not None else None})
    # how many more its free subunits could make: the fewest whole complexes any subunit's free copies allow
    if subs and all(p["free"] is not None for p in subs):
        n = min(len(p["free"]) for p in subs)
        can = np.min(np.stack([np.floor(p["free"][:n] / max(p["n"], 1e-9)) for p in subs]), axis=0)
        steps.append({"key": "could_make", "label": "complexes formable from free subunits", "kind": "count", "v": _at_rows(can, idx)})
    for p in subs:
        p.pop("free")
    out = {
        "kind": "complex", "id": eid, "name": entry.get("short") or entry.get("name") or eid, "gene": None, "run": run.name,
        "where": _where(h, eid),
        "subunits": subs,
        "units": [u for p in subs for u in p["units"]],
        "factors": {k: v for p in subs for k, v in p["factors"].items()},
        "steps": [s for s in steps if s["v"] is not None],
        "not_recorded": ([] if got is not None else ["the complex's own molecules (the model does not say where they are)"])
                        + [x["label"] + (_lacking(series, eid) if x["key"] == "protein" else "") for x in steps if x["v"] is None],
        "no_subunits": [x["monomer"] for x in r["subunits"] if x["monomer"] not in reg["monomers"]],
        "other_build": other_build,
    }
    _FOCUS[key] = out
    return h._json(out)


# ---- the Process card: one process drawn as its own picture (the model's whole_cell PROCESSES) ----------------------

_EVENTS: dict = {}              # (run name, process key) -> events at each of the player's ticks, or {"why": ...}


def _process(h, key):
    spec = _spec(h) or {}
    return next((p for p in spec.get("processes") or [] if p.get("key") == key), None)


def _declared_moves(h) -> "dict | None":
    """What moves regulators on and off promoters, as the model declares it (whole_cell PROMOTER_MOVES)."""
    return (_spec(h) or {}).get("promoter_moves")


def _reactions_of(h, P) -> list:
    """The model's reactions of the process's type, in the order its events are recorded in (the name index keeps them
    in the model's own order)."""
    return [rid for rid, r in h.index.reactions.items() if r.get("type") == P["reactions"]]


def _events(h, run, P, n_ticks: int, times) -> dict:
    """How many times each reaction happened at each of the player's ticks, as the run's listener recorded it
    (``ev``, ticks x reactions, and ``rec``, whether it was recorded), or why there is none (``why``)."""
    k = (run.name, P["key"])
    with _LOCK:
        hit = _EVENTS.get(k)
    if hit is not None:
        return hit
    col = P["events"]
    try:
        t = run_view.history_table(run, ["global_time", col])
    except Exception:                            # noqa: BLE001 -- a run without the column says so, not a 500
        t = None
    if t is None or col not in t.column_names:
        hit = {"why": f"the run did not record {col.split('__')[1] if '__' in col else col}"}
    else:
        rows = t[col].to_pylist()
        row_of = {float(x): j for j, x in enumerate(t["global_time"].to_numpy())}
        # as many reactions as most rows list (one row of another length is not recorded, rather than every other)
        import collections
        lens = collections.Counter(len(v) for v in rows if v)
        n = lens.most_common(1)[0][0] if lens else 0
        ev = np.zeros((n_ticks, n), dtype=np.int64)
        rec = np.zeros((n_ticks, n), dtype=bool)
        for i, tm in enumerate(times):
            j = row_of.get(float(tm))
            if j is not None and rows[j] is not None and len(rows[j]) == n:
                ev[i], rec[i] = rows[j], True
        hit = {"ev": ev, "rec": rec}
    with _LOCK:
        _EVENTS[k] = hit
    return hit


def _own_species(reactions, rids) -> list:
    """For each reaction, the species it alone makes or uses among the process's reactions, those it makes first: the
    process's change to any of them ÷ its coefficient is how many times that reaction happened, net."""
    import collections
    n = collections.Counter(sp for r in rids for sp, c in reactions[r]["stoich"].items() if c)
    return [sorted((sp for sp, c in reactions[r]["stoich"].items() if c and n[sp] == 1),
                   key=lambda sp: reactions[r]["stoich"][sp] < 0) for r in rids]


def _whole(change, coeff):
    """Changes ÷ a coefficient as whole numbers, and where they are (not a whole number: not recorded, never rounded)."""
    x = np.asarray(change, dtype=float) / coeff
    ok = np.isfinite(x)
    r = np.rint(np.where(ok, x, 0))
    return r.astype(np.int64), ok & (np.abs(np.where(ok, x, 0) - r) < 1e-3)


def _net_events(h, run, P, rids, times) -> dict:
    """How many times each reversible reaction happened, net (forward − back), at each of the player's ticks, for a
    process whose run records what it did to molecules rather than to each reaction: from the change of a species only
    that reaction makes or uses (``_own_species``). Read from the run's own record of the process's changes; where it
    has none, from the listener's rates (one per species it lists, per second × the time step). ``basis``: the species
    each reaction was read from, None where the run records none that is the reaction's alone."""
    k = (run.name, P["key"])
    with _LOCK:
        hit = _EVENTS.get(k)
    if hit is not None:
        return hit
    reactions, n = h.index.reactions, len(times)
    ev, rec = np.zeros((n, len(rids)), dtype=np.int64), np.zeros((n, len(rids)), dtype=bool)
    own, basis = _own_species(reactions, rids), [None] * len(rids)
    change = {}                                  # species -> its change by the process at each of the player's ticks
    if any(w["path"].rsplit("/", 1)[-1] == P["writer"] for w in getattr(run, "writers", None) or []):
        source, idx = "record", {float(x): j for j, x in enumerate(run.times)}
        at = [idx.get(float(t)) for t in times]
        for sp in {s for o in own for s in o}:
            d = run.writer_delta(sp, P["writer"])
            if d is not None:
                change[sp] = np.array([np.nan if a is None or a >= len(d) else d[a] for a in at], dtype=float)
    else:
        source, col = "listener", P["rates"]
        said = col.split("__")[1] if "__" in col else col
        ids = (h._model_facts(run).get("ids") or {}).get(P["rates_of"]) or []
        try:
            t = run_view.history_table(run, ["global_time", col])
        except Exception:                        # noqa: BLE001 -- a run without the column says so, not a 500
            t = None
        if t is None or col not in t.column_names:
            return {"why": f"the run recorded neither this process's changes nor {said}"}
        tt, rows = t["global_time"].to_numpy(), t[col].to_pylist()
        steps = np.diff(tt)
        if not len(steps) or np.ptp(steps) > 1e-6:
            return {"why": f"the run's time steps are not all the same length, so {said}'s rates (per second) cannot be "
                           "turned into numbers of events"}
        row_of = {float(x): j for j, x in enumerate(tt)}
        A = np.full((n, len(ids)), np.nan)
        for i, tm in enumerate(times):
            j = row_of.get(float(tm))
            if j is not None and rows[j] is not None and len(rows[j]) == len(ids):
                A[i] = rows[j]
        change = {sp: A[:, j] * steps[0] for j, sp in enumerate(ids)}
    for j, r in enumerate(rids):
        sp = next((s for s in own[j] if s in change), None)
        if sp is not None:
            basis[j] = sp
            ev[:, j], rec[:, j] = _whole(change[sp], reactions[r]["stoich"][sp])
    hit = {"ev": ev, "rec": rec, "basis": basis, "source": source}
    with _LOCK:
        _EVENTS[k] = hit
    return hit


def _main_product(h, right) -> "dict | None":
    """What a reaction is named by: the first thing it makes that is not a small molecule, else the first."""
    kind = lambda p: (h.index.entries.get(p["id"]) or {}).get("kind")        # noqa: E731
    return next((p for p in right if kind(p) != "metabolite"), right[0] if right else None)


def _by_events(ev, rec, rids, reactions, species, but=None):
    """What the events say a process did to one species at each tick: each of its reactions that makes or uses it
    (but the one named ``but``), its events × its stoichiometry in it, summed; ticks not recorded count nothing."""
    out = np.zeros(ev.shape[0])
    for k, r in enumerate(rids):
        c = reactions[r]["stoich"].get(species)
        if c and r != but:
            out += np.where(rec[:, k], ev[:, k], 0) * c
    return out


def _per_tick(a, at) -> list:
    """A run-ledger series (one value after each verified tick) at the player's ticks (None where not verified)."""
    if a is None:
        return None
    return [None if j is None or j >= len(a) else int(round(float(a[j]))) for j in at]


def _binding(h, E, rids, j, eq) -> dict:
    """What a binding's card says besides its counts: the molecule its events were read from and where, and the model's
    dissociation constant, where the model gives one (one of each partner, one product)."""
    b = (((h.regulation() if h.regulation else {}) or {}).get("sources") or {}).get("binding", {}).get(rids[j]) or {}
    single = len(eq["left"]) == 2 and len(eq["right"]) == 1 and all(p["coeff"] == 1 for p in eq["left"] + eq["right"])
    sp = E["basis"][j]
    return {"read_from": h.index._participant(sp) if sp else None, "source": E["source"],
            "kd_M": b.get("K") if single and b.get("is_kd") else None}


def _net_forms(run, P, proteins, times):
    """For each protein of a relay: how many of its copies went, net, from the form without the group to the form with
    it at each of the player's ticks (the process's recorded change to the form with it), and at how many ticks the
    process's change to the other form is the opposite: ([one list per protein], {ticks, agree})."""
    idx = {float(x): j for j, x in enumerate(run.times)}
    at = [idx.get(float(t)) for t in times]
    ok, same, out = np.ones(len(times), dtype=bool), np.ones(len(times), dtype=bool), []
    for p in proteins:
        got = []
        for form in ("on", "off"):
            d = run.writer_delta(p[form], P["writer"])
            got.append(np.array([np.nan if d is None or a is None or a >= len(d) else d[a] for a in at], dtype=float))
        on, off = got
        known = np.isfinite(on) & np.isfinite(off)
        ok &= known
        same &= np.abs(np.where(known, on + off, 0)) < 0.5
        n, whole = _whole(on, 1)
        out.append([int(x) if w else None for x, w in zip(n, whole)])
    return out, {"ticks": int(ok.sum()), "agree": int((ok & same).sum())}


def _relay(h, run, P, qs):
    """The Process card's "relay": a group passed along proteins (whole_cell PROCESSES). The process records what it did
    to each molecule, not how many times each reaction happened, and a group taken and passed on within one tick leaves
    no change in the protein that passed it: so each protein's net change of form is given, never a reaction's events.

    Without id: each system, its proteins, and its regulator's net changes over the run. With id: each protein's two
    forms (their counts, the net change between them at each tick, what else changed each), and the check: at each tick
    what one form gained the other lost."""
    head = {"key": P["key"], "label": P["label"], "picture": P["picture"], "group": P["group"]}
    systems = ((h._model_of(run).facts() or {}).get(P["systems"]) or {}).get("systems")
    if not systems:
        return h._json({**head, "error": f"{h._model_name()}'s facts do not list its {P['label'].lower()}"}, 404)
    if not any(w["path"].rsplit("/", 1)[-1] == P["writer"] for w in getattr(run, "writers", None) or []):
        return h._json({**head, "error": "this run has no record of what each process changed, so how many molecules this "
                                         "process converted is not known"}, 404)
    times = _series(h, run, _spec(h)).time

    def named(p):
        q, lig = h.index._participant(p["off"]), h.index._participant(p["ligand"]) if p.get("ligand") else None
        base = p.get("name") or q["short"]
        return {"role": p.get("role"), "name": (f"{lig['short']}-bound " if lig else "") + base, "base": base, "full": q["name"]}

    rid = qs.get("id")
    if not rid:
        out = []
        for s in systems:
            who = [named(p) for p in s["proteins"]]
            net, _ = _net_forms(run, P, s["proteins"], times)
            up = [sum(x for x in v if x is not None and x > 0) for v in net]
            down = [-sum(x for x in v if x is not None and x < 0) for v in net]
            reg = len(who) - 1
            some = any(x is not None for x in net[reg])
            sensors = list(dict.fromkeys(w["base"] for w in who[:reg]))
            out.append({"id": s["id"], "made": f"{', '.join(sensors)} → {who[reg]['name']}", "made_id": who[reg]["full"],
                        "formed": up[reg] if some else None, "back": down[reg] if some else None,
                        "changed": int(sum(up) + sum(down))})
        out.sort(key=lambda x: -x["changed"])
        return h._json({**head, "ticks": len(times), "reactions": out})
    s = next((x for x in systems if x["id"] == rid), None)
    if s is None:
        return h._json({"error": f"{rid!r} is not one of the model's {P['label'].lower()}"}, 404)
    idx = {float(x): k for k, x in enumerate(run.times)}
    at = [idx.get(float(t)) for t in times]
    net, check = _net_forms(run, P, s["proteins"], times)
    moves = set((_declared_moves(h) or {}).get("processes") or [])
    proteins, on_dna = [], False
    for p, ev in zip(s["proteins"], net):
        q = {**named(p), "events": ev, "others": []}
        for form in ("off", "on"):
            q[form] = {**h.index._participant(p[form]), "count": _per_tick(run.bulk_counts(p[form]), at)}
        for w in run.writers:
            name = w["path"].rsplit("/", 1)[-1]
            if name == P["writer"]:
                continue
            d = {form: run.writer_delta(p[form], name) for form in ("off", "on")}
            if any(x is not None and np.any(x) for x in d.values()):
                q["others"].append({"writer": w.get("label") or name, **{f: _per_tick(x, at) for f, x in d.items()}})
                on_dna = on_dna or name in moves
        q["others"].sort(key=lambda o: -sum(abs(x) for f in ("off", "on") for x in o[f] or [] if x is not None))
        proteins.append(q)
    # a sensor's form that none of these reactions takes (its ligand switches it off): how many copies are in it
    idle = [{"name": named(p)["name"], "of": next(k for k, x in enumerate(s["proteins"]) if x["off"] == p["of"]),
             **{k: v for k, v in h.index._participant(p["off"]).items() if k in ("species", "compartment")},
             "count": _per_tick(run.bulk_counts(p["off"]), at)} for p in s.get("idle") or []]
    return h._json({**head, "id": rid, "proteins": proteins, "idle": idle, "events": net[-1], "check": check, "counted": True,
                    "on_dna": on_dna, "equations": [h.index.reaction(r) for r in s["reactions"] if r in h.index.reactions]})


def _counts_when(run, species, writer):
    """How many copies of a species there were when a process ran, at each verified tick: its count after the tick less
    what that process and those after it in the tick changed (the run's record, whose writers are in the order they ran).
    None where the run has no record of the species."""
    c = run.bulk_counts(species)
    if c is None:
        return None
    names = [w["path"].rsplit("/", 1)[-1] for w in run.writers]
    out = np.asarray(c, dtype=float).copy()
    for name in dict.fromkeys(names[names.index(writer):]):
        d = run.writer_delta(species, name)
        if d is not None:
            n = min(len(d), len(out))
            out[:n] -= np.asarray(d[:n], dtype=float)
    return out


def _per_factor(run, col, times, n) -> np.ndarray:
    """A listener column with one value per factor, at each of the player's ticks (ticks x factors; NaN where the run
    did not record it, or wrote a list of another length)."""
    out = np.full((len(times), n), np.nan)
    try:
        t = run_view.history_table(run, ["global_time", col])
    except Exception:                            # noqa: BLE001 -- a run without the column: not recorded
        return out
    if col not in t.column_names:
        return out
    row_of, rows = {float(x): j for j, x in enumerate(t["global_time"].to_numpy())}, t[col].to_pylist()
    for i, tm in enumerate(times):
        j = row_of.get(float(tm))
        if j is not None and rows[j] is not None and len(rows[j]) == n:
            out[i] = rows[j]
    return out


def _bound_on(run, chrom, layer, times, which: int, units: list, copies_col) -> list:
    """For each of some units, at each of the player's ticks: on how many of its promoter copies the factor was bound at
    the end of the tick (the chromosome layer's lists), and how many copies there were. None where not recorded."""
    L = next((x for x in chrom.get("layers") or [] if x["key"] == layer), None) or {}
    bound, copies = [[None] * len(times) for _ in units], [[None] * len(times) for _ in units]
    row_of, arrays, _ = _table(run, chrom)
    try:
        t = run_view.history_table(run, ["global_time", copies_col])
        c_row, c_all = {float(x): j for j, x in enumerate(t["global_time"].to_numpy())}, t[copies_col]
    except Exception:                            # noqa: BLE001 -- no such column in this run
        c_row, c_all = {}, None
    for i, tm in enumerate(times):
        r = row_of.get(float(tm))
        u, w = (_at(arrays, L.get(k), r) if r is not None else None for k in ("unit", "which"))
        j = c_row.get(float(tm))
        c = c_all[j].values if c_all is not None and j is not None else None
        c = None if c is None or not len(c) else c
        # an empty list with no promoter copies beside it: the listener had not run yet, not "none bound"
        if u is not None and w is not None and len(u) == len(w) and (len(u) or c is not None):
            on = [a for a, b in zip(u, w) if b == which]
            for k, x in enumerate(units):
                bound[k][i] = on.count(x)
        for k, x in enumerate(units):
            if c is not None and x < len(c):
                copies[k][i] = int(c[x].as_py())
    return [{"bound": b, "copies": c} for b, c in zip(bound, copies)]


#: how many of a factor's units the card lists: those whose synthesis binding changes most, for its rate without it
OCCUPANCY_UNITS = 8


def _occupancy(h, run, P, qs):
    """The Process card's "occupancy": factors drawn anew onto their promoters each tick (whole_cell PROCESSES). Without
    id: each factor, with how many promoters it was bound to and could bind, on average over the run. With id: at each
    tick, its active and inactive copies when the process ran, each promoter's chance of being bound, the promoters it
    could bind and those it bound; what released and removed bound copies; its units, with what binding does to each.

    The bound number is what the process took from the factor's free copies (the run's record). ``check``: at how many
    ticks the listener's own number is the same, and at how many the chance is the active share of the copies."""
    head = {"key": P["key"], "label": P["label"], "picture": P["picture"]}
    M = h._model_of(run)
    factors = ((M.facts() or {}).get(P["factors"]) or {}).get("factors")
    reg = M.regulation()
    if not factors or not reg or [str(t["id"]) for t in reg.get("tfs") or []] != [f["id"] for f in factors]:
        return h._json({**head, "error": f"{h._model_name()}'s facts do not list its transcription factors"}, 404)
    if not any(w["path"].rsplit("/", 1)[-1] == P["writer"] for w in getattr(run, "writers", None) or []):
        return h._json({**head, "error": "this run has no record of what each process changed, so how many molecules this "
                                         "process bound is not known"}, 404)
    times = _series(h, run, _spec(h)).time
    idx = {float(x): k for k, x in enumerate(run.times)}
    at = [idx.get(float(t)) for t in times]
    n = len(factors)
    said, sites = _per_factor(run, P["bound"], times, n), _per_factor(run, P["sites"], times, n)
    ran = np.isfinite(sites).any(axis=1)         # a tick the listener has no row for: the process had not run, or not kept

    def ticks(a, sign=1):
        """One value after each verified tick, at the player's ticks at which the process ran."""
        return np.array([np.nan if a is None or j is None or j >= len(a) or not ran[i] else sign * a[j]
                         for i, j in enumerate(at)], dtype=float)

    def bound_of(f):
        d = run.writer_delta(f["active"], P["writer"])
        if d is None and run.bulk_counts(f["active"]) is not None:
            d = np.zeros(len(run.times))         # in the record, and never changed by this process: bound none
        return ticks(d, -1) + 0.0

    def name(k):
        g = str(reg["tfs"][k].get("gene") or "")
        return g[:1].upper() + g[1:] if g else factors[k]["id"]

    mean = lambda a: round(float(np.nanmean(a)), 3) if np.isfinite(a).any() else None        # noqa: E731
    whole = lambda a: [int(round(x)) if np.isfinite(x) else None for x in a]                 # noqa: E731
    fid = qs.get("id")
    if not fid:
        out = [{"id": f["id"], "made": name(k), "made_id": f["active"], "bound": mean(bound_of(f)), "sites": mean(sites[:, k])}
               for k, f in enumerate(factors)]
        out.sort(key=lambda x: (x["bound"] is None, -(x["bound"] or 0), -(x["sites"] or 0)))
        return h._json({**head, "ticks": len(times), "reactions": out})
    k = next((j for j, f in enumerate(factors) if f["id"] == fid), None)
    if k is None:
        return h._json({"error": f"{fid!r} is not one of the model's transcription factors"}, 404)
    f, bound, site = factors[k], bound_of(factors[k]), sites[:, k]
    chance = _per_factor(run, P["chance"], times, n)[:, k]
    active = ticks(_counts_when(run, f["active"], P["writer"]))
    inactive = ticks(_counts_when(run, f["inactive"], P["writer"])) if f["inactive"] else None
    total = active + (inactive if inactive is not None else 0)
    share = np.where(active > 0, active / np.where(total > 0, total, 1), 0.0)
    known = np.isfinite(bound) & np.isfinite(said[:, k])
    priced = np.isfinite(chance) & np.isfinite(total)
    moves = [w for w in (_declared_moves(h) or {}).get("processes") or [] if w not in (P["writer"], P["release"])]
    lost = [(w.get("label") or w["path"].rsplit("/", 1)[-1], run.writer_delta(f["active"], w["path"].rsplit("/", 1)[-1]))
            for w in run.writers if w["path"].rsplit("/", 1)[-1] in moves]
    released = run.writer_delta(f["active"], P["release"])
    targets = sorted(reg["tfs"][k]["targets"], key=lambda x: -abs(np.log(max(x["fold_bound"], 1e-3))))
    top = targets[:OCCUPANCY_UNITS]
    seen = _bound_on(run, (_spec(h).get("chromosome") or {}), P["layer"], times, k, [x["tu"] for x in top], P["site_copies"])
    from viva_wholecell_explorer.regulation import base_of

    def called(tu):
        e = base_of(reg["tus"][tu]["id"])
        return (h.index.entries.get(e) or {}).get("short") or (h.index.entries.get(e) or {}).get("name") or e

    def unit(x):
        u = reg["tus"][x["tu"]]
        return {"id": base_of(u["id"]), "name": called(x["tu"]), "fold": x["fold_bound"]}
    return h._json({
        **head, "id": fid, "name": name(k), "index": k, "layer": P["layer"],
        "active": {**h.index._participant(f["active"]), "count": whole(active)},
        "inactive": {**h.index._participant(f["inactive"]), "count": whole(inactive)} if inactive is not None else None,
        "chance": [run_view.sent(x) if np.isfinite(x) else None for x in chance],
        "sites": whole(site), "bound": whole(bound),
        "released": whole(ticks(released if released is not None else np.zeros(len(run.times)))),
        "removed": [{"writer": lab, "count": whole(ticks(d))} for lab, d in lost if d is not None and np.any(d)],
        "all_bound": int(np.sum((bound == active) & (bound < site) & (active > 0))),
        "units": [{**unit(x), **s} for x, s in zip(top, seen)], "n_units": len(targets),
        "raises": sum(1 for x in targets if x["fold_bound"] > 1), "lowers": sum(1 for x in targets if x["fold_bound"] < 1),
        # where each promoter it can bind starts: the unit's index in the model, its coordinate and its name
        "places": [[x["tu"], reg["tus"][x["tu"]]["coordinate"], called(x["tu"])] for x in targets],
        "check": {"ticks": int(known.sum()), "agree": int((known & (np.abs(bound - said[:, k]) < 0.5)).sum()),
                  "chance_ticks": int(priced.sum()), "chance_agree": int((priced & (np.abs(chance - share) < 1e-6)).sum())}})


_SITES: dict = {}               # (run name, process) -> every site at every tick; the last two read are kept


def _site_lists(run, P) -> "dict | None":
    """Every binding site of a "sites" process at every tick, as the run's listener lists them: the four columns end to
    end, with ``off`` (row r is off[r]:off[r+1]), ``row_of`` (time -> row) and ``listed`` (whether the row's lists are
    whole: of one length, and as many as the total the listener gives). None where the run did not keep them."""
    key = (run.name, P["key"])
    with _LOCK:
        if key in _SITES:
            return _SITES[key]
    cols = P["columns"]
    try:
        t = run_view.history_table(run, ["global_time", *cols.values(), P["total"]])
    except Exception:                            # noqa: BLE001 -- a run without the columns: not recorded
        t = None
    hit = None
    if t is not None and all(c in t.column_names for c in cols.values()):
        import pyarrow as pa
        n = {q: t[c].combine_chunks() for q, c in cols.items()}
        size = {q: a.value_lengths().to_numpy(zero_copy_only=False).astype(float) for q, a in n.items()}
        first = size["form"]                     # NaN where a tick has no list: not equal to anything, so not listed
        listed = (first > 0) & np.all([size[q] == first for q in size], axis=0)
        if P["total"] in t.column_names:
            total = t[P["total"]].to_numpy(zero_copy_only=False).astype(float)
            listed &= ~np.isfinite(total) | (total == first)
        keep = pa.array(listed)
        hit = {"row_of": {float(x): r for r, x in enumerate(t["global_time"].to_numpy())}, "listed": listed,
               "off": np.concatenate([[0], np.cumsum(np.where(listed, first, 0)).astype(int)]),
               **{q: a.filter(keep).flatten().to_numpy(zero_copy_only=False).astype(np.int32) for q, a in n.items()}}
    with _LOCK:
        while len(_SITES) > 1:
            _SITES.pop(next(iter(_SITES)))
        _SITES[key] = hit
    return hit


def _sites(h, run, P, qs):
    """The Process card's "sites": one protein on its binding sites along the chromosome, in groups (whole_cell PROCESSES).
    There is one thing to follow, so without id the reply only names it (or says why this run has no such picture).

    With id, at each tick: each group's sites and how many hold each form of the protein, at the end of the tick; the
    same at each origin, for a group counted per origin; the free copies of each form when the process ran (``free_at``
    "binding"), or after the tick where the run has no record of its processes ("end"); the ticks at which the number of
    origins rose. ``check``: at how many ticks the change in bound copies is what the process, and what releases them,
    took from the free ones. Which site of a group is filled is the model's random draw, so only numbers are given here."""
    head = {"key": P["key"], "label": P["label"], "picture": P["picture"], "what": P["what"], "site": P["site"]}
    S = _site_lists(run, P)
    if S is None or not S["listed"].any():
        return h._json({**head, "error": f"this run did not keep what is on each {P['what']} {P['site'][0]} (a distilled "
                                         "run keeps only summary numbers), so it cannot be drawn"}, 404)
    ran = any(w["path"].rsplit("/", 1)[-1] == P["writer"] for w in getattr(run, "writers", None) or [])
    if not ran and not S["form"].any():
        return h._json({**head, "error": P["unbound"]}, 404)
    if not qs.get("id"):
        return h._json({**head, "reactions": [{"id": P["key"], "made": P["what"]}]})
    cs = _series(h, run, _spec(h))
    times, n = cs.time, len(cs.time)
    rows = [S["row_of"].get(float(t)) for t in times]
    rows = [r if r is not None and S["listed"][r] else None for r in rows]
    tick = np.repeat(np.arange(len(S["listed"])), np.diff(S["off"]))

    def tally(mask):
        c = np.bincount(tick[mask], minlength=len(S["listed"]))
        return [None if r is None else int(c[r]) for r in rows]

    pools = []
    for p in P["pools"]:
        here = S["pool"] == p["value"]
        q = {"value": p["value"], "label": p["label"], "forms": p["forms"], "sites": tally(here),
             "bound": {str(f["value"]): tally(here & (S["form"] == f["value"])) for f in P["forms"]}}
        if p.get("per_origin"):
            q["origins"] = []
            for r in rows:
                if r is None:
                    q["origins"].append(None)
                    continue
                a, b = S["off"][r], S["off"][r + 1]
                d, on = S["domain"][a:b][here[a:b]], S["form"][a:b][here[a:b]] > 0
                q["origins"].append([[int(x), int(on[d == x].sum()), int((d == x).sum())] for x in np.unique(d)])
        pools.append(q)
    idx = {float(x): k for k, x in enumerate(run.times)}
    at = [idx.get(float(t)) for t in times]

    def ticks(a):
        return [None if a is None or j is None or j >= len(a) or not np.isfinite(a[j]) else int(round(float(a[j]))) for j in at]

    forms = [{**f, **h.index._participant(f["species"]), "label": f["label"],
              "free": ticks(_counts_when(run, f["species"], P["writer"]) if ran else run.bulk_counts(f["species"]))}
             for f in P["forms"]]
    # the change in bound copies, against the free ones taken and given back
    check = None
    if ran:
        def did(sp, w):
            out, d = np.zeros(len(run.times)), run.writer_delta(sp, w)
            if d is not None:
                out[:len(d)] = np.asarray(d[:len(out)], dtype=float)
            return out

        took, E = np.zeros(len(run.times)), P.get("elsewhere")
        for f in P["forms"]:
            took -= sum(did(f["species"], w) for w in (P["writer"], *P["releases"]))
            if E:                                # of those freed, the ones that were not on these sites: put elsewhere
                put, back = -did(f["species"], E["writer"]), did(f["species"], E["release"])       # this tick, and
                took[:-1] += put[:-1] - back[1:]                                # no longer there at the next one's start
                took[-1] = np.nan                # the last tick has no next one to say
        bound = tally(S["form"] > 0)
        both = [i for i in range(1, n) if bound[i] is not None and bound[i - 1] is not None and at[i] is not None
                and at[i - 1] == at[i] - 1 and np.isfinite(took[at[i]])]
        off = [bound[i] - bound[i - 1] - took[at[i]] for i in both]
        check = {"ticks": len(both), "agree": sum(1 for x in off if abs(x) < 0.5), "net": int(round(sum(off)))}
    o = cs.series.get(P["origins"])
    starts = [i for i in range(1, n) if o is not None and np.isfinite(o[i]) and np.isfinite(o[i - 1]) and o[i] > o[i - 1]]
    return h._json({**head, "id": P["key"], "forms": forms, "free_at": "binding" if ran else "end", "pools": pools,
                    "total": tally(S["pool"] == S["pool"]), "starts": starts, "check": check})


def _rounds_of(run, chrom, times) -> "list | None":
    """The run's rounds of replication, oldest first, from its fork lists: the forks that start in the same time step at
    the same place are one round, on as many copies of the chromosome as have them. Each: ``start``, the tick its forks
    first appear (None: there at the first tick, so it began before), ``end``, the first tick they are gone (None: still
    under way at the last); ``copies``, the copies being replicated; ``first``, and from there at each tick how far its
    two forks have gone, ``up`` the way coordinates rise and ``down`` the other (None: not recorded). ``apart``: the most its
    copies' forks are from each other, in bp (the first copy's are given). None where the run lists no forks."""
    F = chrom.get("forks") or {}
    row_of, arrays, _ = _table(run, chrom)
    if not F.get("coordinate") or F["coordinate"] not in arrays or F.get("domain") not in arrays:
        return None
    seen, listed = {}, []                        # copy -> {tick: (up, down)}
    for i, t in enumerate(times):
        r = row_of.get(float(t))
        c, d = (None, None) if r is None else (_at(arrays, F["coordinate"], r), _at(arrays, F["domain"], r))
        if c is None or d is None or len(c) != len(d):
            continue
        listed.append(i)
        for x, dm in zip(c, d):
            at = seen.setdefault(int(dm), {}).setdefault(i, [None, None])
            if x == 0:                           # both at the origin as a round begins: one each way
                at[0 if at[0] is None else 1] = 0
            else:
                at[0 if x > 0 else 1] = abs(int(x))
    if not listed:
        return None
    groups = {}
    for dm, at in sorted(seen.items()):
        first = min(at)
        groups.setdefault((first, tuple(at[first])), []).append(dm)
    out = []
    for (first, _), doms in groups.items():
        last = max(max(seen[d]) for d in doms)
        gone = next((i for i in listed if i > last), None)
        one, span = seen[doms[0]], range(first, last + 1)
        apart = max((abs(a - b) for d in doms[1:] for i in one if i in seen[d] for a, b in zip(one[i], seen[d][i])
                     if a is not None and b is not None), default=0)
        out.append({"start": None if first == listed[0] else first, "end": gone, "copies": doms, "first": first, "apart": apart,
                    "up": [one[i][0] if i in one else None for i in span], "down": [one[i][1] if i in one else None for i in span]})
    # those there from the first tick: the one furthest along began first
    out.sort(key=lambda x: (x["first"], -max((v for v in (x["up"][0], x["down"][0]) if v is not None), default=0)))
    return out


def _rounds(h, run, P, qs):
    """The Process card's "rounds": each round of replication, and what starts one (whole_cell PROCESSES). There is one
    thing to follow, so without id the reply only names it.

    ``trigger`` is the first of the model's ``starts`` whose settings the run has. By "share": at each tick the amount for each origin
    (``per``), what is ``needed``, and ``reached``, the ticks at which it was. By "sites": at each tick, each origin's
    [copy, sites filled, sites]; ``hold`` and ``delay`` in seconds (None: not among the run's settings); and for each start
    ``full``, the tick from which its sites had been full, None where they were not. ``check``: how many of the rounds
    that started in the run did so when the trigger says (None: it cannot be told)."""
    head = {"key": P["key"], "label": P["label"], "picture": P["picture"]}
    spec = _spec(h) or {}
    chrom = spec.get("chromosome") or {}
    cs = _series(h, run, spec)
    times, n = cs.time, len(cs.time)
    rounds = _rounds_of(run, chrom, times)
    if rounds is None:
        return h._json({**head, "error": "this run did not record where its replication forks are, so its rounds of "
                                         "replication cannot be drawn"}, 404)
    if not qs.get("id"):
        return h._json({**head, "reactions": [{"id": P["key"], "made": P["label"]}]})
    from viva_wholecell_explorer.server import run_settings      # here: server imports this module
    env = run_settings(getattr(run, "meta", None) or {}) or {}
    how = next((x for x in P["starts"] if all(str(env.get(k)) in v for k, v in (x.get("where") or {}).items())), None)
    began = [r for r in rounds if r["start"] is not None]
    trigger, check = None, None
    if how and how["by"] == "share":
        try:
            t = run_view.history_table(run, ["global_time", how["share"], how["needed"]])
        except Exception:                        # noqa: BLE001 -- a run without the columns: not recorded
            t = None
        if t is not None and {how["share"], how["needed"]} <= set(t.column_names):
            at = {float(x): r for r, x in enumerate(t["global_time"].to_numpy())}
            share, need = (t[how[k]].to_numpy(zero_copy_only=False).astype(float) for k in ("share", "needed"))
            rows = [at.get(float(x)) for x in times]
            ok = [r is not None and np.isfinite(share[r]) and np.isfinite(need[r]) and need[r] > 0 for r in rows]
            reached = [i for i in range(n) if ok[i] and share[rows[i]] >= 1]
            trigger = {"by": "share", "what": how["what"], "unit": (spec.get("column_units") or {}).get(how["needed"], ""), "reached": reached,
                       "share": [run_view.sent(share[r]) if y else None for r, y in zip(rows, ok)],
                       "per": [float(f"{share[r] * need[r]:.6g}") if y else None for r, y in zip(rows, ok)],
                       "needed": [float(f"{need[r]:.6g}") if y else None for r, y in zip(rows, ok)]}
            told = {r["start"] for r in began if ok[r["start"]]}
            if told:
                check = {"starts": len(told), "agree": len(told & set(reached)),
                         "also": len([i for i in reached if i not in told])}
    elif how and how["by"] == "sites":
        Q = next(p for p in _spec(h)["processes"] if p["key"] == how["process"])
        S = _site_lists(run, Q)
        secs = {k: float(env[how[k]]) if how[k] in env else None for k in ("hold", "delay")}
        origins = [None] * n
        if S is not None:
            for i, t in enumerate(times):
                r = S["row_of"].get(float(t))
                if r is None or not S["listed"][r]:
                    continue
                a, b = S["off"][r], S["off"][r + 1]
                mine = S["pool"][a:b] == how["pool"]
                d, on = S["domain"][a:b][mine], S["form"][a:b][mine] == how["form"]
                origins[i] = [[int(x), int(on[d == x].sum()), int((d == x).sum())] for x in np.unique(d)]
        trigger = {"by": "sites", **secs, "called": how["called"], "what": Q["what"], "site": Q["site"], "process": Q["key"],
                   "process_label": Q["label"], "form": next(f["label"] for f in Q["forms"] if f["value"] == how["form"]),
                   "origins": origins}
        # the process reads the sites as they were at the end of the time step before: full for ``hold`` by then, it goes
        # ahead, and the round starts ``delay`` later
        agree = told = 0
        for x in began:
            x["full"] = None
            if secs["hold"] is None or secs["delay"] is None:
                continue
            ready = next((i for i in range(x["start"], -1, -1) if times[i] <= times[x["start"]] - secs["delay"]), None)
            back = [] if ready is None else [i for i in range(ready) if times[i] >= times[ready] - secs["hold"]]
            if not back or any(origins[i] is None for i in back):
                continue
            told += 1
            full = lambda i, d: any(o[0] == d and o[1] == o[2] for o in origins[i] or [])      # noqa: E731
            if all(full(i, d) for i in back for d in x["copies"]):
                agree += 1
                x["full"] = back[0]
        if told:
            check = {"starts": told, "agree": agree}
    o = cs.series.get(P["origins"])
    return h._json({**head, "id": P["key"], "rounds": rounds, "trigger": trigger, "check": check, "started": len(began),
                    "origins": None if o is None else [int(x) if np.isfinite(x) else None for x in o]})


_TRACKS: dict = {}              # (run name, process) -> how many polymerases are on each unit; the last two read are kept


def _on_units(h, run, P) -> "dict | None":
    """Which listed molecules (RNA polymerases) are on each unit at every tick of a "track" process: "at" (time -> row),
    "unit" and "row" of every listed one (unit -1: not known), "place" its position. A unit is known from where and when
    each started (``polymerases``); None for a run whose records do not tell."""
    key = (run.name, P["key"])
    with _LOCK:
        if key in _TRACKS:
            return _TRACKS[key]
    chrom = (_spec(h) or {}).get("chromosome") or {}
    x = next((x for x in chrom.get("layers") or [] if x["key"] == P["layer"]), None)
    found, hit = polymerases.of_run(h, run, chrom), None
    if found is not None and x is not None:
        row_of, arrays, _ = _table(run, chrom)
        n = len(found["unit"])
        row, place = np.full(n, -1, np.int32), np.zeros(n, np.int64)
        for t, (a, b) in found["rows"].items():
            c = _at(arrays, x["coordinate"], row_of[t]) if t in row_of else None
            if c is not None and len(c) == b - a:
                row[a:b], place[a:b] = row_of[t], c
        hit = {"at": row_of, "row": row, "unit": found["unit"], "place": place}
    with _LOCK:
        while len(_TRACKS) > 1:
            _TRACKS.pop(next(iter(_TRACKS)))
        _TRACKS[key] = hit
    return hit


def _on_unit(h, run, P, u, t, times, n_listed) -> tuple:
    """(how many are on unit ``u`` after each of the player's ticks, how many more there are within it whose unit is not
    known). Those from birth started in the mother cell: until the last of them has left the unit, the first number is a
    least one. None at a tick that did not list them all (``n_listed``: how many it should have)."""
    S = _on_units(h, run, P)
    if S is None:
        return None, None
    size = max(S["at"].values(), default=-1) + 1
    lo, hi = sorted((t["coordinate"], t["coordinate"] + (1 if t["forward"] else -1) * t["length"]))
    ok = S["row"] >= 0
    count = lambda m: np.bincount(S["row"][ok & m], minlength=size)        # noqa: E731
    on, near = count(S["unit"] == u), count((S["unit"] < 0) & (S["place"] >= lo) & (S["place"] <= hi))
    listed = count(ok)
    rows = [S["at"].get(float(x)) for x in times]
    whole = [r is not None and n is not None and np.isfinite(n) and int(n) == int(listed[r]) for r, n in zip(rows, n_listed)]
    return ([int(on[r]) if w else None for r, w in zip(rows, whole)], [int(near[r]) if w else None for r, w in zip(rows, whole)])


#: fewer events than this say too little for a half-life of their own
DECAY_FEW = 10


def _unit_decay(reg, series, idx, us) -> "dict | None":
    """mRNA units (us) at the player's ticks, one row each (NaN: not known). A run counts the copies that can be translated,
    whole ("full") and being made ("nascent"), so one that is cut leaves that count: "cut" is those before + started - those
    after. "waiting", cut and whole: whole ones before + finished - whole ones after. The model removes these in the next
    step: "removed". "held", cut while being made and not whole yet, adds up those cut less those that got whole, from the
    first tick on. A polymerase taken off by a fork takes its RNA with it, cut or not: how many were cut is not known then."""
    a = series.a
    if not {"mrna_tu_full", "mrna_tu_partial", "init", "finished"} <= set(a) or not len(us):
        return None
    us = np.asarray(us)
    rows = np.where(idx >= 0, np.asarray(series.rows)[idx], -1)

    def of(key, which):
        ok = rows >= 0
        ok[ok] = np.asarray(series.valid[key])[rows[ok]]
        out = np.full((len(us), len(idx)), np.nan)
        out[:, ok] = np.asarray(a[key][:, rows[ok]], dtype=float)[which]
        return out
    pos = np.array([reg["tus"][u]["mrna_pos"] for u in us])
    full, nascent, init, done = of("mrna_tu_full", pos), of("mrna_tu_partial", pos), of("init", us), of("finished", us)
    lost = of("cut_short", us) if "cut_short" in a else np.full(full.shape, np.nan)
    for k, u in enumerate(us):                   # one that can stop early leaves that way too
        if reg["tus"][u].get("attenuation_pos") is not None and "atten" in a:
            lost[k] += of("atten", np.full(len(us), reg["tus"][u]["attenuation_pos"]))[k]
    nan = np.full((len(us), 1), np.nan)
    before = lambda x: np.where(np.concatenate([[False], idx[1:] == idx[:-1] + 1]), np.concatenate([nan, x[:, :-1]], axis=1), np.nan)   # noqa: E731
    live = full + nascent
    cut = before(live) + init - lost - live
    waiting = before(full) + done - full
    held = np.concatenate([np.zeros((len(us), 1)), np.cumsum((cut - waiting)[:, 1:], axis=1)], axis=1)
    held -= np.minimum(0, np.nanmin(held, axis=1, keepdims=True))        # some were cut before the first tick
    return {"full": full, "nascent": nascent, "started": init, "finished": done, "cut": np.where(lost == 0, cut, np.nan),
            "waiting": waiting, "removed": before(waiting), "held": held}


def _ints(a) -> list:
    return [int(round(x)) if np.isfinite(x) else None for x in np.asarray(a, dtype=float)]


def _seen_half_life(pool, gone, times) -> dict:
    """The half-life (min) that this many copies and this many lost would have: ln 2 x copies x time / lost. None where
    fewer than ``DECAY_FEW`` were lost."""
    pool, gone, dt = np.asarray(pool, dtype=float)[:-1], np.asarray(gone, dtype=float)[1:], np.diff(np.asarray(times, dtype=float))
    ok = np.isfinite(pool) & np.isfinite(gone)
    n = float(gone[ok].sum())
    return {"lost": int(n), "min": float(np.log(2) * (pool * dt)[ok].sum() / n / 60) if n >= DECAY_FEW else None}


def _standard_of(h, reg, g) -> "str | None":
    """The gene whose RNA the model counts this gene's as once it is cut, where several make the same one (None: its own)."""
    e = g.get("folded_into")
    if not e:
        return None
    return ((h.index.entries.get(e) or {}).get("gene") or {}).get("symbol") \
        or next((c.get("gene_id") for c in reg["cistrons"] if c["id"] == e), None) or e


def _fate(h, run, P, reg, series, idx, times, u) -> "dict | None":
    """What becomes of a unit's finished RNA (P["fate"]). An mRNA's: at each tick its copies in each state, how many were cut
    and removed (``_unit_decay``), the half-life the model gives it and the one its copies had. ``check``: the removals of
    every unit with one of its genes, added up, against the run's own count for each gene. Another RNA is counted by gene
    and not by unit: how many copies of each one the unit makes there are (in complexes and ribosomes too) and how many were
    removed at each tick, the latter checked against what the process did to its copies in the run's record. None where the
    model does not declare it or the run did not record it."""
    if not P.get("fate") or "c_degraded" not in series.a:
        return None
    from viva_wholecell_explorer.regulation import base_of
    tus, genes, t = reg["tus"], reg["cistrons"], reg["tus"][u]

    def recorded(c):
        out = np.full(len(idx), np.nan)
        out[idx >= 0] = [np.nan if x is None else x for x in _ticks_of(series, idx[idx >= 0], "c_degraded", c)]
        return out
    if t.get("is_mRNA") and t.get("mrna_pos", -1) >= 0:
        mine = [c for c in t["cistrons"] if genes[c]["is_mRNA"] and all(tus[x].get("mrna_pos", -1) >= 0 for x in genes[c]["tus"])]
        us = sorted({u, *(x for c in mine for x in genes[c]["tus"])})
        U = _unit_decay(reg, series, idx, us)
        if U is None:
            return None
        k = us.index(u)
        ok, same = np.ones(len(idx), bool), np.ones(len(idx), bool)
        for c in mine:
            got, rec = U["removed"][[us.index(x) for x in genes[c]["tus"]]].sum(axis=0), recorded(c)
            ok, same = ok & np.isfinite(got) & np.isfinite(rec), same & (got == rec)
        return {**{q: _ints(U[q][k]) for q in ("full", "held", "waiting", "cut", "removed")},
                "half_life": {"model": t.get("half_life_min"), **_seen_half_life(U["full"][k] + U["nascent"][k], U["cut"][k], times)},
                "check": {"genes": len(mine), "ticks": int(ok.sum()), "agree": int((ok & same).sum())} if mine else None}
    at, out, gene_of = [int(k) if k >= 0 else None for k in idx], [], []
    kinds = (h._rna_roles() or {}).get("cistrons") or {}

    def along(c):
        """Where a gene begins on the unit, read its way; past the terminus, where the numbering starts again, last."""
        s = (kinds.get(genes[c]["id"]) or {}).get("start")
        a = 0 if s is None else (s - t["coordinate"]) * (1 if t["forward"] else -1)
        return a < 0, a
    for c in sorted(t["cistrons"], key=along):
        g, gone = genes[c], recorded(c)
        if g["is_mRNA"]:
            continue
        x = h.index.entries.get(g["id"]) or {}
        own = [s for s, n in (reg.get("rna_membership") or {}).get(g["id"]) or [] if n and base_of(s) == g["id"]]
        did = [run.writer_delta(s, P["fate"]) for s in own] if getattr(run, "writer_delta", None) else []
        did = [] if any(d is None for d in did) else did          # one without a record: no sum of the rest
        rec = np.array([np.nan if j is None or j >= len(did[0]) else sum(d[j] for d in did) for j in at], dtype=float) if did else np.full(len(at), np.nan)
        ok, tot = np.isfinite(gone) & np.isfinite(rec), series.rna_total(g["id"])
        gene_of.append((x.get("gene") or {}).get("symbol") or g.get("gene_id") or g["id"])
        out.append({"id": g["id"], "name": x.get("short") or x.get("name") or g["id"], "gene": gene_of[-1], "kind": (kinds.get(g["id"]) or {}).get("kind"),
                    "removed": _ints(gone),
                    "copies": _ints([np.nan if j is None or j >= len(tot[0]) else tot[0][j] for j in at]) if tot is not None and tot[0] is not None and len(tot[0]) else None,
                    "counted_as": _standard_of(h, reg, g), "units": len(g["tus"]), "check": {"ticks": int(ok.sum()), "agree": int((-rec[ok] == gone[ok]).sum())}})
    # two genes on the unit whose RNAs the model gives one name (two copies of a gene): told apart by the gene
    names = [x["name"] for x in out]
    for x, gene in zip(out, gene_of):
        if names.count(x["name"]) > 1:
            x["name"] = f'{x["name"]} ({gene})'
    return {"rnas": out} if out else None


def _read_from(h, reg, u) -> "dict | None":
    """The proteins made from a unit's RNA, and the process whose card shows them being made ("template"); None where the
    model declares none."""
    key = next((p["key"] for p in (_spec(h) or {}).get("processes") or [] if p["picture"] == "template"), None)
    if key is None:
        return None
    here = set(reg["tus"][u]["cistrons"])
    mine = sorted((m["cistron"], mid) for mid, m in reg["monomers"].items() if m["cistron"] in here)
    return {"key": key, "of": [{"id": mid, "name": (h.index.entries.get(mid) or {}).get("short") or mid} for _, mid in mine]}


def _track(h, run, P, qs):
    """The Process card's "track": molecules that start on a stretch of the chromosome, move along it and leave at its end
    (RNA polymerases on a transcription unit; whole_cell PROCESSES). Without id: each unit, with how many started on it
    over the run, most first. With id, at each tick: the unit's share of all starts, wanted and given (after the crowding
    cap), whether it was crowded, its copies; how many started, and how many left, each way there is to leave; how many are
    on it at the end of the tick, and how many more may be (``unknown``: there since birth, their unit not recorded); the
    free ones; and the whole cell's numbers the model declares.

    ``check``: at how many ticks the change in how many are on it is those that started less those that left. The first
    comes from the positions the run lists, the others from its counts of events. ``fate``: what then becomes of what was
    made (``_fate``)."""
    head = {"key": P["key"], "label": P["label"], "picture": P["picture"], "what": P["what"], "makes": P.get("makes")}
    reg = h.regulation() if h.regulation else None
    series = h._series_of(run)
    if reg is None or series is None or not {"init", "finished"} <= set(series.a):
        return h._json({**head, "error": f"this run did not record how many {P['what'][1]} started and finished on each "
                                         "transcription unit"}, 404)
    from viva_wholecell_explorer.regulation import base_of
    cs = _series(h, run, _spec(h))
    times = cs.time
    pos = {float(t): k for k, t in enumerate(run.times)}
    idx = np.array([pos.get(float(t), -1) for t in times], dtype=int)

    def called(u):
        e = base_of(reg["tus"][u]["id"])
        x = h.index.entries.get(e) or {}
        return x.get("short") or x.get("name") or e

    uid = qs.get("id")
    if not uid:
        rows = series.rows[idx[idx >= 0]]
        rows = rows[rows >= 0]
        started = np.asarray(series.a["init"][:, rows[series.valid["init"][rows]]]).sum(axis=1)
        out = [{"id": base_of(t["id"]), "made": called(u), "started": int(started[u])} for u, t in enumerate(reg["tus"])]
        out.sort(key=lambda x: -x["started"])
        return h._json({**head, "ticks": len(times), "reactions": out})
    u = reg["tu_index"].get(base_of(uid))
    if u is None:
        return h._json({"error": f"{uid!r} is not one of the model's transcription units"}, 404)
    t = reg["tus"][u]

    def ticks(key, i=u, whole=True):
        if key not in series.a:
            return None
        s, have = series._series(key, i)
        return [None if k < 0 or not have[k] else int(s[k]) if whole else float(s[k]) for k in idx]

    # the ways to leave: at the end, and before it, where the run counted them
    ends = [{"key": "finished", "label": "finished", "v": ticks("finished")}, {"key": "cut_short", "label": "cut short by a fork", "v": ticks("cut_short")}]
    scalars = {}
    want = [c["column"] for c in P.get("cell") or []] + ([P["stop_chance"]] if P.get("stop_chance") else [])
    try:
        got = run_view.history_table(run, ["global_time", *want])
        row_of = {float(x): r for r, x in enumerate(got["global_time"].to_numpy())}
        scalars = {c: [got[c][row_of[float(x)]].as_py() if float(x) in row_of else None for x in times]
                   for c in want if c in got.column_names}
    except Exception:                            # noqa: BLE001 -- a run without the columns: not recorded
        pass
    if t.get("attenuation_pos") is not None:     # one of the units whose transcripts can stop early
        chance = [x for x in scalars.get(P.get("stop_chance")) or [] if x]
        ends.append({"key": "stopped", "label": "stopped early", "v": ticks("atten", t["attenuation_pos"]),
                     "off": bool(chance) and not any(any(x) for x in chance)})
    layer = next((x for x in ((_spec(h) or {}).get("chromosome") or {}).get("layers") or [] if x["key"] == P["layer"]), {})
    n_listed = cs.series.get(layer.get("count"))
    on, unknown = _on_unit(h, run, P, u, t, times, n_listed if n_listed is not None else [None] * len(times))
    started, check = ticks("init"), None
    if on is not None:
        ok = same = 0
        for i in range(1, len(times)):
            v = [on[i], on[i - 1], started[i], *(e["v"][i] if e["v"] else 0 for e in ends)]
            if None in v or unknown[i] or unknown[i - 1] or idx[i] != idx[i - 1] + 1:
                continue
            ok, same = ok + 1, same + (v[0] - v[1] == v[2] - sum(v[3:]))
        check = {"ticks": ok, "agree": same}
    at = [int(k) if k >= 0 else None for k in idx]
    free = run.bulk_counts(P["free"]) if getattr(run, "bulk_counts", None) and P.get("free") else None
    return h._json({
        **head, "id": base_of(t["id"]), "name": called(u), "index": u, "layer": P["layer"],
        "unit": {"start": t["coordinate"], "forward": t["forward"], "length": t["length"]},
        "wanted": ticks("target_synth", whole=False), "given": ticks("actual_synth", whole=False), "crowded": ticks("overcrowded"),
        "copies": ticks("copies"), "started": started,
        # on which chromosome copy each of them started, where the run's records tell, as for a followed gene's units
        "starts_on": polymerases.starts_of(_found(h, run), u, [float(x) for x in times]), "ends": ends, "on": on, "unknown": unknown,
        "free": _per_tick(free, at) if free is not None else None,
        "listed": None if n_listed is None else [int(x) if np.isfinite(x) else None for x in n_listed],
        "cell": [{"label": c["label"], "about": c.get("about"), "v": scalars.get(c["column"])} for c in P.get("cell") or []], "check": check,
        # the process whose card shows this unit's RNA being cut, where it is and the model declares one
        "cut_in": next((p["key"] for p in (_spec(h) or {}).get("processes") or [] if p["picture"] == "pieces"), None)
        if t.get("unproc_pos", -1) >= 0 else None,
        "proteins": _read_from(h, reg, u), "fate": _fate(h, run, P, reg, series, idx, times, u)})


def _reading_lost(run, series, reg, P, idx, removed) -> "dict | None":
    """At how many of the player's ticks those lost with their template, worked out for each protein and added up over all of
    them, are the run's own count of them (``removed``). None where the run has not all it takes."""
    if removed is None or not {"p_init", "p_ribo"} <= set(series.a) or not getattr(run, "writer_delta", None):
        return None
    done = np.zeros(len(run.times))
    some = False
    for m in reg["monomers"].values():
        d = run.writer_delta(m["id"], P["writer"])
        if d is not None:
            done[:len(d)] += d
            some = True
    if not some:
        return None
    rows = np.where(idx >= 0, np.asarray(series.rows)[idx], -1)

    def total(key):
        ok = rows >= 0
        ok[ok] = np.asarray(series.valid[key])[rows[ok]]
        out = np.full(len(idx), np.nan)
        out[ok] = np.asarray(series.a[key][:, rows[ok]], dtype=float).sum(axis=0)
        return out
    began, on = total("p_init"), total("p_ribo")
    ticks = agree = 0
    for i in range(1, len(idx)):
        if idx[i] < 0 or idx[i] != idx[i - 1] + 1 or removed[i] is None:
            continue
        lost = on[i - 1] + began[i] - done[idx[i]] - on[i]
        if np.isfinite(lost):
            ticks, agree = ticks + 1, agree + int(lost == removed[i])
    return {"ticks": ticks, "agree": agree}


_BROKEN: dict = {}              # (run name, writer) -> what it did to every protein


def _broken(run, writer, reg, parts) -> "dict | None":
    """What the process did over the whole cell, in the run's record: how many copies of each protein went (``n``), at each
    of the run's ticks how many of all of them (``gone``) and how many of their parts came back (``back``). ``check``: at how
    many ticks every kind of part given back, and the water taken, is what the proteins gone are made of. None: not recorded."""
    if not getattr(run, "writer_delta", None):
        return None
    T = len(run.times)
    n, gone = {}, np.zeros(T)
    known = parts is not None and all(mid in parts["of"] for mid in reg["monomers"])
    due = np.zeros((len(parts["ids"]) if known else 0, T))
    for mid, m in reg["monomers"].items():
        d = run.writer_delta(m["id"], writer)
        if d is None:
            continue
        d = -np.asarray(d, dtype=float)
        n[mid] = int(d.sum())
        gone[:len(d)] += d
        if known and n[mid]:
            due[:, :len(d)] += np.outer(parts["of"][mid], d)
    if not n:
        return None
    back = [run.writer_delta(s, writer) for s in parts["ids"]] if parts else []
    water = run.writer_delta(parts["water"], writer) if parts else None
    if not back or any(b is None for b in back):
        return {"n": n, "gone": gone, "back": None, "check": None}
    back = np.array(back, dtype=float)
    same = None
    if known and water is not None:
        same = (back == due).all(axis=0) & (np.asarray(water) == gone - due.sum(axis=0))
    return {"n": n, "gone": gone, "back": back.sum(axis=0), "check": same}


def _broken_of(h, run, P, reg) -> "dict | None":
    """``_broken`` for a process's P["fate"], worked out once a run. None: the model declares none, or it was not recorded."""
    if not P.get("fate"):
        return None
    key = (run.name, P["fate"]["writer"])
    with _LOCK:
        B = _BROKEN.get(key, False)
    if B is False:
        B = _broken(run, key[1], reg, (h._model_facts(run) or {}).get("protein_parts"))
        with _LOCK:
            _BROKEN[key] = B
    return B


def _protein_fate(h, run, P, reg, series, idx, times, m, mid) -> "dict | None":
    """What becomes of a protein's copies (P["fate"]). At each tick: how many were degraded, and its free copies; where the
    others are (means over the run); its half-life in the model, with its source, and the one its free copies had; and over
    the whole cell, how many of all proteins were degraded and the amino acids given back. ``check``: the amino acids and
    water of all proteins, against the proteins gone. ``recorded`` False: the run kept no record of what each process changed."""
    if not P.get("fate"):
        return None
    B = _broken_of(h, run, P, reg)
    if B is None:
        return {"recorded": False}

    def called(e):
        x = h.index.entries.get(e) or {}
        return x.get("short") or x.get("name") or e

    def at_ticks(v):
        return None if v is None or not len(v) else _ints([v[k] if 0 <= k < len(v) else np.nan for k in idx])
    from viva_wholecell_explorer.regulation import base_of
    gone = run.writer_delta(m["id"], P["fate"]["writer"])
    gone = at_ticks(None if gone is None else -np.asarray(gone, dtype=float))
    free = at_ticks(run.bulk_counts(m["id"]))
    held = series.protein_total(mid)[1]
    ms = ((reg.get("sources") or {}).get("monomers") or {}).get(mid) or {}
    used = None
    try:
        got = run_view.history_table(run, ["global_time", P["fate"]["used"]])
        row_of = {float(x): r for r, x in enumerate(got["global_time"].to_numpy())}
        used = [got[P["fate"]["used"]][row_of[float(x)]].as_py() if float(x) in row_of else None for x in times]
    except Exception:                            # noqa: BLE001 -- a run without the column: not recorded
        pass
    ok = B["check"]
    ticks = [k for k in idx if 0 <= k < len(run.times)]
    seen = {"lost": None, "min": None}
    if free and gone:
        seen = _seen_half_life(*[[np.nan if x is None else x for x in v] for v in (free, gone)], times)
    return {
        "recorded": True, "gone": gone, "free": free,
        "held": [{"id": base_of(p["where"]) if p["kind"] != "machinery" else None, "kind": p["kind"], "mean": p["mean"],
                  "name": called(base_of(p["where"])) if p["kind"] != "machinery" else p["where"].replace("_", " ")}
                 for p in held if p["kind"] != "free" and p["mean"] > 0],
        "half_life": {"model": m.get("half_life_min"), "source": ms.get("half_life"), **seen},
        "kinds": len(B["n"]), "all": at_ticks(B["gone"]), "back": at_ticks(B["back"]), "used": used, "notes": P["fate"].get("notes") or [],
        "check": None if ok is None else {"ticks": len(ticks), "agree": int(ok[ticks].sum())}}


_READING: dict = {}             # (run name, process) -> the check over all proteins


def _reading(h, run, P, qs):
    """The Process card's "template": molecules (ribosomes) that start on an mRNA at a gene, read along it and leave at the
    gene's end with a finished protein (whole_cell PROCESSES). Without id: each protein, with how many started making it over
    the run, most first. With id, at each tick: how many started, how many are making it (and how many of those on an mRNA
    still being made), how many finished (what the process added to the protein, in the run's record), and how many were lost
    with their mRNA; and what then becomes of the copies (``_protein_fate``). The lost ones are worked out: those there before + started - finished - those there after. The protein's
    copies; the units that carry its gene; and how many mRNAs of these there are, finished and still being made.

    ``check``: the lost ones of all proteins, added up, against the run's own count of them."""
    head = {"key": P["key"], "label": P["label"], "picture": P["picture"], "what": P["what"]}
    reg = h.regulation() if h.regulation else None
    series = h._series_of(run)
    if reg is None or series is None or "p_init" not in series.a:
        return h._json({**head, "error": f"this run did not record how many {P['what'][1]} started making each protein"}, 404)
    from viva_wholecell_explorer.regulation import base_of
    times = _series(h, run, _spec(h)).time
    pos = {float(t): k for k, t in enumerate(run.times)}
    idx = np.array([pos.get(float(t), -1) for t in times], dtype=int)

    def called(mid):
        x = h.index.entries.get(mid) or {}
        gene = (x.get("gene") or {}).get("symbol") or reg["cistrons"][reg["monomers"][mid]["cistron"]].get("gene_id")
        return x.get("short") or x.get("name") or mid, gene

    eid = qs.get("id")
    if not eid:
        rows = series.rows[idx[idx >= 0]]
        rows = rows[rows >= 0]
        began = np.asarray(series.a["p_init"][:, rows[series.valid["p_init"][rows]]]).sum(axis=1)
        broken = (_broken_of(h, run, P, reg) or {}).get("n") or {}
        out = [{"id": mid, "made": called(mid)[0], "gene": called(mid)[1], "started": int(began[m["index"]]), "gone": broken.get(mid)}
               for mid, m in reg["monomers"].items()]
        out.sort(key=lambda x: -x["started"])
        return h._json({**head, "ticks": len(times), "reactions": out})
    m = reg["monomers"].get(base_of(eid))
    if m is None:
        return h._json({"error": f"{eid!r} is not one of the model's proteins"}, 404)
    mid, j = base_of(m["id"]), m["index"]
    name, gene = called(mid)

    def ticks(key, i=j):
        if key not in series.a:
            return None
        s, have = series._series(key, i)
        return [None if k < 0 or not have[k] else int(s[k]) for k in idx]

    def at_ticks(v):
        return None if v is None else [None if k < 0 or k >= len(v) or not np.isfinite(v[k]) else int(round(v[k])) for k in idx]
    started, on, nascent = ticks("p_init"), ticks("p_ribo"), ticks("p_ribo_partial")
    finished = at_ticks(run.writer_delta(m["id"], P["writer"]) if getattr(run, "writer_delta", None) else None)
    lost = None
    if on and finished:
        lost = [None]
        for i in range(1, len(idx)):
            v = [on[i - 1], started[i], finished[i], on[i]]
            lost.append(None if None in v or idx[i] < 0 or idx[i] != idx[i - 1] + 1 else v[0] + v[1] - v[2] - v[3])

    scalars, want = {}, list(dict.fromkeys([c["column"] for c in P.get("cell") or []] + ([P["lost"]] if P.get("lost") else [])))
    try:
        got = run_view.history_table(run, ["global_time", *want])
        row_of = {float(x): r for r, x in enumerate(got["global_time"].to_numpy())}
        scalars = {c: [got[c][row_of[float(x)]].as_py() if float(x) in row_of else None for x in times]
                   for c in want if c in got.column_names}
    except Exception:                            # noqa: BLE001 -- a run without the columns: not recorded
        pass
    key = (run.name, P["key"])
    with _LOCK:
        check = _READING.get(key, False)
    if check is False:
        check = _reading_lost(run, series, reg, P, idx, scalars.get(P.get("lost")))
        with _LOCK:
            _READING[key] = check

    # the units that carry its gene (those with any mRNA in this run, where it counts them, else all), and how many mRNAs of
    # them there are, finished and still being made: those that can be translated, as the run counts them
    units, mrnas = [], {"mrna_tu_full": [], "mrna_tu_partial": []}
    for u in reg["cistrons"][m["cistron"]]["tus"]:
        t = reg["tus"][u]
        n = [ticks(k, t["mrna_pos"]) if t.get("mrna_pos", -1) >= 0 else None for k in mrnas]
        for v, k in zip(n, mrnas):
            mrnas[k].append(v)
        x = h.index.entries.get(base_of(t["id"])) or {}
        units.append({"index": u, "id": base_of(t["id"]), "name": x.get("short") or x.get("name") or base_of(t["id"]),
                      "used": None in n or any(any(v) for v in n)})
    if any(x["used"] for x in units):
        units = [x for x in units if x["used"]]

    def summed(vs):
        return None if not vs or None in vs else [None if None in x else sum(x) for x in zip(*vs)]
    copies, _ = series.protein_total(mid)
    return h._json({
        **head, "id": mid, "name": name, "gene": gene, "index": j, "length": m.get("length"), "where": _where(h, mid),
        "started": started, "on": on, "nascent": nascent, "finished": finished, "lost": lost, "copies": at_ticks(copies),
        "templates": [{k: x[k] for k in ("index", "id", "name")} for x in units],
        "mrnas": {"full": summed(mrnas["mrna_tu_full"]), "nascent": summed(mrnas["mrna_tu_partial"])},
        # the process whose card shows these units being transcribed, where the model declares one
        "made_by": next((p["key"] for p in (_spec(h) or {}).get("processes") or [] if p["picture"] == "track"), None),
        "notes": P.get("notes") or [], "fate": _protein_fate(h, run, P, reg, series, idx, times, m, mid),
        "cell": [{"label": c["label"], "about": c.get("about"), "v": scalars.get(c["column"])} for c in P.get("cell") or []], "check": check})


_CUTS: dict = {}                # (run name, process) -> the checks over all the RNAs that are cut


def _pieces(h, run, P, qs):
    """The Process card's "pieces": RNAs that are cut into the mature RNAs on them (whole_cell PROCESSES). Without id: each,
    with how many were cut over the run, most first. With id, at each tick: how many were cut, and how many there were at
    its end, finished and not cut yet (``waiting``); how many of all of them were cut (``all``); each enzyme it needs, with
    how many there were. ``pieces``: the mature RNAs on it, in order, each with where on it it begins (nt from its start) and
    its length; ``trimmed``: the nucleotides on it that are in none.

    ``next``: at how many ticks every RNA of every kind waiting at the end of the one before was cut, and no other.
    ``checked``: at how many the nucleotides trimmed, those of the RNAs cut added up, are the run's own count."""
    head = {"key": P["key"], "label": P["label"], "picture": P["picture"]}
    reg = h.regulation() if h.regulation else None
    series = h._series_of(run)
    if reg is None or series is None or "processed" not in series.a:
        return h._json({**head, "error": "this run did not record how many of each RNA were cut"}, 404)
    from viva_wholecell_explorer.regulation import base_of
    times = _series(h, run, _spec(h)).time
    pos = {float(t): k for k, t in enumerate(run.times)}
    idx = np.array([pos.get(float(t), -1) for t in times], dtype=int)
    tus, roles = reg["tus"], h._rna_roles()
    mine = [u for u, t in enumerate(tus) if t.get("unproc_pos", -1) >= 0]

    def called(e):
        x = h.index.entries.get(base_of(e)) or {}
        return x.get("short") or x.get("name") or base_of(e)

    # ticks x RNAs, NaN where not recorded
    rows = np.where(idx >= 0, np.asarray(series.rows)[idx], -1)
    ok = rows >= 0
    ok[ok] = np.asarray(series.valid["processed"])[rows[ok]]
    cut = np.full((len(idx), len(mine)), np.nan)
    cut[ok] = np.asarray(series.a["processed"], dtype=float)[[tus[u]["unproc_pos"] for u in mine]][:, rows[ok]].T
    uid = qs.get("id")
    if not uid:
        n = np.nansum(cut, axis=0)
        out = [{"id": base_of(tus[u]["id"]), "made": called(tus[u]["id"]), "cut": int(n[k])} for k, u in enumerate(mine)]
        out.sort(key=lambda x: -x["cut"])
        return h._json({**head, "ticks": len(times), "reactions": out})
    u = reg["tu_index"].get(base_of(uid))
    if u not in mine:
        return h._json({"error": f"{uid!r} is not one of the RNAs the model cuts into mature ones"}, 404)
    t, me = tus[u], base_of(tus[u]["id"])

    def pieces(v):
        """The mature RNAs on a unit, in order along it: [id, begins, length]."""
        x, rp = tus[v], sum((h._model_facts(run) or {}).get("replichores") or (0, 0))
        out = []
        for m in (roles["tu"].get(base_of(x["id"])) or {}).get("makes") or []:
            g = roles["cistrons"][m]
            a = (g["start"] - x["coordinate"]) * (1 if x["forward"] else -1)
            out.append((m, a + rp if a < 0 else a, g["length"]))         # across the terminus the numbering starts again
        return sorted(out, key=lambda p: p[1])

    def waits(v):
        n = run.bulk_counts(tus[v]["id"]) if getattr(run, "bulk_counts", None) else None
        return np.array([np.nan if n is None or k < 0 or k >= len(n) else n[k] for k in idx], dtype=float)
    columns, want = {}, [P["enzymes"], P["trimmed"]]
    try:
        got = run_view.history_table(run, ["global_time", *want])
        row_of = {float(x): r for r, x in enumerate(got["global_time"].to_numpy())}
        columns = {c: [got[c][row_of[float(x)]].as_py() if float(x) in row_of else None for x in times]
                   for c in want if c in got.column_names}
    except Exception:                            # noqa: BLE001 -- a run without the columns: not recorded
        pass
    key = (run.name, P["key"])
    with _LOCK:
        checks = _CUTS.get(key)
    if checks is None:
        left = np.stack([waits(v) for v in mine], axis=1)
        after = np.array([i for i in range(1, len(idx)) if idx[i] >= 0 and idx[i] == idx[i - 1] + 1], dtype=int)
        after = after[np.isfinite(cut[after]).all(axis=1) & np.isfinite(left[after - 1]).all(axis=1)]
        off = np.array([tus[v]["length"] - sum(p[2] for p in pieces(v)) for v in mine], dtype=float)
        told = [i for i, x in enumerate(columns.get(P["trimmed"]) or []) if x is not None and np.isfinite(cut[i]).all()]
        checks = {"kinds": len(mine), "next": {"ticks": len(after), "agree": int((cut[after] == left[after - 1]).all(axis=1).sum())},
                  "checked": {"ticks": len(told), "agree": sum(int(cut[i] @ off) == columns[P["trimmed"]][i] for i in told)}}
        with _LOCK:
            _CUTS[key] = checks
    names, counts = (h._model_facts(run).get("ids") or {}).get(P["enzymes_of"]) or [], columns.get(P["enzymes"])
    needs = roles.get("cut_by")
    on = pieces(u)
    by_id = {c["id"]: c for c in reg["cistrons"]}
    copies = None
    if "copies" in series.a:
        s, have = series._series("copies", u)
        copies = [None if k < 0 or not have[k] else int(s[k]) for k in idx]
    return h._json({
        **head, "id": me, "name": called(me), "index": u, "length": t["length"], "copies": copies,
        "cut": _ints(cut[:, mine.index(u)]), "waiting": _ints(waits(u)), "all": _ints(cut.sum(axis=1)),
        "pieces": [{"id": m, "name": called(m), "gene": ((h.index.entries.get(m) or {}).get("gene") or {}).get("symbol")
                    or (by_id.get(m) or {}).get("gene_id") or m, "kind": roles["cistrons"][m]["kind"], "at": a, "length": n,
                    "counted_as": _standard_of(h, reg, by_id.get(m) or {})} for m, a, n in on],
        "trimmed": t["length"] - sum(p[2] for p in on),
        # None: the model build does not tell which it needs
        "enzymes": None if needs is None else [
            {"id": base_of(e), "name": called(e), "count": None if counts is None or e not in names else
             [None if x is None else int(x[names.index(e)]) for x in counts]} for e in needs.get(me) or []],
        # the process whose card shows this RNA being made, where the model declares one
        "made_by": next((p["key"] for p in (_spec(h) or {}).get("processes") or [] if p["picture"] == "track"), None), **checks})


def process(h, qs):
    """GET /api/player-process?run=&key=[&id=]: one process drawn as its own picture, for the Cell player.

    Without id: each of the process's reactions, with what it makes and how many times it happened over the run, most
    first. With id (a reaction): at each of the player's ticks, how many times it happened (the run's listener), the
    count of each of its reactants and of what it makes (the run's own record), the other processes' changes to what it
    makes, and a check: the process's recorded change to what the reaction makes equals the events × stoichiometry of
    all the process's reactions that make or use it. A tick not recorded is None.

    A "binding" is a reversible reaction: its events are net (forward − back, so they can be negative), read from what
    the process did to a molecule that is this reaction's alone (``_net_events``), and checked against what the process
    did to every molecule of the reaction."""
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    P = _process(h, qs.get("key", ""))
    if P is None:
        return h._json({"error": f"{h._model_name()}: no picture declared for process {qs.get('key', '')!r}"}, 404)
    if P.get("picture") not in ("assembly", "binding", "relay", "occupancy", "sites", "track", "template", "rounds", "pieces"):
        return h._json({"error": f"picture {P.get('picture')!r} is not one the player draws"}, 404)
    spec = _spec(h)
    if spec is None or not run_view.CellSeries.available(run):
        return h._json({"error": "no listener time series recorded for this run (requires Parquet output)"}, 404)
    if P["picture"] == "sites":                  # nothing in it is read by its place in the model's lists: any build's run
        return _sites(h, run, P, qs)
    if P["picture"] == "rounds":                 # the same
        return _rounds(h, run, P, qs)
    if not h._same_layout(run):
        return h._json({"error": "recorded with a model build whose layout is not this one's: its reactions cannot be "
                                 "matched to this model's, so they are not read"}, 409)
    if P["picture"] == "relay":
        return _relay(h, run, P, qs)
    if P["picture"] == "occupancy":
        return _occupancy(h, run, P, qs)
    if P["picture"] == "track":
        return _track(h, run, P, qs)
    if P["picture"] == "template":
        return _reading(h, run, P, qs)
    if P["picture"] == "pieces":
        return _pieces(h, run, P, qs)
    times = _series(h, run, spec).time
    rids = _reactions_of(h, P)
    net = P["picture"] == "binding"
    E = _net_events(h, run, P, rids, times) if net else _events(h, run, P, len(times), times)
    if "why" in E:
        return h._json({"key": P["key"], "label": P["label"], "error": E["why"]}, 404)
    ev, rec = E["ev"], E["rec"]
    if ev.shape[1] != len(rids):
        return h._json({"key": P["key"], "label": P["label"],
                        "error": f"the run recorded {ev.shape[1]:,} reactions' events, the model has {len(rids):,} "
                                 f"{P['reactions']} reactions: they cannot be matched"}, 409)
    rid = qs.get("id")
    if not rid:
        up, back = np.where(rec, ev, 0).clip(0).sum(axis=0), -np.where(rec, ev, 0).clip(None, 0).sum(axis=0)
        some = rec.any(axis=0)
        out = []
        for j, r in enumerate(rids):
            eq = h.index.reaction(r) or {}
            made = _main_product(h, eq.get("right") or []) or {}
            out.append({"id": r, "made": made.get("name") or r, "made_id": made.get("id"),
                        "of": " + ".join(p.get("short") or p["name"] for p in eq.get("left") or []),
                        "formed": int(up[j]) if some[j] else None, **({"back": int(back[j]) if some[j] else None} if net else {})})
        out.sort(key=lambda x: (x["formed"] is None, -((x["formed"] or 0) + (x.get("back") or 0))))
        return h._json({"key": P["key"], "label": P["label"], "picture": P["picture"],
                        "ticks_recorded": int(rec[:, some].all(axis=1).sum()) if some.any() else 0, "ticks": len(times), "reactions": out})
    if rid not in rids:
        return h._json({"error": f"{rid!r} is not one of the {P['reactions']} reactions"}, 404)
    j = rids.index(rid)
    eq = h.index.reaction(rid)
    events = [int(x) if ok else None for x, ok in zip(ev[:, j], rec[:, j])]
    # the run's own record: counts after each verified tick, at the player's ticks
    ledger = getattr(run, "bulk_counts", None) is not None and getattr(run, "times", None) is not None
    at = None
    if ledger:
        idx = {float(x): k for k, x in enumerate(run.times)}
        at = [idx.get(float(t)) for t in times]
    main = _main_product(h, eq["right"])
    parts = [dict(p, role="used") for p in eq["left"]] + [dict(p, role="made" if p is main else "also") for p in eq["right"]]
    for p in parts:
        p["count"] = _per_tick(run.bulk_counts(p["species"]), at) if ledger else None
        p["small"] = (h.index.entries.get(p["id"]) or {}).get("kind") == "metabolite"
    made = main["species"] if main else None
    # the process's other reactions that make or use what this one makes (a larger complex built from it): at each tick
    # their events × its stoichiometry in them, together, and each of those reactions, by what they make
    rest, rest_of = None, []
    if made:
        others_r = [(k2, r2, h.index.reactions[r2]["stoich"][made]) for k2, r2 in enumerate(rids)
                    if r2 != rid and h.index.reactions[r2]["stoich"].get(made)]
        if others_r:
            tot = _by_events(ev, rec, rids, h.index.reactions, made, but=rid)
            for _, r2, c in others_r:
                e2 = h.index.reaction(r2) or {}
                rest_of.append({"id": r2, "made": ((e2.get("right") or [{}])[0]).get("name") or r2, "coeff": c})
            known = rec[:, [k2 for k2, _, _ in others_r]].all(axis=1)
            rest = [int(round(x)) if ok else None for x, ok in zip(tot, known)]
    others, check = [], None
    if ledger and made:
        for w in run.writers:
            name = w["path"].rsplit("/", 1)[-1]
            d = run.writer_delta(made, name)
            if d is None or not np.any(d):
                continue
            if name == P.get("writer") and net:
                continue                         # checked below, molecule by molecule
            if name == P.get("writer"):
                # what the events say the process did to it: each of its reactions that makes or uses it, × its stoichiometry
                want = _by_events(ev, rec, rids, h.index.reactions, made)
                got = np.array([np.nan if a is None or a >= len(d) else d[a] for a in at])
                ok = np.isfinite(got) & rec.all(axis=1)
                check = {"ticks": int(ok.sum()), "agree": int((np.abs(got[ok] - want[ok]) < 0.5).sum()),
                         "reactions": int(sum(1 for r2 in rids if h.index.reactions[r2]["stoich"].get(made)))}
                continue
            others.append({"writer": w.get("label") or name, "change": _per_tick(d, at)})
    if net and E["source"] == "record" and E["basis"][j]:
        ok, same = np.ones(len(times), dtype=bool), np.ones(len(times), dtype=bool)
        for p in parts:
            d = run.writer_delta(p["species"], P["writer"])
            got = np.array([np.nan if d is None or a is None or a >= len(d) else d[a] for a in at], dtype=float)
            ks = [k2 for k2, r2 in enumerate(rids) if h.index.reactions[r2]["stoich"].get(p["species"])]
            ok &= np.isfinite(got) & rec[:, ks].all(axis=1)
            same &= np.abs(np.where(np.isfinite(got), got, 0) - _by_events(ev, rec, rids, h.index.reactions, p["species"])) < 0.5
        check = {"ticks": int(ok.sum()), "agree": int((ok & same).sum()), "molecules": len(parts)}
    others.sort(key=lambda o: -sum(abs(x) for x in o["change"] if x is not None))
    return h._json({"key": P["key"], "label": P["label"], "id": rid, "equation": eq, "parts": parts,
                    "events": events, "rest": rest, "rest_of": rest_of, "others": others, "check": check, "counted": ledger,
                    "picture": P["picture"], **(_binding(h, E, rids, j, eq) if net else {})})
