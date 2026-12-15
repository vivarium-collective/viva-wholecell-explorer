"""The model's metabolic network, drawn whole: one node per reaction, its metabolites around it, grouped.

The network is the model's own (its metabolism's reactions, model_facts): each reaction entry the model's flux solver
lists (a direction, an enzyme's copy, a substrate's instance) is an entry of one reaction (``base_reaction``), and the
page draws one node a reaction. Compounds the model declares cofactors (ATP, water, protons ...) are named on each
reaction rather than drawn: as nodes they would tie the whole network into one knot.

Grouping: by pathway where this machine has a pathway list (made here by the model's builder from its reference
database, never shipped), a reaction in several pathways drawn in each; every other reaction by how it connects -- moving
metabolites between compartments (transport), or sharing metabolites with others (a group a connected set, cut to
a readable size). Each group is laid out on its own (a force layout, the same every time) and the groups are packed
onto one canvas, so the whole network is there at once and each part reads on its own when zoomed in.
"""
from __future__ import annotations

import re

import numpy as np

LAYOUT_VERSION = 5                   # rises when the layout's shape or method changes (kept layouts are remade)
GROUP_MAX = 30                       # reactions in a group made by connection, at most (a pathway is as it is)
SPACING = 60.0                       # between neighbouring nodes in a group, in canvas units
PAD = 50.0                           # a group's margin, around its nodes and under its title
_TAG = re.compile(r"^(.*)\[([^\]]+)\]$")


def species_base(sp: str) -> str:
    m = _TAG.match(sp)
    return m.group(1) if m else sp


def compartment(sp: str) -> "str | None":
    m = _TAG.match(sp)
    return m.group(2) if m else None


def reactions(stoich: dict, base_of: dict, cofactors) -> dict:
    """The network's reactions: {reaction: {"entries": [[entry, sign]], "mets": {species: coefficient},
    "cofactors": [species]}}. An entry's sign turns its flux into the reaction's direction (that of its first entry
    named as the reaction itself, else of its first entry): -1 where it runs the other way."""
    cof = set(cofactors or ())
    by: dict = {}
    for e in sorted(stoich):
        by.setdefault(base_of.get(e, e), []).append(e)
    out = {}
    for b, es in by.items():
        rep = next((e for e in es if e == b), es[0])
        ref = stoich[rep]
        entries = []
        for e in es:
            st = stoich[e]
            shared = [sp for sp in st if sp in ref and ref[sp] and st[sp] and species_base(sp) not in cof] or \
                     [sp for sp in st if sp in ref and ref[sp] and st[sp]]
            sign = -1 if shared and np.sign(st[shared[0]]) != np.sign(ref[shared[0]]) else 1
            entries.append([e, sign])
        mets: dict = {}
        for e, sign in entries:                              # every metabolite any entry uses, on the reaction's sides
            for sp, c in stoich[e].items():
                if c and species_base(sp) not in cof and sp not in mets:
                    mets[sp] = float(np.sign(c) * sign)
        cofs = sorted({sp for e, _ in entries for sp in stoich[e] if species_base(sp) in cof})
        out[b] = {"entries": entries, "mets": mets, "cofactors": cofs}
    return out


def groups(net: dict, pathways: "dict | None" = None) -> list:
    """The network's groups, each {"id", "name", "kind" ("pathway" | "transport" | "connected" | "alone"),
    "classes", "reactions": [...], "primaries": {reaction: [[species], [species]]}}: the pathways first (each with the
    model's reactions it lists), then every other reaction by how it connects."""
    out, placed = [], set()
    for g in (pathways or {}).get("groups", []):
        rx = [r for r in g["reactions"] if r in net]
        if not rx:
            continue
        prim = {}
        for r in rx:                                         # its main metabolites, as the model's species
            p = (g.get("primaries") or {}).get(r)
            if p:
                pick = lambda ids: [sp for sp in net[r]["mets"] if species_base(sp) in set(ids)]   # noqa: E731
                if pick(p[0]) and pick(p[1]):
                    prim[r] = [pick(p[0]), pick(p[1])]
        out.append({"id": g["id"], "name": g["name"], "kind": "pathway", "classes": g.get("classes", []),
                    "section": g.get("section") or "Pathways", "reactions": rx, "primaries": prim})
        placed.update(rx)
    rest = sorted(r for r in net if r not in placed)
    transport = [r for r in rest if len({compartment(sp) for sp in net[r]["mets"]} - {None}) > 1]
    for k in range(0, len(transport), GROUP_MAX):
        out.append({"id": f"transport:{k // GROUP_MAX}", "name": "transport", "kind": "transport", "classes": [],
                    "section": "Transport between compartments",
                    "reactions": transport[k:k + GROUP_MAX], "primaries": {}})
    others = [r for r in rest if r not in set(transport)]
    # connected sets: reactions sharing a metabolite, cut into pieces of at most GROUP_MAX in the order a
    # breadth-first walk meets them (neighbours stay together)
    users: dict = {}
    for r in others:
        for sp in net[r]["mets"]:
            users.setdefault(sp, []).append(r)
    seen, alone = set(), []
    for r0 in others:
        if r0 in seen:
            continue
        order, queue = [], [r0]
        seen.add(r0)
        while queue:
            r = queue.pop(0)
            order.append(r)
            for sp in sorted(net[r]["mets"]):
                for q in users[sp]:
                    if q not in seen:
                        seen.add(q)
                        queue.append(q)
        if len(order) == 1:
            alone.append(order[0])
            continue
        for k in range(0, len(order), GROUP_MAX):
            piece = order[k:k + GROUP_MAX]
            out.append({"id": f"connected:{piece[0]}", "name": None, "kind": "connected", "classes": [],
                        "section": "Not in a pathway: linked by shared metabolites",
                        "reactions": piece, "primaries": {}})
    for k in range(0, len(alone), GROUP_MAX):
        out.append({"id": f"alone:{k // GROUP_MAX}", "name": "reactions sharing no metabolite with another", "kind": "alone",
                    "classes": [], "section": "Not in a pathway: sharing no metabolite",
                    "reactions": alone[k:k + GROUP_MAX], "primaries": {}})
    return out


def _force(n: int, edges, iters: "int | None" = None) -> np.ndarray:
    """Positions for n nodes joined by edges (a Fruchterman-Reingold layout, started the same way each time, so
    the drawing is the same each time), about SPACING apart."""
    if n == 1:
        return np.zeros((1, 2))
    if iters is None:                     # fewer steps for a large piece: the same work, about, whatever its size
        iters = 200 if n <= 400 else max(40, int(200 * 400 / n))
    ang = np.arange(n) * 2.399963229728653                 # the golden angle: a spread-out, fixed start
    pos = np.c_[np.cos(ang), np.sin(ang)] * np.sqrt(np.arange(n) + 1)[:, None]
    k = 1.0
    E = np.asarray(edges, dtype=int).reshape(-1, 2)
    t = np.sqrt(n)
    for it in range(iters):
        d = pos[:, None, :] - pos[None, :, :]
        dist = np.sqrt((d ** 2).sum(-1)) + 1e-9
        disp = ((k * k / dist ** 2)[:, :, None] * d).sum(1)                 # every pair pushes apart
        if len(E):
            de = pos[E[:, 0]] - pos[E[:, 1]]
            le = np.sqrt((de ** 2).sum(-1)) + 1e-9
            f = (le / k)[:, None] * de                                      # each edge pulls together
            np.add.at(disp, E[:, 0], -f)
            np.add.at(disp, E[:, 1], f)
        disp -= pos * 0.08                                                  # a pull to the middle: groups stay compact
        ln = np.sqrt((disp ** 2).sum(-1)) + 1e-9
        pos += disp / ln[:, None] * np.minimum(ln, t)[:, None]
        t = max(0.02, t * 0.98)
    pos -= pos.mean(0)
    # scaled so that a line between a reaction and its metabolite is, typically, SPACING long (nodes without lines:
    # their nearest neighbour that far)
    if len(E):
        unit = float(np.median(np.sqrt(((pos[E[:, 0]] - pos[E[:, 1]]) ** 2).sum(-1))))
    else:
        d = np.sqrt(((pos[:, None, :] - pos[None, :, :]) ** 2).sum(-1)) + np.eye(n) * 1e18
        unit = float(np.median(d.min(1)))
    return pos * (SPACING / unit if unit > 0 else SPACING)


def _pieces(n: int, edges) -> list:
    """The connected pieces of a group's nodes (lists of node indices), largest first."""
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    by: dict = {}
    for i in range(n):
        by.setdefault(find(i), []).append(i)
    return sorted(by.values(), key=lambda p: (-len(p), p[0]))


def _arrange(n: int, edges) -> np.ndarray:
    """A group's nodes: each connected piece laid out on its own (_force), the pieces packed in rows, so pieces that
    share nothing sit side by side instead of being pushed apart."""
    pos = np.zeros((n, 2))
    pieces = _pieces(n, edges)
    placed = []
    for p in pieces:
        local = {v: k for k, v in enumerate(p)}
        e = [(local[a], local[b]) for a, b in edges if a in local]
        q = _force(len(p), e)
        q -= q.min(0)
        placed.append((p, q, q.max(0) + SPACING))
    area = sum(float(sz[0] * sz[1]) for _, _, sz in placed)
    width = max(max(float(sz[0]) for _, _, sz in placed), np.sqrt(area) * 1.3)
    x = y = row = 0.0
    for p, q, sz in placed:
        if x and x + sz[0] > width:
            x, y, row = 0.0, y + row, 0.0
        pos[p] = q + [x, y]
        x += float(sz[0])
        row = max(row, float(sz[1]))
    return pos


MERGE_BELOW = 3                       # pathway sections with fewer pathways are drawn together, as "Other pathways"
_KIND_ORDER = {"pathway": 0, "transport": 1, "connected": 2, "alone": 3}


def sections(grps: list) -> list:
    """The network's sections (what the page offers first): each {"name", "kind", "pathways": [{"id", "name",
    "reactions"}], "reactions": [...] (each once), "primaries": {reaction: [species]}}: a section a class of pathways
    (the few-pathway ones together), then transport, then the reactions grouped by what they share; largest first."""
    by: dict = {}
    for g in grps:
        name = g.get("section") or g["kind"]
        sec = by.setdefault(name, {"name": name, "kind": g["kind"], "pathways": [], "reactions": [], "primaries": {}})
        if g["kind"] == "pathway":
            sec["pathways"].append({"id": g["id"], "name": g["name"], "reactions": g["reactions"]})
        for r in g["reactions"]:
            if r not in sec["reactions"]:
                sec["reactions"].append(r)
        for r, (a, b) in g.get("primaries", {}).items():
            sec["primaries"].setdefault(r, [])
            sec["primaries"][r] = list(dict.fromkeys(sec["primaries"][r] + a + b))
    few = [k for k, v in by.items() if v["kind"] == "pathway" and len(v["pathways"]) < MERGE_BELOW]
    if len(few) > 1:
        other = {"name": "Other pathways", "kind": "pathway", "pathways": [], "reactions": [], "primaries": {}}
        for k in few:
            v = by.pop(k)
            other["pathways"] += v["pathways"]
            other["reactions"] += [r for r in v["reactions"] if r not in other["reactions"]]
            for r, sp in v["primaries"].items():
                other["primaries"][r] = list(dict.fromkeys(other["primaries"].get(r, []) + sp))
        by[other["name"]] = other
    return sorted(by.values(), key=lambda v: (_KIND_ORDER.get(v["kind"], 9), v["name"] == "Other pathways",
                                              -len(v["pathways"]), -len(v["reactions"]), v["name"]))


def layout(net: dict, grps: list) -> dict:
    """Each section laid out as one network: its reactions (each once) and their metabolites (their main ones where a
    pathway names them, else all but the cofactors), each connected piece on its own and the pieces packed together.
    {"sections": [{"name", "kind", "pathways", "n_reactions", "rnodes": [[reaction, x, y]], "mnodes": [[species, x,
    y]], "edges": [[rnode, mnode, side]], "size": [w, h]}]} (side: +1 the reaction makes it, -1 uses it)."""
    out = []
    for sec in sections(grps):
        rx = sec["reactions"]
        mets, edges = [], []
        idx: dict = {}
        for i, r in enumerate(rx):
            for sp in (sec["primaries"].get(r) or net[r]["mets"]):
                if sp not in net[r]["mets"]:
                    continue
                if sp not in idx:
                    idx[sp] = len(mets)
                    mets.append(sp)
                edges.append([i, idx[sp], int(net[r]["mets"][sp])])
        pos = _arrange(len(rx) + len(mets), [(i, len(rx) + j) for i, j, _ in edges])
        lo = pos.min(0) - PAD if len(pos) else np.zeros(2)
        pos = pos - lo
        size = (pos.max(0) + PAD).tolist() if len(pos) else [PAD, PAD]
        out.append({"name": sec["name"], "kind": sec["kind"], "pathways": sec["pathways"], "n_reactions": len(rx),
                    "rnodes": [[r, round(float(pos[i, 0]), 1), round(float(pos[i, 1]), 1)] for i, r in enumerate(rx)],
                    "mnodes": [[sp, round(float(pos[len(rx) + j, 0]), 1), round(float(pos[len(rx) + j, 1]), 1)]
                               for j, sp in enumerate(mets)],
                    "edges": edges, "size": [round(v, 1) for v in size]})
    return {"sections": out}


def net_flux(net: dict, rxn_ids: list, flux_t: np.ndarray) -> "tuple[list, np.ndarray]":
    """Each reaction carrying any flux in the run, and its net flux at every tick (its entries' fluxes added, each
    turned to the reaction's direction; a tick one of them did not record: NaN)."""
    at = {e: j for j, e in enumerate(rxn_ids)}
    names, rows = [], []
    for b in sorted(net):
        js = [(at[e], s) for e, s in net[b]["entries"] if e in at]
        if not js:
            continue
        v = sum(s * flux_t[j].astype(np.float64) for j, s in js)
        if np.nansum(np.abs(v)) > 0:
            names.append(b)
            rows.append(v)
    return names, (np.vstack(rows) if rows else np.zeros((0, flux_t.shape[1])))
