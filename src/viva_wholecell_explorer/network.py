"""The model's metabolic network, drawn whole, as global metabolic maps draw metabolism, grouped.

The network is the model's own (its metabolism's reactions, model_facts): each reaction entry the model's flux solver
lists (a direction, an enzyme's copy, a substrate's instance) is an entry of one reaction (``base_reaction``), and the
page draws one line a reaction. Compounds the model declares cofactors (ATP, water, protons ...) are named on each
reaction rather than drawn: as nodes they would tie the whole network into one knot.

Grouping: by pathway where this machine has a pathway list (made here by the model's builder from its reference
database, never shipped), a reaction in several pathways drawn in each; every other reaction by how it connects -- moving
metabolites between compartments (transport), or sharing metabolites with others (a group a connected set, cut to
a readable size). Each section is drawn on its own (network_map: metabolites as circles, each reaction a line from its
main substrate to its main product, a loop of reactions a circle, the rest in layers; the same every time), and the page
packs them by category onto one canvas, so the whole network is there at once and each part reads when zoomed in.
"""
from __future__ import annotations

import re
from collections import Counter

import numpy as np

from viva_wholecell_explorer import network_map

LAYOUT_VERSION = 53                   # rises when the layout's shape or method changes (kept layouts are remade)
GROUP_MAX = 30                       # reactions in a group made by connection, at most (a pathway is as it is)
LINKED_MAX = 200                     # ... and where the model has no pathway list (its whole metabolism)
COMMON = 0.015                       # a metabolite this share of reactions use: a cofactor, where a model names none
COMMON_LEAST = 20                    # ... and at least this many (in a small model, a share is a few reactions)
MIN_WIDTH = 600.0                    # an overview region at least this wide (the page widens one for its title)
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


def common(stoich: dict, share: float = COMMON) -> list:
    """The metabolites (no compartment) at least ``share`` of the model's reactions use, and at least COMMON_LEAST:
    for a model that names no cofactors, the ones to name on each reaction rather than draw (protons, water,
    phosphate, ATP and the like)."""
    n: Counter = Counter()
    for st in stoich.values():
        n.update({species_base(sp) for sp, c in st.items() if c})
    return sorted(b for b, k in n.items() if k >= max(share * len(stoich), COMMON_LEAST))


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
                    "section": g.get("section") or "Pathways", "category": g.get("category"),
                    "reactions": rx, "primaries": prim})
        placed.update(rx)
    rest = sorted(r for r in net if r not in placed)
    transport = [r for r in rest if len({compartment(sp) for sp in net[r]["mets"]} - {None}) > 1]
    for k in range(0, len(transport), GROUP_MAX):
        out.append({"id": f"transport:{k // GROUP_MAX}", "name": "transport", "kind": "transport", "classes": [],
                    "section": "Transport between compartments", "category": "Transport",
                    "reactions": transport[k:k + GROUP_MAX], "primaries": {}})
    others = [r for r in rest if r not in set(transport)]
    # connected sets: reactions sharing a metabolite, cut into pieces of at most GROUP_MAX (with no pathway list,
    # where they are the whole of the model's metabolism: LINKED_MAX) in the order a breadth-first walk meets them
    # (neighbours stay together)
    cap = GROUP_MAX if pathways else LINKED_MAX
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
        for k in range(0, len(order), cap):
            piece = order[k:k + cap]
            out.append({"id": f"connected:{piece[0]}", "name": None, "kind": "connected", "classes": [],
                        "section": "Not in a pathway: connected by shared metabolites",
                        "category": "Not in a pathway" if pathways else "Metabolism",      # no list: it is all of it
                        "reactions": piece, "primaries": {}})
    for k in range(0, len(alone), GROUP_MAX):
        out.append({"id": f"alone:{k // GROUP_MAX}", "name": "reactions sharing no metabolite with another", "kind": "alone",
                    "classes": [], "section": "Not in a pathway: isolated (no shared metabolite)", "category": "Not in a pathway",
                    "reactions": alone[k:k + GROUP_MAX], "primaries": {}})
    return out


MERGE_BELOW = 3                       # pathway sections with fewer pathways are drawn together, as "Other pathways"
_KIND_ORDER = {"pathway": 0, "transport": 1, "connected": 2, "alone": 3}


def sections(grps: list) -> list:
    """The network's sections (what the page offers first): each {"name", "kind", "pathways": [{"id", "name",
    "reactions"}], "reactions": [...] (each once), "primaries": {reaction: [species]}}: a section a class of pathways
    (the few-pathway ones together), then transport, then the reactions grouped by what they share; largest first.
    Without a pathway list, each group of reactions sharing metabolites is a section of its own (what the overview
    draws), not all of them one."""
    by: dict = {}
    linked = [g for g in grps if g["kind"] == "connected"] if not any(g["kind"] == "pathway" for g in grps) else []
    for g in grps:
        name = g.get("section") or g["kind"]
        if g in linked:
            name = "Reactions linked by shared metabolites" + (f" ({linked.index(g) + 1} of {len(linked)})" if len(linked) > 1 else "")
        sec = by.setdefault(name, {"name": name, "kind": g["kind"], "category": g.get("category"), "pathways": [],
                                   "reactions": [], "primaries": {}})
        if g in linked and len(linked) > 1:      # the overview's title of it: its number (the same long name on each
            sec["short"] = str(linked.index(g) + 1)                                  # of them leaves no room for the drawings)
        if g["kind"] == "pathway":
            sec["pathways"].append({"id": g["id"], "name": g["name"], "reactions": g["reactions"]})
        for r in g["reactions"]:
            if r not in sec["reactions"]:
                sec["reactions"].append(r)
        for r, (a, b) in g.get("primaries", {}).items():
            sec["primaries"].setdefault(r, [])
            sec["primaries"][r] = list(dict.fromkeys(sec["primaries"][r] + a + b))
    # the few-pathway classes together, within their category (its sections' colour and place stay theirs)
    few: dict = {}
    for k, v in by.items():
        if v["kind"] == "pathway" and len(v["pathways"]) < MERGE_BELOW:
            few.setdefault(v.get("category"), []).append(k)
    for cat, ks in few.items():
        if len(ks) < 2:
            continue
        name = f"Other: {cat.lower()}" if cat else "Other pathways"
        other = {"name": name, "kind": "pathway", "category": cat, "pathways": [], "reactions": [], "primaries": {}}
        for k in ks:
            v = by.pop(k)
            other["pathways"] += v["pathways"]
            other["reactions"] += [r for r in v["reactions"] if r not in other["reactions"]]
            for r, sp in v["primaries"].items():
                other["primaries"][r] = list(dict.fromkeys(other["primaries"].get(r, []) + sp))
        by[name] = other
    return sorted(by.values(), key=lambda v: (_KIND_ORDER.get(v["kind"], 9), v["name"].startswith("Other"),
                                              -len(v["pathways"]), -len(v["reactions"]), v["name"]))




def layout(net: dict, grps: list, formulas: "dict | None" = None) -> dict:
    """Each section drawn as a global metabolic map draws a pathway (network_map): its metabolites as circles, each
    reaction a line from its main substrate to its main product, a loop of reactions a circle, at least MIN_WIDTH wide.
    {"sections": [{"name", "kind", "category", "pathways", "n_reactions", "size", "rad", "rnodes": [[reaction, x, y]],
    "mnodes": [[species, x, y]], "edges": [[rnode, mnode, side]], "lines", "arcs"}] (network_map.draw), "regions":
    [the sections the overview draws: the pathway sections; with none, the groups of linked reactions]}."""
    prim: dict = {}
    for g in grps:
        for r, (a, b) in g.get("primaries", {}).items():
            prim.setdefault(r, (list(a), list(b)))
    shared = Counter(species_base(sp) for r in net for sp in net[r]["mets"])
    carry = network_map.carriers(net)
    # each metabolite's carbon atoms, from its formula where the model gives one: what a reaction's line pairs by
    carbon = {b: c for b, f in (formulas or {}).items() if (c := network_map.carbons(f)) is not None}
    out = []
    for sec in sections(grps):
        d = network_map.draw(net, sec["reactions"], prim, shared, carry, carbon)
        dx = max(0.0, MIN_WIDTH - d["size"][0]) / 2
        if dx:
            for n in d["mnodes"] + d["rnodes"]:
                n[1] = round(n[1] + dx, 1)
            for v in d["lines"]:
                v[1::2] = [round(x + dx, 1) for x in v[1::2]]
            for a in d["arcs"]:
                a[1] = round(a[1] + dx, 1)
            d["size"][0] = MIN_WIDTH
        out.append({"name": sec["name"], "short": sec.get("short"), "kind": sec["kind"], "category": sec.get("category"),
                    "pathways": sec["pathways"], "n_reactions": len(sec["reactions"]), **d})
    # the overview: the pathway sections; with none, the groups of linked reactions (transport and the reactions
    # sharing no metabolite are listed beside it); with none of those either, everything
    regions = ([k for k, s in enumerate(out) if s["kind"] == "pathway"]
               or [k for k, s in enumerate(out) if s["kind"] == "connected"] or list(range(len(out))))
    return {"sections": out, "regions": regions}


def unchanging(v: np.ndarray) -> bool:
    """Whether every reaction's flux is the same at every tick it was recorded (more than one tick, and at least
    one reaction carrying flux): a run whose fluxes do not change over time."""
    if v.ndim != 2 or v.shape[0] == 0 or v.shape[1] < 2:
        return False
    with np.errstate(all="ignore"):
        hi, lo = np.nanmax(v, axis=1), np.nanmin(v, axis=1)
    seen = np.isfinite(hi)
    return bool(seen.any() and np.all(hi[seen] == lo[seen]))


def net_flux(net: dict, rxn_ids: list, flux_t: np.ndarray) -> "tuple[list, np.ndarray]":
    """Each reaction carrying any flux in the run, and its net flux at every tick (its entries' fluxes added, each
    turned to the reaction's direction; a tick one of them did not record: NaN). One never recorded is kept, as NaN:
    left out, it would pass for one without flux."""
    at = {e: j for j, e in enumerate(rxn_ids)}
    names, rows = [], []
    for b in sorted(net):
        js = [(at[e], s) for e, s in net[b]["entries"] if e in at]
        if not js:
            continue
        v = sum(s * flux_t[j].astype(np.float64) for j, s in js)
        if np.nansum(np.abs(v)) > 0 or (len(v) and np.isnan(v).all()):
            names.append(b)
            rows.append(v)
    return names, (np.vstack(rows) if rows else np.zeros((0, flux_t.shape[1])))
