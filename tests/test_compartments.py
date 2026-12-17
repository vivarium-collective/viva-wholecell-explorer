"""The model's compartments (catalog.compartments, the Compartments page, and the lists' ``c:<tag>`` filters): what is
in each, as the model's name index says, and the reactions that move a molecule into or out of each."""
from __future__ import annotations

from types import SimpleNamespace

from viva_wholecell_explorer import catalog, server

# three compartments, named as a model might (not any model's), in the model's own order
COMPS = {"x": "inside", "y": "the wall", "z": "outside"}
# each molecule: its kind and its copies at the start in each compartment it is in
MOLECULES = {
    "A": ("metabolite", {"x": 3, "z": 0}),
    "B": ("metabolite", {"z": 11}),
    "P": ("protein", {"y": 5}),
    "P2": ("modified protein", {"x": 2}),
    "Q": ("complex", {"y": 13}),
    "R": ("tRNA", {"x": 7}),
    "O": ("other", {"x": 0, "y": 0, "z": 0}),
    "U": ("transcription unit", {"x": 1}),          # a stretch of the chromosome, not a molecule in a compartment
}
# what each reaction moves, as written: the same molecule (from, to), or one converted as it crosses
MOVES = {"r_move": [("A", "x", "z")], "r_cross": None, "r_stay": []}
CROSS = {"r_cross": ("y", "z")}


def _index():
    entries = {b: {"kind": k, "in_model": True, "name": b, "short": b, "total_count": sum(c.values()),
                   "compartments": [{"tag": t, "label": COMPS[t], "species": f"{b}[{t}]", "count": n} for t, n in c.items()]}
               for b, (k, c) in MOLECULES.items()}

    def moves(rid):
        return [{"id": m, "name": m, "has_page": True, "from": f, "to": t, "from_label": COMPS[f], "to_label": COMPS[t],
                 "membrane": f"{f}-{t}"} for m, f, t in MOVES[rid] or []]

    def crossing(rid):
        if rid not in CROSS:
            return None
        f, t = CROSS[rid]
        return {"from": f, "to": t, "from_label": COMPS[f], "to_label": COMPS[t], "membrane": f"{f}-{t}",
                "taken": [{"name": "B"}], "given": [{"name": "B"}]}

    reactions = {rid: {"type": "metabolic", "reversible": False, "catalysts": [], "stoich": {}} for rid in MOVES}
    return SimpleNamespace(entries=entries, reactions=reactions, meta={"compartments": dict(COMPS)}, moves=moves,
                           crossing=crossing, reaction_text=lambda rid: rid, compartment_checks=lambda rid: [])


GROUPS = {"metabolites": {"metabolite"}, "proteins": {"protein", "modified protein"}, "complexes": {"complex"},
          "rnas": {"tRNA"}}


def test_each_compartment_counts_its_molecules_by_kind_and_the_reactions_moving_into_or_out_of_it():
    rows = catalog.compartments(_index())
    assert [r["tag"] for r in rows] == list(COMPS), "not in the model's own order"
    for r in rows:
        t = r["tag"]
        here = {b: (k, c) for b, (k, c) in MOLECULES.items() if t in c and k != "transcription unit"}
        for g, kinds in GROUPS.items():
            assert r[g] == sum(1 for k, _ in here.values() if k in kinds), (t, g)
        others = [b for b, (k, _) in here.items() if not any(k in ks for ks in GROUPS.values())]
        assert r["other"] == len(others) and sorted(r["other_names"]) == sorted(others), t
        # copies: the proteins' and complexes' only (a metabolite's, water's, are not added to them)
        assert r["protein_copies0"] == sum(c[t] for k, c in here.values() if k in GROUPS["proteins"] | GROUPS["complexes"])
        moving = {rid for rid, mv in MOVES.items() if any(t in (f, to) for _, f, to in mv or [])}
        moving |= {rid for rid, ft in CROSS.items() if t in ft}
        assert r["reactions"] == len(moving), t


def test_a_list_filtered_to_a_compartment_keeps_what_is_in_it_and_several_are_any_of():
    ix = _index()
    _, rows, filters, _ = catalog.metabolites(ix)
    mets = {b: c for b, (k, c) in MOLECULES.items() if k == "metabolite"}
    assert [f["key"] for f in filters if f["key"].startswith("c:")] == \
        ["c:" + t for t in COMPS if any(t in c for c in mets.values())]
    for t in COMPS:
        _, page = catalog.query(rows, filters=["c:" + t], size=100)
        assert {r["id"] for r in page} == {b for b, c in mets.items() if t in c}, t
    both = ["c:" + t for t in COMPS][:2]
    _, page = catalog.query(rows, filters=both, size=100)
    assert {r["id"] for r in page} == {b for b, c in mets.items() if any(f[2:] in c for f in both)}


def test_a_reaction_is_filtered_to_the_compartments_it_moves_a_molecule_into_or_out_of():
    ix = _index()
    _, rows, filters, _ = catalog.reactions(ix, {"sources": {}})
    for t in COMPS:
        _, page = catalog.query(rows, filters=["c:" + t], size=100)
        want = {rid for rid, mv in MOVES.items() if any(t in (f, to) for _, f, to in mv or [])}
        want |= {rid for rid, ft in CROSS.items() if t in ft}
        assert {r["id"] for r in page} == want, t
        if want:
            assert "c:" + t in [f["key"] for f in filters], t


def test_the_compartments_route_serves_the_rows_or_says_a_model_names_none():
    h = SimpleNamespace(index=_index(), _model_name=lambda: "a model")
    body, code = server.Handler._compartments(h)
    assert code == 200 and body["compartments"] == catalog.compartments(h.index)
    h = SimpleNamespace(index=SimpleNamespace(entries={}, reactions={}, meta={}), _model_name=lambda: "a model")
    body, code = server.Handler._compartments(h)
    assert code == 404 and "error" in body
