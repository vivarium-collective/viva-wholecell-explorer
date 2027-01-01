"""The Metabolic network page (network.py, network_routes.py) and the pathway list a model's builder makes on this
machine (ecocyc_pathways.py): one node a reaction, its entries' fluxes added in its own direction, cofactors named
not drawn, every reaction placed, every node inside its group, the same drawing each time, and what was not recorded
never a zero."""
from __future__ import annotations

from collections import Counter

import numpy as np
import pytest

from viva_wholecell_explorer import network
from viva_wholecell_explorer_builders import FAMILIES, whole_cell
from viva_wholecell_explorer_builders.v2ecoli import ecocyc_pathways

COF = ["ATP", "ADP", "WATER"]
# a small network: a chain A -> B -> C (B -> C also run backwards, and by a second enzyme), a reaction using only a
# cofactor besides its metabolite, a transport of A between compartments, and a reaction sharing nothing with the rest
STOICH = {
    "R1": {"A[c]": -1, "ATP[c]": -1, "B[c]": 1, "ADP[c]": 1},
    "R2": {"B[c]": -1, "C[c]": 1},
    "R2 (reverse)": {"C[c]": -1, "B[c]": 1},
    "R2__ENZ2": {"B[c]": -1, "C[c]": 1, "WATER[c]": 0},
    "R3": {"C[c]": -1, "D[c]": 1, "WATER[c]": 1},
    "T1": {"A[p]": -1, "A[c]": 1},
    "Z1": {"Y[c]": -1, "Z[c]": 1},
}
BASE = {"R2 (reverse)": "R2", "R2__ENZ2": "R2"}


def _net():
    return network.reactions(STOICH, BASE, COF)


def test_a_reaction_is_its_entries_turned_to_its_own_direction():
    net = _net()
    assert set(net) == {"R1", "R2", "R3", "T1", "Z1"}
    assert dict(map(tuple, net["R2"]["entries"])) == {"R2": 1, "R2 (reverse)": -1, "R2__ENZ2": 1}
    assert net["R1"]["mets"] == {"A[c]": -1.0, "B[c]": 1.0}
    assert net["R1"]["cofactors"] == ["ADP[c]", "ATP[c]"], "cofactors are named on the reaction, not drawn"


def test_every_reaction_is_placed_and_pathways_come_first():
    net = _net()
    pw = {"groups": [{"id": "P1", "name": "one", "reactions": ["R1", "R2", "NOT-IN-MODEL"], "primaries": {}},
                     {"id": "P2", "name": "two", "reactions": ["R2", "R3"], "primaries": {"R3": [["C"], ["D"]]}}]}
    grps = network.groups(net, pw)
    assert [g["id"] for g in grps[:2]] == ["P1", "P2"]
    assert grps[0]["reactions"] == ["R1", "R2"], "a pathway draws the model's reactions it lists, no others"
    placed = [r for g in grps for r in g["reactions"]]
    assert set(placed) == set(net), "every reaction is drawn"
    assert placed.count("R2") == 2, "a reaction in two pathways is drawn in each"
    kinds = {g["kind"] for g in grps}
    assert "transport" in kinds and any("T1" in g["reactions"] for g in grps if g["kind"] == "transport")
    assert all(len(g["reactions"]) <= network.GROUP_MAX for g in grps if g["kind"] != "pathway")
    assert network.groups(net, None)[0]["kind"] != "pathway", "without a pathway list, groups by connection"


def test_a_section_is_one_network_each_reaction_once_and_drawn_the_same_each_time():
    net = _net()
    pw = {"groups": [{"id": "P1", "name": "one", "section": "Class A", "reactions": ["R1", "R2"], "primaries": {}},
                     {"id": "P2", "name": "two", "section": "Class A", "reactions": ["R2", "R3"], "primaries": {}}]}
    grps = network.groups(net, pw)
    a, b = network.layout(net, grps), network.layout(net, grps)
    assert a == b
    secs = {s["name"]: s for s in a["sections"]}
    cls = secs["Class A"]
    assert [r for r, _, _ in cls["rnodes"]] == ["R1", "R2", "R3"], "a reaction in two of its pathways is drawn once"
    assert [p["id"] for p in cls["pathways"]] == ["P1", "P2"] and cls["n_reactions"] == 3
    drawn = [r for s in a["sections"] for r, _, _ in s["rnodes"]]
    assert set(drawn) == set(net), "every reaction is in a section"
    for s in a["sections"]:
        w, h = s["size"]
        for _, x, y in s["rnodes"] + s["mnodes"]:
            assert 0 <= x <= w and 0 <= y <= h
        for r, m, side in s["edges"]:                  # a metabolite drawn by name (its compartment where it moves)
            mets = net[s["rnodes"][r][0]]["mets"]
            sp = s["mnodes"][m][0]
            assert (mets[sp] if sp in mets else next(c for x, c in mets.items() if network.species_base(x) == sp)) == side


def test_classes_of_few_pathways_are_drawn_together_and_pathways_come_first():
    net = _net()
    pw = {"groups": [{"id": f"P{k}", "name": f"p{k}", "section": "Big", "reactions": ["R1"], "primaries": {}} for k in range(3)]
          + [{"id": "Q1", "name": "q1", "section": "Small one", "reactions": ["R2"], "primaries": {}},
             {"id": "Q2", "name": "q2", "section": "Small two", "reactions": ["R3"], "primaries": {}}]}
    names = [s["name"] for s in network.sections(network.groups(net, pw))]
    assert names[:2] == ["Big", "Other pathways"] and "Small one" not in names, "with no category: 'Other pathways'"
    assert names.index("Other pathways") < min(i for i, n in enumerate(names) if n not in ("Big", "Other pathways"))
    # with categories, the few-pathway classes are put together within their own category only
    for g in pw["groups"]:
        g["category"] = "Cat X" if g["id"] in ("Q1", "Q2") else "Cat Y"
    secs = network.sections(network.groups(net, pw))
    other = next(s for s in secs if s["name"].startswith("Other"))
    assert other["name"] == "Other: cat x" and other["category"] == "Cat X" and len(other["pathways"]) == 2


def test_net_flux_adds_entries_in_the_reactions_direction_and_keeps_missing_ticks_missing():
    net = _net()
    ids = sorted(STOICH)
    rng = np.random.default_rng(5)
    flux = rng.normal(size=(len(ids), 6)).astype(np.float32)
    flux[ids.index("Z1")] = 0                                   # never carries flux: not listed
    flux[ids.index("R2__ENZ2"), 3] = np.nan                     # a tick that entry did not record
    names, v = network.net_flux(net, ids, flux)
    assert "Z1" not in names and "R2" in names
    r2 = v[names.index("R2")]
    want = flux[ids.index("R2")].astype(float) - flux[ids.index("R2 (reverse)")] + flux[ids.index("R2__ENZ2")]
    keep = [0, 1, 2, 4, 5]
    assert np.allclose(r2[keep], want[keep]) and np.isnan(r2[3])


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_a_declared_network_names_its_cofactors_and_where_its_pathways_are_made(family):
    spec = (whole_cell(family) or {}).get("metabolic_network")
    if not spec:
        pytest.skip(f"{family} declares no metabolic network")
    assert spec["cofactors"] and len(set(spec["cofactors"])) == len(spec["cofactors"])
    assert spec.get("flux_column")
    pw = spec.get("pathways")
    if pw:
        assert pw["file"] and "{index_dir}" in pw["make"], "the page says how to make the list, into its own folder"


def test_the_pathway_list_is_each_pathway_of_reactions_with_its_main_metabolites(tmp_path):
    (tmp_path / "pathways.dat").write_text("\n".join([
        "# Version: 99.9",
        "UNIQUE-ID - PWY-A", "TYPES - CLS-1", "COMMON-NAME - <i>alpha</i> pathway &alpha;", "REACTION-LIST - R1",
        "REACTION-LIST - R2", 'PRIMARIES - ("R1" ("A") ("B"))', "//",
        "UNIQUE-ID - SUPER", "COMMON-NAME - super", "REACTION-LIST - PWY-A", "REACTION-LIST - R3", "//",
        "UNIQUE-ID - SUPER-ONLY", "COMMON-NAME - only parts", "REACTION-LIST - PWY-A", "//",
    ]) + "\n", encoding="utf-8")
    (tmp_path / "classes.dat").write_text("UNIQUE-ID - CLS-1\nCOMMON-NAME - Class one\n//\n", encoding="utf-8")
    # R2 is a composite reaction: S1 and S2 are its steps (each IN-PATHWAY R2); S3 is in a pathway of its own
    (tmp_path / "reactions.dat").write_text("\n".join([
        "UNIQUE-ID - R1", "//", "UNIQUE-ID - R2", "//", "UNIQUE-ID - R3", "//",
        "UNIQUE-ID - S1", "IN-PATHWAY - R2", "//", "UNIQUE-ID - S2", "IN-PATHWAY - R2", "//",
        "UNIQUE-ID - S3", "IN-PATHWAY - PWY-A", "//"]) + "\n", encoding="utf-8")
    out = ecocyc_pathways.build(tmp_path)
    assert out["source"].endswith("99.9")
    by = {g["id"]: g for g in out["groups"]}
    assert set(by) == {"PWY-A", "SUPER"}, "a super-pathway listing only pathways adds nothing of its own"
    assert by["SUPER"]["reactions"] == ["R3"], "a super-pathway keeps the reactions it lists itself, not its pathways'"
    g = by["PWY-A"]
    assert g["name"] == "alpha pathway alpha" and g["classes"] == ["Class one"]
    assert g["reactions"] == ["R1", "R2", "S1", "S2"], "a composite reaction listed brings its steps, nothing else"
    assert g["primaries"] == {"R1": [["A"], ["B"]]}


def _map_net(loop: int, chain: int):
    """A made-up section: a loop of ``loop`` steps (L0 -> L1 -> ... -> L0), a chain of ``chain`` steps (C0 -> C1 ->
    ...) hanging off it, and a reaction sharing nothing with the rest (Y -> Z). -> (stoichiometry, reactions)."""
    st = {f"LR{i}": {f"L{i}[c]": -1, f"L{(i + 1) % loop}[c]": 1} for i in range(loop)}
    st["J"] = {"L0[c]": -1, "C0[c]": 1}
    st.update({f"CR{i}": {f"C{i}[c]": -1, f"C{i + 1}[c]": 1} for i in range(chain)})
    st["LONE"] = {"Y[c]": -1, "Z[c]": 1}
    return st, sorted(st)


def _segments(d):
    return [(v[i], v[i + 1], v[i + 2], v[i + 3]) for v in d["lines"] for i in range(1, len(v) - 3, 2)]


def test_a_section_is_drawn_as_a_metabolic_map_every_reaction_a_line_or_a_loops_step():
    from viva_wholecell_explorer import network_map
    loop, chain = network_map.LOOP[0] + 1, network_map.FOLD + 3      # a loop drawn as a circle; a chain long enough to fold
    st, rx = _map_net(loop, chain)
    net = network.reactions(st, {}, [])
    shared = Counter(network_map._base(sp) for r in net for sp in net[r]["mets"])
    d = network_map.draw(net, rx, {}, shared)
    drawn = {d["rnodes"][v[0]][0] for v in d["lines"]} | {d["rnodes"][a[0]][0] for a in d["arcs"]}
    assert drawn == set(rx), "every reaction is drawn, as a line or as a step of a loop"
    arcs = d["arcs"]
    assert {d["rnodes"][a[0]][0] for a in arcs} == {f"LR{i}" for i in range(loop)}, "the loop's steps are its arcs"
    assert len({tuple(a[1:4]) for a in arcs}) == 1, "the loop is one circle"
    assert all(abs(x1 - x2) < 1e-6 or abs(y1 - y2) < 1e-6 for x1, y1, x2, y2 in _segments(d)), "lines run only across or down"
    at = {m: (x, y) for m, x, y in d["mnodes"]}
    ys = [at[f"C{i}"][1] for i in range(chain + 1)]
    assert max(ys) - min(ys) < chain * network_map.HOP, "a long chain is folded, not one long column"
    w, h = d["size"]
    assert all(0 <= x <= w and 0 <= y <= h for _, x, y in d["mnodes"] + d["rnodes"])
    assert d == network_map.draw(net, rx, {}, shared), "the same drawing each time"


def test_the_overview_draws_each_pathway_section_at_least_its_least_width_and_lists_the_rest():
    st, _ = _map_net(5, 3)
    net = network.reactions({**st, **STOICH}, BASE, COF)
    pw = {"groups": [{"id": "P1", "name": "one", "section": "S1", "category": "Cat A", "reactions": sorted(st), "primaries": {}}]}
    lay = network.layout(net, network.groups(net, pw))
    assert [lay["sections"][k]["name"] for k in lay["regions"]] == ["S1"], \
        "a pathway section is drawn; transport and the rest are listed"
    g = lay["sections"][lay["regions"][0]]
    assert g["size"][0] >= network.MIN_WIDTH, "each region at least its least width"
    assert lay == network.layout(net, network.groups(net, pw)), "the same drawing each time"


def _circled(d):
    """The metabolites round each circle of a drawing."""
    import math
    out = []
    for cx, cy, r in {tuple(a[1:4]) for a in d["arcs"]}:
        out.append({m for m, x, y in d["mnodes"] if abs(math.hypot(x - cx, y - cy) - r) < 1})
    return out


def _drawn(st, carry=None):
    from viva_wholecell_explorer import network_map
    net = network.reactions(st, {}, [])
    shared = Counter(network_map._base(sp) for r in net for sp in net[r]["mets"])
    return net, network_map.draw(net, sorted(st), {}, shared, carry)


def test_a_cycle_with_a_shortcut_across_it_is_drawn_whole_the_shortcut_a_line():
    from viva_wholecell_explorer import network_map
    n = network_map.LOOP[0] + 4                                    # a cycle long enough to have a shortcut across it
    st = {f"C{i}": {f"M{i}[c]": -1, f"M{(i + 1) % n}[c]": 1} for i in range(n)}
    st["SHORT"] = {"M1[c]": -1, f"M{n // 2 + 1}[c]": 1}           # across the cycle: a shorter loop through it
    _, d = _drawn(st)
    assert _circled(d) == [{f"M{i}" for i in range(n)}], "the whole cycle is the circle, not the loop the shortcut makes"


def test_two_routes_between_the_same_metabolites_are_not_drawn_as_a_circle():
    from viva_wholecell_explorer import network_map
    half = network_map.LOOP[0]                                     # two routes from A to Z, each this many steps
    st = {}
    for route in "PQ":
        chain = ["A"] + [f"{route}{i}" for i in range(1, half)] + ["Z"]
        st.update({f"{route}R{i}": {f"{a}[c]": -1, f"{b}[c]": 1} for i, (a, b) in enumerate(zip(chain, chain[1:]))})
    _, d = _drawn(st)
    assert not d["arcs"], "the steps do not run one way round: two routes, not a cycle"


def test_a_carrier_and_its_other_form_are_not_what_a_reaction_is_drawn_between():
    from viva_wholecell_explorer import network_map
    k = 3                                                          # reactions passing the carrier on, besides the one drawn
    st = {f"OX{i}": {f"S{i}[c]": -1, "Q[c]": -1, f"P{i}[c]": 1, "QH2[c]": 1} for i in range(k)}
    st["R"] = {"A[c]": -1, "B[c]": -1, "Q[c]": -1, "C[c]": 1, "QH2[c]": 1}      # QH2 less shared than C: chosen but for this
    st.update({f"USE{i}": {"A[c]": -1, f"X{i}[c]": 1} for i in range(k + 1)})
    st.update({f"MAKE{i}": {f"Y{i}[c]": -1, "C[c]": 1} for i in range(k + 1)})
    net = network.reactions(st, {}, [])
    carry = network_map.carriers(net, least=k)
    assert carry == {frozenset(("Q", "QH2"))}, "Q and QH2 trade places in many reactions: a carrier pair"
    _, d = _drawn(st, carry)
    ends = {frozenset((d["mnodes"][a][0], d["mnodes"][b][0])) for r, a, _ in d["edges"] for r2, b, _ in d["edges"]
            if r == r2 and a != b and d["rnodes"][r][0] == "R"}
    assert ends and all("Q" not in e and "QH2" not in e for e in ends), "R is drawn between what it is about, not Q"


def test_where_a_model_names_no_cofactors_they_are_the_metabolites_most_reactions_share():
    n = network.COMMON_LEAST + 2                                  # reactions; each uses H2O and makes Pi, besides its own
    st = {f"R{i}": {f"A{i}[c]": -1, "H2O[c]": -1, f"B{i}[c]": 1, "Pi[c]": 1} for i in range(n)}
    st["SHARED"] = {"A0[c]": -1, "C[c]": 1}                        # A0 in two reactions: not common
    share = 2.5 / (n + 1)                                          # more than two reactions in n + 1 (and the least)
    assert network.common(st, share) == ["H2O", "Pi"]
    net = network.reactions(st, {}, network.common(st, share))
    assert net["R0"]["mets"] == {"A0[c]": -1.0, "B0[c]": 1.0} and net["R0"]["cofactors"] == ["H2O[c]", "Pi[c]"]


def test_without_a_pathway_list_each_group_of_linked_reactions_is_a_section_of_its_own():
    net = _net()
    secs = network.sections(network.groups(net, None))
    linked = [s for s in secs if s["kind"] == "connected"]
    assert linked and all(len(s["reactions"]) <= network.LINKED_MAX for s in linked)
    assert len({s["name"] for s in linked}) == len(linked), "each its own section, named apart"
    lay = network.layout(net, network.groups(net, None))
    assert {lay["sections"][k]["kind"] for k in lay["regions"]} == {"connected"}, \
        "the overview draws the linked reactions; transport and the unlinked are listed"
    # the overview's title of each is its number: the same long name on each would leave the drawings no room
    linked = [x for x in secs if x["kind"] == "connected"]
    if len(linked) > 1:
        assert sorted(int(x["short"]) for x in linked) == list(range(1, len(linked) + 1))
    assert all("short" not in x for x in secs if x["kind"] != "connected")


def test_a_run_whose_fluxes_never_change_is_said_to_be_unchanging():
    flat = np.asarray([[2.0, 2.0, 2.0], [-1.0, np.nan, -1.0]])
    assert network.unchanging(flat)
    moving = flat.copy(); moving[0, 2] = flat[0, 0] * 2
    assert not network.unchanging(moving)
    assert not network.unchanging(flat[:, :1]), "one tick: nothing to compare"
    assert not network.unchanging(np.zeros((0, 3)))
    assert not network.unchanging(np.full((2, 3), np.nan)), "nothing recorded is not unchanging"


def test_a_carrier_pair_passing_a_group_is_not_the_line_but_one_that_is_the_backbone_is():
    """An aminotransferase passes an amino group from glutamate to 2-oxoglutarate's other form: its line is between
    what else it changes, even where a pathway that follows the nitrogen names glutamate. Glutamate dehydrogenase
    makes glutamate from 2-oxoglutarate itself: there the pair is the line, whatever a pathway names."""
    from viva_wholecell_explorer import network_map
    st = {"TRANS": {"ASP[c]": -1, "AKG[c]": -1, "OAA[c]": 1, "GLU[c]": 1},
          "GDH": {"AKG[c]": -1, "NH3[c]": -1, "GLU[c]": 1}}
    net = network.reactions(st, {}, [])
    carry = {frozenset(("GLU", "AKG"))}
    shared = Counter(network.species_base(sp) for r in net for sp in net[r]["mets"])
    named = {"TRANS": (["GLU[c]"], ["ASP[c]"]), "GDH": (["NH3[c]"], ["GLU[c]"])}      # pathways following the nitrogen
    for primaries in (named, {}):
        lines = {r: (a, b) for a, b, r in network_map._pairs(net, list(st), primaries, shared, carry)}
        assert lines["TRANS"] == ("ASP", "OAA"), "the amino group passed on is not the line"
        assert lines["GDH"] == ("AKG", "GLU"), "the pair is the reaction's backbone: the line"


def test_a_formula_gives_its_carbon_atoms_or_none_where_it_names_no_fixed_composition():
    from viva_wholecell_explorer.network_map import carbons
    assert carbons("C5H11NO2") == 5 and carbons("CH4") == 1 and carbons("H3N") == 0
    assert carbons("C2H3ClO2") == 2 and carbons("CoC63H88N14O14P") == 63, "Cl and Co are not carbon"
    assert carbons(None) is None and carbons("(C6H10O5)n") is None and carbons("C5H9NOR") is None


def test_a_reactions_line_joins_the_substrate_and_product_that_share_the_most_carbon():
    """With the metabolites' formulas, a reaction is drawn between what keeps its carbon backbone: valine to
    2-oxoisovalerate (C5, C5), not to alanine (C3), even where a pathway that follows the nitrogen names alanine;
    glutamate dehydrogenase between 2-oxoglutarate and glutamate, not ammonia, which has no carbon."""
    from viva_wholecell_explorer import network_map
    st = {"VPT": {"VAL[c]": -1, "PYR[c]": -1, "KIV[c]": 1, "ALA[c]": 1},
          "GDH": {"AKG[c]": -1, "NH3[c]": -1, "GLU[c]": 1},
          "USE": {"PYR[c]": -1, "X[c]": 1}, "USE2": {"PYR[c]": -1, "Y[c]": 1}}
    formula = {"VAL": "C5H11NO2", "KIV": "C5H7O3", "PYR": "C3H3O3", "ALA": "C3H7NO2",
               "AKG": "C5H4O5", "NH3": "H3N", "GLU": "C5H8NO4"}
    carbon = {b: network_map.carbons(f) for b, f in formula.items()}
    net = network.reactions(st, {}, [])
    shared = Counter(network.species_base(sp) for r in net for sp in net[r]["mets"])
    named = {"VPT": (["VAL[c]"], ["ALA[c]"]), "GDH": (["NH3[c]"], ["GLU[c]"])}
    lines = {r: (a, b) for a, b, r in network_map._pairs(net, list(st), named, shared, set(), carbon)}
    assert lines["VPT"] in {("VAL", "KIV"), ("PYR", "ALA")}, "a backbone pair, never valine to alanine (C5 to C3)"
    assert lines["GDH"] == ("AKG", "GLU")
    unnamed = {r: (a, b) for a, b, r in network_map._pairs(net, list(st), {}, shared, set(), carbon)}
    assert unnamed["VPT"] in {("VAL", "KIV"), ("PYR", "ALA")} and unnamed["GDH"] == ("AKG", "GLU")


def test_beside_a_pathway_list_the_other_reactions_are_one_section_and_not_numbered():
    group = lambda i, kind, rx, **k: {"id": i, "name": i, "kind": kind, "reactions": rx, **k}
    secs = network.sections([group("P", "pathway", ["R1"], section="Glycolysis"), group("c1", "connected", ["R2"], section="Not in a pathway"),
                             group("c2", "connected", ["R3"], section="Not in a pathway")])
    assert {s["name"]: s["reactions"] for s in secs} == {"Glycolysis": ["R1"], "Not in a pathway": ["R2", "R3"]}
    assert all("short" not in s for s in secs)
