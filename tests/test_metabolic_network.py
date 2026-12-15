"""The Metabolic network page (network.py, network_routes.py) and the pathway list a model's builder makes on this
machine (ecocyc_pathways.py): one node a reaction, its entries' fluxes added in its own direction, cofactors named
not drawn, every reaction placed, every node inside its group, the same drawing each time, and what was not recorded
never a zero."""
from __future__ import annotations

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
        for r, m, side in s["edges"]:
            assert net[s["rnodes"][r][0]]["mets"][s["mnodes"][m][0]] == side


def test_classes_of_few_pathways_are_drawn_together_and_pathways_come_first():
    net = _net()
    pw = {"groups": [{"id": f"P{k}", "name": f"p{k}", "section": "Big", "reactions": ["R1"], "primaries": {}} for k in range(3)]
          + [{"id": "Q1", "name": "q1", "section": "Small one", "reactions": ["R2"], "primaries": {}},
             {"id": "Q2", "name": "q2", "section": "Small two", "reactions": ["R3"], "primaries": {}}]}
    names = [s["name"] for s in network.sections(network.groups(net, pw))]
    assert names[:2] == ["Big", "Other pathways"] and "Small one" not in names
    assert names.index("Other pathways") < min(i for i, n in enumerate(names) if n not in ("Big", "Other pathways"))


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
    assert spec.get("flux_unit")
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
