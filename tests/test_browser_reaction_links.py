"""A reaction may name something the model does not list as a molecule (a generic "Acceptor", a
carrier-bound or modified form). It gets its own page, "in reactions only": its reactions, no count.

Built from a named synthetic index: one listed molecule and one name that only the reaction uses."""
from viva_wholecell_explorer.name_index import NameIndex

LISTED, UNLISTED = "LISTED-MOL", "ONLY-IN-REACTION"


def _index():
    entry = {"name": "listed molecule", "short": "listed", "kind": "protein", "texts": [["id", LISTED]]}
    reaction = {"type": "metabolic", "stoich": {f"{LISTED}[c]": -1, f"{UNLISTED}[c]": 1}, "reversible": False,
                "catalysts": [f"{UNLISTED}[c]"], "base": None}
    return NameIndex(entries={LISTED: entry}, reactions={"R1": reaction})


def test_every_participant_links_to_a_page():
    r = _index().reaction("R1")
    by_id = {p["id"]: p for p in r["left"] + r["right"] + r["catalysts"]}
    assert by_id[LISTED]["has_page"] is True
    assert by_id[UNLISTED]["has_page"] is True            # its own page: in reactions only
    assert by_id[UNLISTED]["short"] == UNLISTED          # shown as the reaction writes it


def test_a_name_only_reactions_use_has_its_own_page():
    idx = _index()
    e = idx.entity(UNLISTED)
    assert e is not None and e["reaction_only"] is True and e["in_model"] is False
    assert e["total_count"] is None                       # no count kept, which is not a count of 0
    assert e["n_reactions"] == len(idx._takes_part[UNLISTED]) and e["n_catalyzed"] == len(idx._catalyses[UNLISTED])
    assert [c["species"] for c in e["compartments"]] == [f"{UNLISTED}[c]"]
    assert all(c["count"] is None for c in e["compartments"])
    assert not (e.get("ecocyc") or {}).get("url")        # nobody looked it up in a database: no link claimed
    assert all(p["has_page"] for r in idx.reactions_of(LISTED) for p in r["left"] + r["right"])


def test_search_finds_it_marked(tmp_path):
    idx = _index()
    hit = next(r for r in idx.search(UNLISTED) if r["id"] == UNLISTED)
    assert hit["reaction_only"] is True
    idx.save(tmp_path / "ix.json")                         # the saved index holds the model's own entries only
    import json
    assert set(json.loads((tmp_path / "ix.json").read_text())["entries"]) == {LISTED}
