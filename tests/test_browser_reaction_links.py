"""A reaction may name something the model does not list as a molecule (a generic "Acceptor", a
carrier-bound or modified form). The Explorer has no page for it, so it must not be offered as a link.

Built from a named synthetic index: one listed molecule and one name that only the reaction uses."""
from viva_wholecell_explorer.name_index import NameIndex

LISTED, UNLISTED = "LISTED-MOL", "ONLY-IN-REACTION"


def _index():
    entry = {"name": "listed molecule", "short": "listed", "kind": "protein", "texts": [["id", LISTED]]}
    reaction = {"type": "metabolic", "stoich": {f"{LISTED}[c]": -1, f"{UNLISTED}[c]": 1}, "reversible": False,
                "catalysts": [f"{UNLISTED}[c]"], "base": None}
    return NameIndex(entries={LISTED: entry}, reactions={"R1": reaction})


def test_participants_say_whether_they_have_a_page():
    r = _index().reaction("R1")
    by_id = {p["id"]: p for p in r["left"] + r["right"] + r["catalysts"]}
    assert by_id[LISTED]["has_page"] is True
    assert by_id[UNLISTED]["has_page"] is False
    assert by_id[UNLISTED]["short"] == UNLISTED          # still shown, as the reaction writes it


def test_a_molecules_reactions_mark_the_unlisted_partner():
    rows = _index().reactions_of(LISTED)
    partners = [p for r in rows for p in r["left"] + r["right"] if p["id"] == UNLISTED]
    assert partners and all(p["has_page"] is False for p in partners)
