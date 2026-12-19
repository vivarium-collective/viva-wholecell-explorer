"""The chat's plot tool: it checks each thing against the run, overlays only within one unit, says when ranges
are far apart, refuses what the run does not have, and adds nothing itself (its result is a citation the page
turns into an Add to Plots button). A made-up run throughout; expected values are computed from it here."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pyarrow as pa

from viva_wholecell_explorer import ask

TIME = [1.0, 2.0, 3.0, 4.0, 5.0]
FIELDS = {                                  # made-up listener columns: (unit, values), not monotone
    "listeners__made_up__mass_a": ("fg", [3.5, 2.25, 4.0, 1.5, 3.0]),
    "listeners__made_up__mass_b": ("fg", [2.0, 3.25, 1.75, 2.5, 3.75]),
    "listeners__made_up__n_things": ("", [2, 4, 2, 2, 4]),            # no unit, whole numbers: a count
    "listeners__made_up__ratio": ("", [0.5, 0.25, 0.75, 0.5, 0.25]),  # no unit, not whole: no kind
}
SMALL, BIG = [3, 1, 4, 1, 5], [30_000, 10_000, 40_000, 10_000, 50_000]   # far apart, same unit
COUNTS = {"SPECIES-SMALL[c]": SMALL, "SPECIES-BIG[c]": BIG}


def _run():
    def read_history(columns):
        cols = {"global_time": TIME, **{c: v for c, (_, v) in FIELDS.items()}}
        return pa.table({c: cols[c] for c in columns if c in cols})
    return SimpleNamespace(
        name="made-up-run", meta={"generation": 1}, read_history=read_history,
        species=lambda sp: {"time": TIME, "count": COUNTS[sp]} if sp in COUNTS else None,
        unique=lambda t: {"count": [7, 9, 8, 10, 6]} if t == "made_up_type" else None)


def _meas():
    fields = [{"column": c, "label": c.split("__")[-1], "unit": u, "recorded": True} for c, (u, _) in FIELDS.items()]
    fields.append({"column": "listeners__made_up__per_gene", "label": "per gene", "unit": "", "recorded": True, "array": True})
    fields.append({"column": "listeners__made_up__declared", "label": "declared", "unit": "", "recorded": False})
    return {"areas": [{"area": "made up", "listeners": [{"name": "made_up", "fields": fields}]}]}


def _plot(panels):
    refs = ask.Refs(None)
    return ask.plot(_run(), refs, _meas(), panels), refs


def test_same_unit_overlays_and_the_citation_carries_the_panels():
    a, b = "listeners__made_up__mass_a", "listeners__made_up__mass_b"
    r, refs = _plot(f"{a},{b};bulk:SPECIES-SMALL[c]")
    assert [[x["id"] for x in p["items"]] for p in r["panels"]] == [[a, b], ["bulk:SPECIES-SMALL[c]"]]
    assert r["panels"][0]["overlaid"] and not r["panels"][1]["overlaid"]
    rec = refs.get(r["cite"]["ref"][5:-1])
    assert rec["kind"] == "plot" and rec["data"]["plot_panels"] == [[a, b], ["bulk:SPECIES-SMALL[c]"]]


def test_different_units_are_never_overlaid():
    a, n = "listeners__made_up__mass_a", "listeners__made_up__n_things"
    r, _ = _plot(f"{a},{n}")
    assert [[x["id"] for x in p["items"]] for p in r["panels"]] == [[a], [n]]
    assert any("different units" in x for x in r["notes"])


def test_a_whole_number_field_with_no_unit_is_a_count_and_a_fraction_is_not():
    n, ratio = "listeners__made_up__n_things", "listeners__made_up__ratio"
    together, _ = _plot(f"bulk:SPECIES-SMALL[c],{n}")
    assert together["panels"][0]["overlaid"]
    apart, _ = _plot(f"bulk:SPECIES-SMALL[c],{ratio}")
    assert len(apart["panels"]) == 2


def test_ranges_far_apart_are_said_not_hidden():
    r, _ = _plot("bulk:SPECIES-SMALL[c],bulk:SPECIES-BIG[c]")
    expected = round(max(BIG) / max(SMALL))
    assert r["panels"][0]["overlaid"]
    assert any(f"about {expected}x apart" in x for x in r["notes"])


def test_what_the_run_does_not_have_is_refused_by_name():
    r, _ = _plot("bulk:NOT-KEPT[c];listeners__made_up__declared;listeners__made_up__per_gene;"
                 "unique:other_type;unique:made_up_type;mass")
    why = {x["item"]: x["refused"] for x in r["not_plotted"]}
    assert "kept no count" in why["bulk:NOT-KEPT[c]"]
    assert "did not record" in why["listeners__made_up__declared"]
    assert "list per time step" in why["listeners__made_up__per_gene"]
    assert "replays" in why["unique:other_type"]
    assert "not a field" in why["mass"]                      # a near name is never taken as the field
    assert [x["items"][0]["id"] for x in r["panels"]] == ["unique:made_up_type"]


def test_nothing_plottable_or_too_much_is_refused():
    assert "refused" in _plot("")[0]
    assert "none of these" in _plot("bulk:NOT-KEPT[c]")[0]["refused"]
    many = ";".join(["bulk:SPECIES-SMALL[c]"] * (ask.MAX_PLOT_ITEMS + 1))
    assert "at most" in _plot(many)[0]["refused"]
