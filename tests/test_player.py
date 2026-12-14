"""The Cell player (player_routes.py): what each model declares for it is consistent, and a frame is the tick's
own lists, never another tick's."""
from __future__ import annotations

import pytest

from viva_wholecell_explorer import player_routes
from viva_wholecell_explorer_builders import whole_cell

FAMILIES = ["v2ecoli", "mgen"]


@pytest.mark.parametrize("family", FAMILIES)
def test_what_a_model_declares_for_the_player_names_its_own_quantities(family):
    spec = whole_cell(family)
    keys = {x["key"] for p in spec["panels"] for x in p["series"]} | {x["key"] for x in spec.get("extra") or []}
    cell = spec.get("cell") or {}
    named = [cell.get("volume"), cell.get("division"), cell.get("mass_total"), *(cell.get("machinery") or []),
             *(cell.get("mass_parts") or [])]
    for k in [k for k in named if k]:
        assert k in keys, f"{family}: the player's {k!r} is not one of its declared quantities"
    chrom = spec.get("chromosome") or {}
    if chrom.get("copied_fraction"):
        assert chrom["copied_fraction"] in keys
    for col in player_routes._columns(chrom):
        assert col.startswith("listeners__"), f"{family}: {col!r} is not a recorded listener column"
    layer_keys = [x["key"] for x in (chrom.get("layers") or []) + (chrom.get("events") or [])]
    assert len(layer_keys) == len(set(layer_keys))
    for x in chrom.get("layers") or []:
        if x.get("count"):
            assert x["count"] in keys, f"{family}: the {x['key']!r} layer's count is not one of its declared quantities"


def test_a_list_shorter_than_its_recorded_count_is_not_drawn_as_complete():
    """A layer's list at a tick, against the count the model declares for it: the same length is the tick's list;
    another length (a listener's empty default before it first ran) was not written for that tick."""
    listed = [12, -40, 77]
    assert player_routes._listed_in_full(listed, float(len(listed)))
    assert not player_routes._listed_in_full([], float(len(listed)))            # empty while there are some: unlisted
    assert not player_routes._listed_in_full(listed, float(len(listed) + 2))
    assert player_routes._listed_in_full([], 0.0)                               # truly none: none
    assert player_routes._listed_in_full(listed, None)                          # no count declared: the list stands
    assert player_routes._listed_in_full(listed, float("nan"))                  # count not recorded: cannot say


def test_a_frame_reads_only_its_own_tick():
    import pyarrow as pa
    arrays = {"c": pa.array([[1, -2], [], None, [5]]), "s": pa.array([7, 8, 9, 10])}
    assert player_routes._at(arrays, "c", 0) == [1, -2]
    assert player_routes._at(arrays, "c", 1) == []
    assert player_routes._at(arrays, "c", 2) == []            # nothing listed that tick: an empty list, not another tick's
    assert player_routes._at(arrays, "s", 3) == [10]
    assert player_routes._at(arrays, "absent", 0) is None     # not recorded: None, said by the page


def test_a_followed_step_is_none_where_its_tick_was_not_recorded():
    """One entity's values at the player's ticks: a tick the run did not record is None, never 0, and a quantity
    the run did not record at all is None for the whole."""
    import numpy as np

    values = np.array([[3.0, 0.0, 5.0, 2.0, 7.0], [1.0, 4.0, 0.0, 6.0, 2.0]])     # two entities, five ticks
    recorded = np.array([True, True, False, True, True])

    class Series:
        a = {"k": values}

        def _series(self, key, i):
            return np.where(recorded, values[i], 0.0), recorded.copy()

    idx = np.array([4, 2, 0, 1])                                                  # the player's ticks, in its order
    got = player_routes._ticks_of(Series(), idx, "k", 1)
    assert got == [values[1, j] if recorded[j] else None for j in idx]
    assert got[1] is None                                                         # tick 2 was not recorded: None
    assert player_routes._ticks_of(Series(), idx, "absent", 1) is None            # never recorded: no series at all
    assert player_routes._ticks_of(None, idx, "k", 1) is None


def test_a_complex_is_counted_where_its_copies_are():
    """A complex's copies after each tick: its own species, plus each larger complex it is in (times how many that
    holds), plus active machinery holding it, plus copies bound to promoters when it is a TF; a model table that does
    not say where complexes are gives None, not 0."""
    import numpy as np
    from viva_wholecell_explorer import regulation as regm

    own, bigger, active = np.array([5.0, 3.0, 8.0]), np.array([1.0, 4.0, 0.0]), np.array([2.0, 0.0, 6.0])
    held = 3.0                                                  # copies of the complex in one larger complex

    class Run:
        times = [0.0, 1.0, 2.0]
        n_unique_ticks = 3

        def bulk_counts(self, sid):
            return {"C[c]": own, "BIG[c]": bigger}.get(sid)

        def unique_counts(self, utype):
            return {"machine": active}.get(utype)

    reg = {"tfs": [], "complex_membership": {"C": [["C[c]", 1.0], ["BIG[c]", held]]},
           "complex_machinery": {"C": {"machine": 1.0}}}
    s = regm.ExpressionSeries.__new__(regm.ExpressionSeries)
    s.run, s.reg = Run(), reg
    total, parts = s.complex_total("C")
    assert list(total) == list(own + held * bigger + active)
    assert {p["kind"] for p in parts} == {"free", "complex", "machinery"}
    s.reg = {"tfs": []}                                         # a table built before it said where complexes are
    assert s.complex_total("C") is None


def test_an_rna_is_counted_where_its_copies_are():
    """An RNA gene's RNA after each tick: its own species, its charged form (a tRNA), each complex holding it (times
    how many), and active machinery holding it; a model table that does not say where RNAs are gives None, not 0."""
    import numpy as np
    from viva_wholecell_explorer import regulation as regm

    own, charged, sub, active = np.array([4.0, 1.0, 6.0]), np.array([2.0, 7.0, 3.0]), np.array([0.0, 5.0, 2.0]), np.array([9.0, 2.0, 4.0])

    class Run:
        times = [0.0, 1.0, 2.0]
        n_unique_ticks = 3

        def bulk_counts(self, sid):
            return {"R[c]": own, "charged-R[c]": charged, "SUB[c]": sub}.get(sid)

        def unique_counts(self, utype):
            return {"machine": active}.get(utype)

    held = 2.0
    reg = {"tfs": [], "rna_membership": {"R": [["R[c]", 1.0], ["charged-R[c]", 1.0], ["SUB[c]", held]]},
           "rna_machinery": {"R": {"machine": 1.0}}}
    s = regm.ExpressionSeries.__new__(regm.ExpressionSeries)
    s.run, s.reg = Run(), reg
    total, _ = s.rna_total("R")
    assert list(total) == list(own + charged + held * sub + active)
    assert s.rna_total("NOT-AN-RNA") is None
    s.reg = {"tfs": []}
    assert s.rna_total("R") is None
