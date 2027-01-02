"""The lists say which count "Start of run" is: a replay's is from before its first time step, a run's own output begins at
its first recorded one."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from viva_wholecell_explorer import catalog


def _start(run):
    index = SimpleNamespace(entries={"A": {"kind": "metabolite", "in_model": True, "name": "A",
                                           "compartments": [{"tag": "c", "species": "A[c]"}]}}, meta={})
    cols, rows, _, _ = catalog.metabolites(index, run)
    return next(c["help"] for c in cols if c["key"] == "start"), rows[0]["start"]


def test_the_start_columns_note_matches_the_count_it_holds():
    first = 133
    replay = SimpleNamespace(times=[0.0, 1.0], tick=np.array([0, 1]), delta=np.array([first, -93]), offsets=np.array([0, 2]),
                             initial=np.array([0]), bulk_ids=["A[c]"], species_index={"A[c]": 0})
    output = SimpleNamespace(start_end=lambda: {"A[c]": (float(first), 40.0)})
    assert _start(replay) == (catalog.BEFORE_FIRST, 0) and _start(output) == (catalog.FIRST_STEP, first)
