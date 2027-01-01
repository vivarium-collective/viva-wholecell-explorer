"""Which of a run's molecule ids can be read: each id listed once.

A run keeps its counts by position, beside the list of ids they are for. An id listed twice has two counts and nothing
says which is right, so it has none here: it is left out of every table keyed by id, as a molecule the run did not
record is, and ``why_missing`` says which of the two it is.
"""
from __future__ import annotations

import collections


def repeated(ids) -> dict:
    """id -> how many times it is listed, for those listed more than once."""
    return {i: n for i, n in collections.Counter(ids).items() if n > 1}


def positions(ids) -> dict:
    """id -> its place in the list, for those listed once."""
    twice = repeated(ids)
    return {s: i for i, s in enumerate(ids) if s not in twice}


def times(n: int) -> str:
    return "twice" if n == 2 else f"{n} times"


def why_missing(run, species: str) -> str:
    """Why a run has no count for a molecule in one compartment."""
    n = (getattr(run, "repeated_ids", None) or {}).get(species)
    return f"listed {times(n)} in this run, so no count is shown" if n else "not recorded in this run"
