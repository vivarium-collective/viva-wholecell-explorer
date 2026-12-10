"""Any two runs compare their code, each described by its own: the listener columns and processes
each run's output shows (baseline.compare_runs); against the baseline model, a short recording of
its code. A side that kept only part of its output cannot say what the other lacks."""
from __future__ import annotations

from types import SimpleNamespace

from viva_wholecell_explorer import baseline, server


def _run(name, cols, procs=None, kept=None):
    writers = [{"path": f"agents/0/{p}"} for p in procs] if procs is not None else None
    return SimpleNamespace(name=name, kept=kept, writers=writers, writer_delta=(lambda *a: None) if writers else None,
                           history_schema=lambda: SimpleNamespace(names=["global_time"] + [f"listeners__{c}" for c in cols]))


def test_two_full_runs_say_what_each_has_that_the_other_lacks():
    a = _run("branch", ["m__dnaA_boxes", "m__mass"], ["dnaa-box-binding", "metabolism"])
    b = _run("main", ["m__mass", "m__old_field"], ["metabolism", "old-step"])
    got = baseline.compare_runs(a, b)
    assert got["listeners"] == {"new": ["listeners__m__dnaA_boxes"], "missing": ["listeners__m__old_field"], "kept": "all"}
    assert got["processes"] == {"new": ["dnaa-box-binding"], "missing": ["old-step"]}


def test_a_distilled_side_cannot_say_what_the_other_lacks():
    full = _run("full", ["x", "y", "z"])
    part = _run("part", ["x"], kept="distilled")
    assert baseline.compare_runs(full, part)["listeners"] == {"new": [], "missing": [], "kept": "part"}
    assert baseline.compare_runs(part, full)["listeners"] == {"new": [], "missing": [], "kept": "part"}


def test_without_ledgers_processes_are_not_compared():
    assert "processes" not in baseline.compare_runs(_run("a", ["x"]), _run("b", ["x"], ["p"]))


def test_against_another_run_the_server_uses_that_runs_own_output():
    me = SimpleNamespace(_code_cmp={}, models=None)
    a, b = _run("mine", ["f1", "f2"]), _run("theirs", ["f1"])
    got = server.Handler._code_diff(me, a, b)
    assert got["status"] == "ready" and got["compared_with"] == "what theirs recorded"
    assert got["listeners"]["new"] == ["listeners__f2"] and got["source"] == {"kind": "run", "label": "theirs"}
    assert server.Handler._code_diff(me, a, b) is got           # kept per pair
