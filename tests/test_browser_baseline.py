"""A run's listeners and processes against what the baseline model's code writes.

The last test needs a ParCa cache (``V2ECOLI_CACHE_DIR``, default ``out/cache``) and records two
short runs; skipped without one.
"""
from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from viva_wholecell_explorer import baseline

CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))
REF = {"listener_columns": ["listeners__mass__dry_mass", "listeners__mass__volume", "listeners__rna_counts__x"],
       "processes": ["ecoli-metabolism", "ecoli-tf-binding"]}


def _run(columns, writers=None, kept=None):
    schema = SimpleNamespace(names=["global_time", "bulk__count", *columns])
    r = SimpleNamespace(history_schema=lambda: schema, kept=kept)
    if writers is not None:
        r.writers = [{"path": f"agents/0/{w}"} for w in writers]
        r.writer_delta = lambda *a: None
    return r


def test_new_and_missing_listeners_and_processes():
    run = _run(["listeners__mass__dry_mass", "listeners__mass__volume", "listeners__dnaa__state"],
               ["ecoli-metabolism", "ecoli-seqa"])
    got = baseline.compare(run, REF)
    assert got["listeners"] == {"new": ["listeners__dnaa__state"], "missing": ["listeners__rna_counts__x"], "kept": "all"}
    assert got["processes"] == {"new": ["ecoli-seqa"], "missing": ["ecoli-tf-binding"]}


def test_a_distilled_run_has_nothing_missing_only_new():
    got = baseline.compare(_run(["listeners__mass__dry_mass", "listeners__dnaa__state"], kept="distilled"), REF)
    assert got["listeners"] == {"new": ["listeners__dnaa__state"], "missing": [], "kept": "part"}


def test_a_run_without_a_ledger_has_no_process_comparison():
    assert "processes" not in baseline.compare(_run(REF["listener_columns"]), REF)
    assert "processes" not in baseline.compare(_run(REF["listener_columns"], writers=[]), REF)


def test_the_reference_matches_a_longer_recording_of_the_same_model(tmp_path):
    """The yardstick is fair: a run of the baseline model itself is neither new nor missing."""
    if not (CACHE / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {CACHE} (set V2ECOLI_CACHE_DIR)")
    from viva_wholecell_explorer.ledger import record_run
    from viva_wholecell_explorer.run_view import RunLedger
    # this checkout's code on both sides (the default source is local main, which may differ)
    ref = baseline.build(CACHE, tmp_path, src=baseline.source(prefer_main=False))
    assert ref["listener_columns"] and ref["processes"]
    assert ref["source"]["kind"] == "checkout"
    record_run(CACHE, tmp_path / "run", duration=20, chunk=10, parquet=True, log=lambda *_: None)
    got = baseline.compare(RunLedger(tmp_path / "run"), ref)
    assert got["listeners"]["new"] == [] and got["listeners"]["missing"] == []
    assert got["processes"] == {"new": [], "missing": []}


def test_the_code_key_does_not_depend_on_the_systems_text_encoding(monkeypatch):
    # git's output was decoded in the locale's encoding: a "→" in a diff crashed an ASCII locale
    import locale
    monkeypatch.setattr(locale, "getpreferredencoding", lambda *a, **k: "ascii")
    monkeypatch.setenv("LC_ALL", "C")
    monkeypatch.setenv("LANG", "C")
    k = baseline._code_key()
    assert len(k) == 12 and k == baseline._code_key()


def test_the_reference_comes_from_the_local_main_branch(monkeypatch):
    calls = {"refs/heads/main": b"a" * 40 + b"\n", "-1": b"5 Nov 2026\n"}

    def git(*args, timeout=20):
        return next((v for k, v in calls.items() if k in args), b"")
    monkeypatch.setattr(baseline, "_git", git)
    src = baseline.source()
    assert src == {"kind": "main", "commit": "a" * 40, "label": "main at aaaaaaaaa", "when": "5 Nov 2026"}
    # the key follows main's commit, not this checkout's uncommitted changes
    assert baseline._code_key(src) == baseline._code_key(dict(src))


def test_without_a_local_main_it_says_it_uses_this_checkout(monkeypatch):
    monkeypatch.setattr(baseline, "_git", lambda *a, timeout=20: b"b" * 40 if "HEAD" in a else b"")
    src = baseline.source()
    assert src["kind"] == "checkout" and "no local main" in src["label"]


def _git_stub(main, head, diff=b""):
    def git(*args, timeout=20):
        if "refs/heads/main" in args:
            return main + b"\n" if main else b""
        if args[:2] == ("diff", "HEAD"):
            return diff
        if "-1" in args:
            return b"5 Nov 2026\n"
        if "HEAD" in args:
            return head + b"\n"
        return b""
    return git


def test_a_branch_gets_its_own_reference_beside_mains(monkeypatch):
    """On a branch, a second reference is recorded from the checkout's code, so a field the branch
    writes and main does not reads 'new in this checkout', not 'not written by the baseline either'."""
    monkeypatch.setattr(baseline, "_git", _git_stub(b"a" * 40, b"b" * 40))
    src = baseline.checkout_source()
    assert src is not None and src["kind"] == "checkout" and src["commit"] == "b" * 40
    assert baseline._code_key(src) != baseline._code_key()                   # a separate reference
    # on main itself, with nothing uncommitted, the baseline is the checkout: no second reference
    monkeypatch.setattr(baseline, "_git", _git_stub(b"a" * 40, b"a" * 40))
    assert baseline.checkout_source() is None
    # on main with uncommitted changes to the code: a second reference again
    monkeypatch.setattr(baseline, "_git", _git_stub(b"a" * 40, b"a" * 40, diff=b"+ change"))
    assert baseline.checkout_source() is not None
    # without a local main the baseline already is the checkout
    monkeypatch.setattr(baseline, "_git", _git_stub(b"", b"b" * 40))
    assert baseline.checkout_source() is None
