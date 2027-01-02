"""The data checks pass on a fresh recording, and each fails when its assumption is broken.

Needs a ParCa cache (``V2ECOLI_CACHE_DIR``, default ``out/cache``); skipped without one.
"""
from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import datachecks

CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))


@pytest.fixture(scope="module")
def recorded(tmp_path_factory):
    if not (CACHE / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {CACHE} (set V2ECOLI_CACHE_DIR)")
    from viva_wholecell_explorer.ledger import record_run
    from viva_wholecell_explorer.regulation import load_or_build
    from viva_wholecell_explorer.run_view import RunLedger
    out = tmp_path_factory.mktemp("checks") / "run"
    record_run(CACHE, out, duration=90, chunk=30, parquet=True, log=lambda *_: None)
    return RunLedger(out), load_or_build(CACHE, index_dir=tmp_path_factory.mktemp("reg"))


def _ctx(run, reg):
    from viva_wholecell_explorer.run_view import MetabolismFluxes
    return {"fluxes": MetabolismFluxes(run), "regulation": reg}


def _result(results, cid):
    return next(c for c in results if c["id"] == cid)


def test_every_check_passes_on_a_fresh_recording(recorded):
    """No check fails on a fresh recording. The reading checks must also be testable on it; the
    TF check may say it cannot test a run (no TF bound long enough), which depends on what the
    run did, not on how the Explorer reads it."""
    run, reg = recorded
    res = datachecks.run_checks(run, _ctx(run, reg))
    assert {c["id"] for c in res} == {c[0] for c in datachecks.CHECKS}
    assert [c for c in res if c["ok"] is False] == [], res
    assert [c["id"] for c in res if c["ok"] is None] in ([], ["tf_binding"]), res


def test_fluxes_in_the_wrong_reaction_order_fail(recorded):
    run, reg = recorded
    ctx = _ctx(run, reg)
    mf = ctx["fluxes"]
    mf.flux_t = np.roll(np.asarray(mf.flux_t), 1, axis=0)      # every flux on the next reaction
    c = _result(datachecks.run_checks(run, ctx), "flux_order")
    assert c["ok"] is False and "unexplained" in c["detail"]


def test_fluxes_with_the_wrong_sign_fail(recorded):
    """Most of the network is made as fast as it is used and balances in any sign: only what metabolism changes is tested."""
    run, reg = recorded
    ctx = _ctx(run, reg)
    ctx["fluxes"].flux_t = -np.asarray(ctx["fluxes"].flux_t)
    c = _result(datachecks.run_checks(run, ctx), "flux_order")
    assert c["ok"] is False and "sign" in c["detail"]


def test_exchange_fluxes_with_the_wrong_sign_fail(recorded):
    run, reg = recorded
    ctx = _ctx(run, reg)
    ctx["fluxes"].ex_t = -np.asarray(ctx["fluxes"].ex_t)        # uptake read as release
    assert _result(datachecks.run_checks(run, ctx), "exchange_order")["ok"] is False


def test_a_renamed_process_fails(recorded):
    run, reg = recorded
    renamed = SimpleNamespace(
        writers=[dict(w, path=w["path"].replace("ecoli-tf-unbinding", "ecoli-tf-release")) for w in run.writers],
        writer_delta=run.writer_delta)
    c = datachecks.check_process_names(renamed, {})
    assert c[0] is False and "ecoli-tf-unbinding" in c[1]


def test_releasing_only_part_of_the_bound_copies_fails(recorded):
    run, reg = recorded

    def half(sid, name):
        d = run.writer_delta(sid, name)
        return d // 2 if (d is not None and name == "ecoli-tf-unbinding") else d
    if datachecks.check_tf_binding(run, {"regulation": reg})[0] is None:
        pytest.skip("no transcription factor bound long enough in this run to test")
    partial = SimpleNamespace(writers=run.writers, writer_delta=half, species_index=run.species_index)
    ok, detail = datachecks.check_tf_binding(partial, {"regulation": reg})
    assert ok is False and "%" in detail


def test_a_run_without_a_ledger_cannot_be_tested():
    for run in (SimpleNamespace(), SimpleNamespace(writers=[], writer_delta=lambda *a: None)):
        res = datachecks.run_checks(run, {})        # the second: a generation opened from its output
        assert all(c["ok"] is None for c in res), res
