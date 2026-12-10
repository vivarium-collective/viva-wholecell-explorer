"""The Explorer's tests read a real model where they need one: a v2ecoli checkout and its cache.

``VIVA_WHOLECELL_EXPLORER_MODEL_REPO`` names the checkout; without it, the checkout holding
``V2ECOLI_CACHE_DIR`` is used. The cache defaults to ``<checkout>/out/cache``. Tests that need a
model skip without one; the rest run on synthetic data.
"""
from __future__ import annotations

import os
import uuid
from pathlib import Path

import pytest

from viva_wholecell_explorer import checkout

_cache = os.environ.get("V2ECOLI_CACHE_DIR")
MODEL_REPO = os.environ.get(checkout.ENV) or (_cache and checkout.find(_cache)) or None
if MODEL_REPO:
    checkout.set_default(MODEL_REPO)
    os.environ.setdefault("V2ECOLI_CACHE_DIR", str(Path(MODEL_REPO) / "out" / "cache"))
    os.chdir(MODEL_REPO)          # relative defaults (out/cache, out/browser) mean the checkout's


@pytest.fixture(autouse=True)
def _isolate_emitter_outputs(monkeypatch, tmp_path_factory):
    """A recording a test makes goes to a temporary folder, never the checkout's shared
    ``.pbg/parquet-runs`` (what v2ecoli's own tests do; see its tests/conftest.py)."""
    out_dir = tmp_path_factory.getbasetemp() / "emitter-parquet-runs"
    out_dir.mkdir(exist_ok=True)
    monkeypatch.setenv("V2ECOLI_EMITTER_OUT_DIR", str(out_dir))
    monkeypatch.setenv("V2ECOLI_EMITTER_EXPERIMENT_ID",
                       f"test-{os.environ.get('PYTEST_XDIST_WORKER', 'main')}-{uuid.uuid4().hex[:8]}")


@pytest.fixture(autouse=True)
def _replay_queues_end_with_their_test(monkeypatch):
    """Every replay/recording queue a test makes is closed when the test ends: the launches it
    started (threads, and the stand-in processes they wait on) end with it, so nothing one test
    started can run during the next."""
    from viva_wholecell_explorer import replays
    made = []
    init = replays.ReplayJobs.__init__

    def tracked(self, *a, **k):
        init(self, *a, **k)
        made.append(self)
    monkeypatch.setattr(replays.ReplayJobs, "__init__", tracked)
    yield
    for q in made:
        q.close(timeout=30)


@pytest.fixture(autouse=True)
def _environment_ends_with_its_test():
    """The process environment is put back as it was when each test ends. Some code under test sets
    it on purpose (a replay puts the run's settings in place, ``apply_recorded_env``): run in a test,
    that must not change what later tests see."""
    before = dict(os.environ)
    yield
    if dict(os.environ) != before:
        os.environ.clear()
        os.environ.update(before)
