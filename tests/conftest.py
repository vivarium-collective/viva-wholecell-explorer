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
else:
    # No model checkout (CI, or a machine without v2ecoli): a stand-in one -- an empty git repository
    # holding an empty v2ecoli package -- so the tests that only need *a* checkout to point at run on
    # their synthetic data. Tests that need the model's code or build skip, saying so.
    import subprocess
    import tempfile
    _stand_in = Path(tempfile.mkdtemp(prefix="explorer-stand-in-checkout-"))
    (_stand_in / "v2ecoli").mkdir()
    (_stand_in / "v2ecoli" / "__init__.py").write_text("")
    subprocess.run(["git", "init", "-q", str(_stand_in)], check=True)
    subprocess.run(["git", "-C", str(_stand_in), "-c", "user.name=test", "-c", "user.email=test@example.invalid",
                    "commit", "-q", "--allow-empty", "-m", "stand-in"], check=True)
    checkout.set_default(_stand_in)
    MODEL_REPO = None             # still no real model: tests that need one skip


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


#: what only a real model checkout (and its environment) has: the model's own package and the optional
#: libraries its builds are read with
_MODEL_MODULES = {"v2ecoli", "ecoli", "dill", "zarr"}


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    """With the stand-in checkout only: a test that reaches for the model's own code -- a file the
    stand-in does not have, or the model's package or its optional libraries -- is skipped, saying what
    it needed, rather than failed. With a real checkout (``VIVA_WHOLECELL_EXPLORER_MODEL_REPO``) every
    test runs as written, so nothing is hidden there."""
    outcome = yield
    rep = outcome.get_result()
    if MODEL_REPO or call.excinfo is None or rep.when not in ("setup", "call"):
        return
    e = call.excinfo.value
    needed = None
    missing = Path(str(getattr(e, "filename", "") or "")).resolve() if isinstance(e, FileNotFoundError) else None
    if missing is not None and missing.is_relative_to(_stand_in.resolve()):
        needed = f"the model checkout's {missing.relative_to(_stand_in.resolve())}"
    elif isinstance(e, ModuleNotFoundError) and (e.name or "").split(".")[0] in _MODEL_MODULES:
        needed = f"the {e.name.split('.')[0]} package"
    if needed:
        rep.outcome = "skipped"
        rep.longrepr = (str(item.fspath), item.location[1] or 0, f"Skipped: needs a v2ecoli checkout ({needed})")


def pytest_configure(config):
    config.addinivalue_line("markers", "needs_model: reads the model checkout's own code, files or environment; "
                                       "skipped when no model checkout is named")


def pytest_collection_modifyitems(config, items):
    if MODEL_REPO:
        return
    skip = pytest.mark.skip(reason="needs a v2ecoli checkout (set VIVA_WHOLECELL_EXPLORER_MODEL_REPO)")
    for item in items:
        if item.get_closest_marker("needs_model"):
            item.add_marker(skip)
