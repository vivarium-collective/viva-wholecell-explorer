"""Whether a ParCa cache holds what the model checkout's ParCa inputs make, for the tests that rebuild
model values from those input files (``test_browser_regulation``): when it does not, a value the
Explorer cannot rebuild is the cache's age, not a misread rule.

A test helper, not part of the Explorer: it runs the model's own checks (its ``cache_version`` and
``scripts/parca_fixture.py``), which the viewer never imports or runs. The tests run with the model's
Python, so they can.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

from viva_wholecell_explorer import parca_source as ps


def fixture_matches_inputs() -> "tuple[bool | None, str]":
    """Whether the shipped fixture was built from the checkout's ParCa inputs, by the check CI runs
    (``scripts/parca_fixture.py check``: the input fingerprint against ``parca_inputs.lock.json``).
    ``(None, why)`` when the checkout has no such script or lock."""
    import importlib.util
    repo = Path(os.fspath(ps.REPO))
    script = repo / "scripts" / "parca_fixture.py"
    if not script.is_file():
        return None, "no scripts/parca_fixture.py here to check the shipped fixture with"
    spec = importlib.util.spec_from_file_location("_v2ecoli_parca_fixture", script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not mod.LOCK_PATH.is_file():
        return None, f"no {mod.LOCK_PATH.relative_to(repo)} to check the shipped fixture against"
    locked = json.loads(mod.LOCK_PATH.read_text(encoding="utf-8")).get("fingerprint")
    if locked == mod.compute_fingerprint(repo)["fingerprint"]:
        return True, ""
    return False, ("ParCa's inputs changed since the shipped fixture was built "
                   "(scripts/parca_fixture.py check); regenerate the fixture, then rebuild the cache")


def inputs_current(cache_dir) -> dict:
    """``{"current": True | False | None, "why"}``; None when the cache does not say enough to tell
    (a variant's own build, or no record).

    Three checks, each the one v2ecoli already uses: the cache against the fixture and code it was
    built from (``verify_cache_version``, what the model runs at load), the shipped fixture against
    the input files (``scripts/parca_fixture.py check``), and a fresh ParCa run against the checkout
    (``parca_source.describe``)."""
    import warnings
    from v2ecoli.library.cache_version import StaleCacheError, verify_cache_version
    try:
        with warnings.catch_warnings():      # its lineage warnings are not about the inputs
            warnings.simplefilter("ignore")
            verify_cache_version(str(cache_dir))
    except StaleCacheError as e:
        first = next((ln.strip() for ln in str(e).splitlines() if ln.strip()), "")
        return {"current": False, "why": f"the cache is out of date with this checkout ({first}); rebuild it"}
    except Exception as e:  # noqa: BLE001 -- an unreadable record cannot say either way
        return {"current": None, "why": f"could not check the cache's version: {e}"}
    d = ps.describe(cache_dir)
    if d["kind"] == "shipped":
        ok, why = fixture_matches_inputs()
        return {"current": ok, "why": why}
    if d.get("stale"):
        return {"current": False, "why": d["stale_why"]}
    if d["kind"] == "fresh":
        return {"current": True, "why": ""}
    return {"current": None, "why": f"{d['label']} is not the model's own ParCa ({d.get('detail', '')})"}
