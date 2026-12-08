"""A cache this Explorer's code rejects is not necessarily out of date: when it lies in another
checkout (an investigation worktree) and is current for that checkout's code, it was built for other
code. The Explorer says so -- and does not tell the user to rebuild it (replays.own_code_check)."""
from __future__ import annotations

from pathlib import Path

import pytest

from ecoli_explorer import replays


def _checkout(root: Path, name: str) -> Path:
    d = root / name
    (d / ".git").mkdir(parents=True)
    (d / "v2ecoli").mkdir()
    (d / "v2ecoli" / "__init__.py").write_text("")
    (d / "out" / "cache").mkdir(parents=True)
    return d


@pytest.fixture
def checkouts(tmp_path, monkeypatch):
    """Two worktrees beside this Explorer's; the stub cache check accepts a cache only against the
    code of the checkout named as its own (what verify_cache_version does with repo_root)."""
    from v2ecoli.library import cache_version
    mine, other = _checkout(tmp_path, "v2ecoli-mine"), _checkout(tmp_path, "v2ecoli-dnaa-x")
    monkeypatch.setattr(replays, "REPO", mine)
    accepts = {}

    def verify(cache, repo_root=None, **kw):
        if accepts.get(str(Path(cache).resolve())) != repo_root:
            raise cache_version.StaleCacheError("inputs_hash mismatch")

    monkeypatch.setattr(cache_version, "verify_cache_version", verify)
    monkeypatch.setattr(replays, "_git_at", lambda path, *a: "investigation/x\n")
    return {"mine": mine, "other": other, "accepts": accepts}


def test_a_cache_current_for_its_own_checkout_is_built_for_other_code(checkouts):
    cache = checkouts["other"] / "out" / "cache"
    checkouts["accepts"][str(cache.resolve())] = str(checkouts["other"])
    own = replays.own_code_check(cache)
    assert own == {"checkout": str(checkouts["other"]), "name": "v2ecoli-dnaa-x",
                   "branch": "investigation/x", "current": True}


def test_a_cache_stale_for_its_own_checkout_too_is_out_of_date(checkouts):
    own = replays.own_code_check(checkouts["other"] / "out" / "cache")
    assert own is not None and own["current"] is False


def test_a_cache_in_this_explorers_checkout_or_none_has_no_other_code(checkouts, tmp_path):
    assert replays.own_code_check(checkouts["mine"] / "out" / "cache") is None
    loose = tmp_path / "not_a_checkout" / "cache"
    loose.mkdir(parents=True)
    assert replays.own_code_check(loose) is None
