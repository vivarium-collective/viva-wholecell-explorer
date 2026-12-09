"""Does a checkout's code match what a model build (cache) was made from?

``verify_cache_version`` decides -- the same check the model runs when it loads a cache -- run here
with the checkout's own code. When it says stale, ``fingerprint_diff`` says which files were added,
removed or changed. Stale is information, not a refusal: the viewer labels the model and says how
it differs.
"""
from __future__ import annotations

import re
from pathlib import Path


def build(cache_dir, repo_root=None, ref="main", marker=None) -> dict:
    """``marker``: the cache's cache_version.json time, which keys the result (a rebuild changes it)."""
    from v2ecoli.library.cache_version import (
        StaleCacheError, compute_cache_version, fingerprint_diff, read_cache_version, verify_cache_version)
    p = Path(cache_dir)
    out: dict = {"cache": str(p), "fresh": None}
    try:
        verify_cache_version(str(p), repo_root=str(repo_root) if repo_root else None)
        out["fresh"] = True
    except StaleCacheError as e:
        first = str(e).strip().splitlines()[0]
        reason = first.split(": ", 1)[-1] if ": " in first else first
        out.update(fresh=False, reason=re.sub(r"\s*\(see [^)]*\)", "", reason).rstrip(" ."))
        stored = read_cache_version(str(p))
        if stored is not None:
            current = compute_cache_version(build_params=stored.build_params, derived_from=stored.derived_from)
            d = fingerprint_diff(stored, current)
            out["differences"] = [
                {"path": f, "change": "added since" if v.get("stored") is None
                 else "removed since" if v.get("current") is None else "changed"}
                for f, v in sorted((d.get("files") or {}).items())]
            out["other"] = [k for k in ("context_fold_affecting", "build_params") if d.get(k)] + \
                (["derived_from"] if d.get("derived_from_changed") else [])
    return out
