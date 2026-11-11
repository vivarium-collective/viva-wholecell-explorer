"""Which ParCa the Explorer's model comes from: the shipped fixture, or a fresh ParCa run.

The shipped fixture (``models/parca/parca_state.pkl.gz``) is committed and is not regenerated with
every change to ParCa's inputs, so it can fall behind main (it predated #738's overrides, for one).
A fresh ParCa is made with the existing commands, into a fixed place the Explorer looks in::

    v2ecoli-parca --mode full -o out/parca_fresh
    python scripts/build_cache.py --fixture out/parca_fresh/parca_state.pkl --cache out/cache_fresh

When ``out/cache_fresh`` exists it is the baseline model (``default_cache``); otherwise the shipped
fixture's ``out/cache`` is. ``describe`` says which a cache is, for the top bar, from the
provenance sidecar ``v2ecoli-parca`` writes beside its state (the commit it ran from, whether the
tree was dirty, when), which ``build_cache.py`` carries into the cache's ``derived_from``.

Whether a fresh ParCa is due again: ParCa's inputs at the commit it ran from against those of this
checkout now (on main, main's), fingerprinted with git without reading files -- the tree of ``v2ecoli/processes/parca``
(its code, flat files and overrides) and the ecoli-sources commit ``pyproject.toml`` pins.
"""
from __future__ import annotations

import json
import re
import subprocess
from datetime import datetime
from functools import lru_cache
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SHIPPED_FIXTURE = REPO / "models" / "parca" / "parca_state.pkl.gz"
SHIPPED_CACHE = REPO / "out" / "cache"
FRESH_STATE = REPO / "out" / "parca_fresh" / "parca_state.pkl"
FRESH_CACHE = REPO / "out" / "cache_fresh"
PARCA_DIR = "v2ecoli/processes/parca"
HOW = ("v2ecoli-parca --mode full -o out/parca_fresh, then scripts/build_cache.py "
       "--fixture out/parca_fresh/parca_state.pkl --cache out/cache_fresh")


def _git(*args, timeout=20) -> "str | None":
    """git's output, or None when it fails (a commit this clone does not have, say)."""
    try:
        r = subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True,
                           errors="replace", timeout=timeout)
    except (OSError, subprocess.SubprocessError):
        return None
    return r.stdout.strip() if r.returncode == 0 else None


def main_commit() -> str:
    """The local main branch's commit, or "" without one."""
    return _git("rev-parse", "--verify", "--quiet", "refs/heads/main") or ""


def inputs(ref: str) -> dict:
    """ParCa's inputs at a commit: {"parca_tree": the git tree of v2ecoli/processes/parca,
    "ecoli_sources": the pinned ecoli-sources commit}; empty values where git cannot say."""
    tree = _git("rev-parse", f"{ref}:{PARCA_DIR}") or ""
    m = re.search(r'ecoli-sources\s*=\s*\{[^}]*rev\s*=\s*"([0-9a-f]+)"', _git("show", f"{ref}:pyproject.toml") or "")
    return {"parca_tree": tree, "ecoli_sources": m.group(1) if m else ""}


def default_cache() -> Path:
    """The baseline model's cache: a fresh ParCa's when there is one, else the shipped fixture's."""
    return FRESH_CACHE if (FRESH_CACHE / "simData.cPickle").exists() else SHIPPED_CACHE


@lru_cache(maxsize=None)
def _fixture_date() -> str:
    return _git("log", "-1", "--format=%cd", "--date=format:%-d %b %Y", "--",
                str(SHIPPED_FIXTURE.relative_to(REPO))) or ""


def _source_of(cache_dir) -> dict:
    try:
        cv = json.loads((Path(cache_dir) / "cache_version.json").read_text())
    except (OSError, ValueError):
        return {}
    chain = cv.get("derived_from") or []
    return chain[0] if chain else {}


def _day(iso: str) -> str:
    try:
        return datetime.strptime(iso[:10], "%Y-%m-%d").strftime("%-d %b %Y")
    except (TypeError, ValueError):
        return ""


def describe(cache_dir) -> dict:
    """Which ParCa ``cache_dir`` was built from: {"kind": "shipped" | "fresh" | "other", "label",
    "detail", and when its sidecar says, "commit", "date", "on_main", "stale", "stale_why"}."""
    src = _source_of(cache_dir)
    path = src.get("path") or ""
    if path and Path(path).resolve() == SHIPPED_FIXTURE.resolve():
        when = _fixture_date()
        return {"kind": "shipped", "label": "shipped ParCa",
                "detail": f"the committed fixture{f', last made {when}' if when else ''}. For main's "
                          f"current ParCa, run {HOW}"}
    prov = src.get("provenance") or {}
    code = ((prov.get("code") or {}).get("v2ecoli") or {}) if isinstance(prov, dict) else {}
    fresh = bool(path) and Path(path).resolve() == FRESH_STATE.resolve()
    # any other build is named by its cache, which says more than its ParCa file (parca_state.pkl)
    out = {"kind": "fresh" if fresh else "other",
           "label": "fresh ParCa" if fresh else Path(cache_dir).name}
    commit = code.get("commit")
    if not commit:
        out["detail"] = f"{path or cache_dir}; its ParCa run recorded no commit"
        return out
    main = main_commit()
    on_main = bool(main) and (commit == main or _git("merge-base", "--is-ancestor", commit, main) is not None)
    out.update(commit=commit, date=_day(prov.get("created_at") or ""), on_main=on_main, stale=False, stale_why="")
    where = "main" if on_main else "a commit not on main"
    out["detail"] = (f"ParCa run {out['date'] or ''} from {where} at {commit[:9]}"
                     f"{' with uncommitted changes' if code.get('dirty') else ''}").replace("  ", " ")
    if fresh:
        made, now = inputs(commit), inputs("HEAD")
        what = {"parca_tree": "ParCa's code or data", "ecoli_sources": "the ecoli-sources data"}
        changed = [k for k in what if made.get(k) and now.get(k) and made[k] != now[k]]
        if changed:
            out["stale"] = True
            out["stale_why"] = (f"{' and '.join(what[k] for k in changed)} changed in this checkout since; "
                                f"to bring it up to date, run {HOW}")
    return out


def only_parca_differs(run_src: dict, ref_src: dict, same_model: bool, perturbations) -> bool:
    """Two models differ only by which ParCa built them: both are main's ParCa (the shipped fixture
    or a fresh run), they are not the same build, and the run perturbed nothing. Then a run is not a
    variant of the baseline, just made with another ParCa of the same model (describe() gives each)."""
    mains = ("shipped", "fresh")
    return (not same_model and not perturbations and run_src.get("kind") in mains and ref_src.get("kind") in mains
            and (run_src.get("kind") != ref_src.get("kind") or run_src.get("commit") != ref_src.get("commit")))
