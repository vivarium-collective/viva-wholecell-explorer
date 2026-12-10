"""Which ParCa the Explorer's model comes from: the shipped fixture, or a fresh ParCa run.

The shipped fixture (``models/parca/parca_state.pkl.gz``) is committed and is not regenerated with
every change to ParCa's inputs, so it can fall behind main (it predated #738's overrides, for one).
A fresh ParCa is made as v2ecoli makes one, with its own commands and default folders (ParCa
writes ``out/sim_data``; the cache it builds replaces ``out/cache``, docs/generate_full_parca.md)::

    v2ecoli-parca --mode full
    python scripts/build_cache.py --fixture out/sim_data/parca_state.pkl

The Explorer looks in no folder of its own: its model is ``out/cache``, the cache every v2ecoli
simulation reads by default, unless ``--cache`` (or the workspace's ``ui.explorer.cache``) names
another.
``describe`` says which ParCa a cache is from, for the top bar, from what the cache records: the
``derived_from`` chain ``build_cache.py`` writes, which carries the provenance sidecar
``v2ecoli-parca`` writes beside its state (the commit it ran from, whether the tree was dirty,
when, and the build's options). A build with v2ecoli-parca's default options, in fast mode (its
default) or full, is a fresh ParCa of the model, wherever it is kept; one with overrides, another manifest, new genes or
another RNA-seq source is a variant's own build.

Whether a fresh ParCa is due again: ParCa's inputs at the commit it ran from against those of this
checkout now (on main, main's), fingerprinted with git without reading files -- the tree of ``v2ecoli/processes/parca``
(its code, flat files and overrides) and the ecoli-sources commit ``pyproject.toml`` pins.
"""
from __future__ import annotations

from viva_wholecell_explorer.checkout import lazy

import json
import re
import subprocess
from datetime import datetime
from functools import lru_cache
from pathlib import Path

REPO = lazy()                 # the model's checkout (checkout.py)
SHIPPED_FIXTURE = REPO / "models" / "parca" / "parca_state.pkl.gz"
DEFAULT_CACHE = REPO / "out" / "cache"          # scripts/build_cache.py's default --cache
PARCA_DIR = "v2ecoli/processes/parca"
HOW = "v2ecoli-parca --mode full, then scripts/build_cache.py --fixture out/sim_data/parca_state.pkl"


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


@lru_cache(maxsize=None)
def _fixture_date() -> str:
    return _git("log", "-1", "--format=%cd", "--date=format:%-d %b %Y", "--",
                str(SHIPPED_FIXTURE.relative_to(REPO))) or ""


def _version_of(cache_dir) -> dict:
    try:
        return json.loads((Path(cache_dir) / "cache_version.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _source_of(cache_dir) -> dict:
    chain = _version_of(cache_dir).get("derived_from") or []
    return chain[0] if chain else {}


# what build_cache.py records of a cache made with options beyond the ParCa state
_CACHE_OPTIONS = ("bundle_manifest", "bundle_overrides", "new_genes", "perturbations", "condition", "fixed_media")


def _unmodified(cache_dir, src: dict, prov: dict) -> bool:
    """The cache is the model's own ParCa, with nothing added: one layer (the ParCa run), a
    v2ecoli-parca build (fast, its default, or full) with its default options, and no option
    build_cache.py applies on top."""
    cv = _version_of(cache_dir)
    if len(cv.get("derived_from") or []) != 1:
        return False
    if any((cv.get("build_params") or {}).get(k) for k in _CACHE_OPTIONS):
        return False
    b = prov.get("build") or {}
    return (b.get("mode") in ("fast", "full") and not b.get("bundle_manifest") and not b.get("bundle_overrides")
            and b.get("new_genes") in (None, "off") and b.get("rnaseq_source") in (None, "reference")
            and "--no-operons" not in (b.get("argv") or []))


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
    commit = code.get("commit")
    fresh = bool(commit) and isinstance(prov, dict) and _unmodified(cache_dir, src, prov)
    # any other build is named by its cache, which says more than its ParCa file (parca_state.pkl)
    out = {"kind": "fresh" if fresh else "other",
           "label": "fresh ParCa" if fresh else Path(cache_dir).name}
    if not commit:
        out["detail"] = f"{path or cache_dir}; its ParCa run recorded no commit"
        return out
    main = main_commit()
    on_main = bool(main) and (commit == main or _git("merge-base", "--is-ancestor", commit, main) is not None)
    out.update(commit=commit, date=_day(prov.get("created_at") or ""), on_main=on_main, stale=False, stale_why="")
    where = "main" if on_main else "a commit not on main"
    mode = ((prov.get("build") or {}).get("mode") or "") if isinstance(prov, dict) else ""
    out["detail"] = (f"ParCa run{f' ({mode} mode)' if mode else ''} {out['date'] or ''} from {where} at {commit[:9]}"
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
