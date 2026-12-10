"""The process catalog: what each process and step of the cell is, as the model's own code says.

Built by ``viva_wholecell_explorer_builders.v2ecoli.process_catalog`` inside the model's checkout (see
``viva_wholecell_explorer.builders``); this module only asks for it and searches it.
"""
from __future__ import annotations

import os
import re

from viva_wholecell_explorer import builders

CATALOG_VERSION = 5


def load_or_build(cache_dir, index_dir=None, repo=None, skip_verify=None, settings=None) -> dict:
    """The catalog of ``cache_dir`` built by ``repo``'s code (default: the model's checkout); blocks
    while it builds, raises ``builders.BuildFailed``. ``skip_verify`` defaults to the
    ``V2ECOLI_SKIP_CACHE_VERIFY`` the Explorer set (a stale cache shown anyway)."""
    if skip_verify is None:
        skip_verify = os.environ.get("V2ECOLI_SKIP_CACHE_VERIFY") == "1"
    return builders.build_now("process_catalog", cache_dir, repo, index_dir, skip_verify, settings=settings)


def search(catalog: dict, q: str, limit: int = 4) -> list[dict]:
    """Processes whose label, name or class matches every word of the query."""
    words = [w for w in q.lower().split() if w]
    if not words:
        return []
    hits = []
    for p in catalog["processes"].values():
        if p["kind"] in ("unique update", "infrastructure"):
            continue
        # match at word starts only ('lexa' must not hit compLEXAtion); CamelCase class
        # names split into words (PolypeptideElongation -> polypeptide elongation)
        cls = re.sub(r"(?<=[a-z])(?=[A-Z])", " ", p["process_class"].rsplit(".", 1)[-1])
        tokens = re.split(r"[^a-z0-9]+", " ".join([p["label"], p["name"], cls]).lower())
        if all(any(t.startswith(w) for t in tokens) for w in words):
            exact = p["label"].lower().startswith(q.lower().strip())
            hits.append((0 if exact else 1, len(p["label"]), p))
    hits.sort(key=lambda h: h[:2])
    return [h[2] for h in hits[:limit]]
