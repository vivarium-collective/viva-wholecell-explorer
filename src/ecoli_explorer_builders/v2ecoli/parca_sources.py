"""The files ParCa reads, as the model's own code finds and loads them (no model build needed).

* ``files``: every source key and the file it resolves to (``SourceBundle``), with the
  ``ecoli-sources`` package these come from (version and commit), as installed in the checkout;
* ``loaded``: what ParCa's loader opens with step 1's options -- each key it opened and the
  attribute it landed on -- and its merge tables (``removed_data`` / ``added_data`` /
  ``modified_data``), from running ``KnowledgeBaseEcoli`` on a bundle that records every open.

The viewer reads the files themselves (they are data), parses step 1's options from its source,
and passes them here as ``loader_options`` (JSON).
"""
from __future__ import annotations

import json

# tables the loader puts somewhere other than <folder>.<file stem> (knowledge_base_raw.py)
SPECIAL_ATTR = {"sequence": "genome_sequence"}
TPM_ATTR = "rnaseq_tpm_tables"


def _package() -> dict:
    import importlib.metadata as md
    try:
        dist = md.distribution("ecoli-sources")
        url = json.loads(dist.read_text("direct_url.json") or "{}")
        return {"name": "ecoli-sources", "version": dist.version,
                "commit": (url.get("vcs_info") or {}).get("commit_id")}
    except md.PackageNotFoundError:
        return {"name": "ecoli-sources", "version": None, "commit": None}


def _files() -> dict:
    from v2ecoli.processes.parca.reconstruction.ecoli.sources import SourceBundle
    b = SourceBundle()
    out = {}
    for k in sorted(b.keys_with_prefix("")):
        try:
            out[k] = str(b.path(k))
        except Exception:                    # noqa: BLE001 -- a key without a file: listed, no path
            out[k] = None
    return out


def _loaded(options: dict) -> dict:
    from v2ecoli.processes.parca.reconstruction.ecoli import knowledge_base_raw as kbr
    from v2ecoli.processes.parca.reconstruction.ecoli.sources import SourceBundle, relpath_to_key

    opened: dict = {}

    class Recording(SourceBundle):
        def resolve_relpath(self, rel, *a, **k):
            key = relpath_to_key(rel)
            stem = rel.replace("\\", "/").rsplit(".", 1)[0]
            opened.setdefault(key, SPECIAL_ATTR.get(stem, stem.replace("/", ".")))
            return super().resolve_relpath(rel, *a, **k)

        def path(self, key, *a, **k):
            opened.setdefault(key, f"{TPM_ATTR}[{key!r}]")
            return super().path(key, *a, **k)

    kb = kbr.KnowledgeBaseEcoli(bundle=Recording(), **options)
    return {"opened": opened, "removed": dict(kb.removed_data), "added": dict(kb.added_data),
            "modified": dict(kb.modified_data),
            "list_of_dict": [p.replace("\\", "/") for p in kb.list_of_dict_filenames]}


def build(cache_dir=None, repo_root=None, ref="main", loader_options="{}") -> dict:
    out = {"files": _files(), "package": _package()}
    try:
        out["loaded"] = _loaded(json.loads(loader_options))
    except Exception as e:                   # noqa: BLE001 -- the files are still listed
        out["loaded"] = None
        out["missing"] = {"loaded": f"{type(e).__name__}: {e}"}
    return out
