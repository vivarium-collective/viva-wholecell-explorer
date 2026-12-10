"""The process catalog of a viva-mgen model: every process in the whole cell, what it reads and writes.

Read from the composite viva-mgen builds for its cell (``viva_mgen.composites.mgen.build_mgen``): each
process node's class, the stores its ports are wired to, its configuration, and the class's docstring
and source line.
"""
from __future__ import annotations

import importlib
import inspect
from pathlib import Path

VERSION = 5


def _source(cls, repo_root, ref) -> "dict | None":
    try:
        file = Path(inspect.getsourcefile(cls)).resolve()
        line = inspect.getsourcelines(cls)[1]
        rel = file.relative_to(Path(repo_root).resolve())
    except (TypeError, OSError, ValueError):
        return None
    url = f"https://github.com/vivarium-collective/viva-mgen/blob/{ref}/{rel}#L{line}" if ref else None
    return {"file": str(rel), "line": line, "url": url}


def _path(p) -> str:
    return "/".join(str(x) for x in p) if isinstance(p, (list, tuple)) else str(p)


def _plain(v):
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v][:50]
    return v if isinstance(v, (int, float, str, bool)) or v is None else repr(v)


def build(cache_dir, repo_root=None, ref=None, **_opts) -> dict:
    from viva_mgen.composites.mgen import build_mgen

    doc = build_mgen()
    processes = {}
    for name, node in doc.items():
        if not (isinstance(node, dict) and node.get("_type") == "process"):
            continue
        address = node.get("address", "")
        dotted = address.split(":", 1)[-1]
        module, _, cls_name = dotted.rpartition(".")
        try:
            cls = getattr(importlib.import_module(module), cls_name)
        except (ImportError, AttributeError):
            cls = None
        doc_text = inspect.getdoc(cls) or "" if cls is not None else ""
        label = name.replace("_", " ")
        processes[name] = {
            "path": name, "name": name, "label": label, "kind": "process",
            "class": dotted, "process_class": dotted, "partitioned_as": None, "base": None,
            "source": _source(cls, repo_root, ref) if cls is not None and repo_root else None,
            "contract": None, "doc": doc_text,
            "inputs": {p: _path(v) for p, v in (node.get("inputs") or {}).items()},
            "outputs": {p: _path(v) for p, v in (node.get("outputs") or {}).items()},
            "writes_listeners": [], "writes_fields": {},
            "settings": _plain(node.get("config") or {}),
        }
    return {"version": VERSION, "agent_id": "cell", "processes": processes, "flags": {},
            "zero_reasons": {"reasons": [], "not_given": {}}, "listener_fields": []}
