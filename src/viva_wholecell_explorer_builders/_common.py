"""Small helpers every builder shares (standard library only)."""
from __future__ import annotations

import json
import os
import tempfile
from bisect import bisect_left
from pathlib import Path


def percentiles(values: dict, measured) -> dict:
    """id -> the share of the ``measured`` ids whose value is strictly lower (0 to 1), for each measured id. Equal
    values get the same share, whatever their order. An id that is not measured gets none and is not counted: a value
    the model filled in says nothing about where the molecule stands."""
    ranked = {i: values[i] for i in measured if values.get(i) is not None}
    low_to_high = sorted(ranked.values())
    return {i: bisect_left(low_to_high, v) / len(ranked) for i, v in ranked.items()}


def find_cell(state: dict):
    """The cell's (agent id, agent state): the first agent with a bulk store."""
    for aid, s in (state.get("agents") or {}).items():
        if isinstance(s, dict) and "bulk" in s:
            return aid, s
    return None, None


def walk_instances(node, path=()):
    """(path, instance, node) for every process node under ``node``."""
    if isinstance(node, dict):
        if "instance" in node and ("address" in node or "_type" in node):
            yield path, node["instance"], node
            return
        for k, v in node.items():
            yield from walk_instances(v, path + (str(k),))


def write_json(obj: dict, path) -> None:
    """Written whole or not at all: to a temporary file, read back, then moved into place."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    with os.fdopen(fd, "w") as fh:
        json.dump(obj, fh)
    json.loads(Path(tmp).read_text(encoding="utf-8"))
    os.chmod(tmp, 0o644)
    os.replace(tmp, path)
