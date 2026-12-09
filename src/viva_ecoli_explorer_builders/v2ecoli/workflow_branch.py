"""One branch (variant, seed) of a workflow sweep, as the model's own workflow code expands it."""
from __future__ import annotations

import json


def build(cache_dir=None, repo_root=None, ref="main", config="{}", variant="0", seed="0") -> dict:
    from v2ecoli.workflow.variants import expand_branches
    v, s = int(variant), int(seed)
    spec = next((b for b in expand_branches(json.loads(config)) if b.variant_index == v and b.seed == s), None)
    return {"branch": None if spec is None else {"variant_name": spec.variant_name,
                                                 "overrides": dict(spec.overrides)}}
