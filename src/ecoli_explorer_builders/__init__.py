"""Builders: what the Explorer shows about a model, built by the model's own code.

This package runs inside the model's checkout, with the checkout's own Python and its model package
first on the path (the Explorer's runner, ``ecoli_explorer.builders``, sets that up). It imports
only the standard library, numpy and the model -- never ``ecoli_explorer`` -- so it reads any
branch, including ones made before it existed.

A builder writes one view file: JSON with a header (``view``, ``schema``, ``family``,
``built_with``) and the view's own keys. Builders are grouped by model family; v2ecoli's are in
``ecoli_explorer_builders.v2ecoli``.
"""

#: view name -> (family module, schema). The schema rises whenever a view's content changes shape.
VIEWS = {
    "process_catalog": ("ecoli_explorer_builders.v2ecoli.process_catalog", 5),
    "name_index": ("ecoli_explorer_builders.v2ecoli.name_index", 3),
    "regulation": ("ecoli_explorer_builders.v2ecoli.regulation", 5),
    "model_facts": ("ecoli_explorer_builders.v2ecoli.model_facts", 2),
    "parca_sources": ("ecoli_explorer_builders.v2ecoli.parca_sources", 1),
    "cache_check": ("ecoli_explorer_builders.v2ecoli.cache_check", 1),
    "workflow_branch": ("ecoli_explorer_builders.v2ecoli.workflow_branch", 1),
}
#: views of the model's code alone, the same for every model build: built without a cache
CODE_ONLY = {"parca_sources", "workflow_branch"}
FAMILIES = {"v2ecoli": "v2ecoli"}        # family -> the model package it reads
