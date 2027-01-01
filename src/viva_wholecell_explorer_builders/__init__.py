"""Builders: what the Explorer shows about a model, built by the model's own code.

This package runs inside the model's checkout, with the checkout's own Python and its model package
first on the path (the Explorer's runner, ``viva_wholecell_explorer.builders``, sets that up). It imports
only the standard library, numpy and the model -- never ``viva_wholecell_explorer`` -- so it reads any
branch, including ones made before it existed.

A builder writes one view file: JSON with a header (``view``, ``schema``, ``family``,
``built_with``) and the view's own keys. Builders are grouped by model family; v2ecoli's are in
``viva_wholecell_explorer_builders.v2ecoli``.
"""

#: view name -> (family module, schema). The schema rises whenever a view's content changes shape.
VIEWS = {
    "process_catalog": ("viva_wholecell_explorer_builders.v2ecoli.process_catalog", 7),
    "name_index": ("viva_wholecell_explorer_builders.v2ecoli.name_index", 5),     # 5: a metabolite's "formula"
    "regulation": ("viva_wholecell_explorer_builders.v2ecoli.regulation", 6),     # 6: percentiles of measured efficiencies only
    "model_facts": ("viva_wholecell_explorer_builders.v2ecoli.model_facts", 7),     # 7: the genome's "other_genes"
    "parca_sources": ("viva_wholecell_explorer_builders.v2ecoli.parca_sources", 1),
    "cache_check": ("viva_wholecell_explorer_builders.v2ecoli.cache_check", 1),
    "workflow_branch": ("viva_wholecell_explorer_builders.v2ecoli.workflow_branch", 1),
    "model_identity": ("viva_wholecell_explorer_builders.v2ecoli.model_identity", 1),
    # how a model without ParCa is made (data files -> loaders -> processes): only a family that builds it
    # has it (the ParCa lineage's pipeline is read by the Explorer itself, model_flow.py)
    "model_pipeline": ("viva_wholecell_explorer_builders.mgen.model_pipeline", 1),
}
#: views of the model's code alone, the same for every model build: built without a cache
CODE_ONLY = {"parca_sources", "workflow_branch"}
# family -> the model package it reads. vEcoli shares v2ecoli's ParCa lineage (sim_data, flat files), so
# the v2ecoli model-page builders read it too (they load sim_data through either model's loader)
FAMILIES = {"v2ecoli": "v2ecoli", "vecoli": "ecoli", "mgen": "viva_mgen"}
#: what the viewer needs to know of each family, beyond its package: how the model calls itself; the file
#: that is its model build (none: every file of the build folder is); where a checkout of it keeps its build
#: by default (``build``), and where an installed package of it does (``installed_build``, inside the
#: package's folder); none: the build is given; and how to make one (``build_hint``: ``{py}`` the Python,
#: ``{cache}`` the folder). Plain data: the viewer reads it without the model's code.
FAMILY_INFO = {
    "v2ecoli": {"name": "v2ecoli", "build_file": "simData.cPickle", "build": "out/cache",
                "build_hint": "{py} scripts/build_cache.py (a few seconds)"},
    "vecoli": {"name": "vEcoli", "build_file": "simData.cPickle", "build": "out/kb",
               "build_hint": "vEcoli's parameter calculator, {py} runscripts/parca.py, writing to {cache}"},
    "mgen": {"name": "viva-mgen", "build": "datasets", "installed_build": "viva_mgen/datasets",
             "build_hint": "its datasets/ folder comes with the viva-mgen repository: check {cache} is there"},
}
#: families whose models come from v2ecoli's ParCa lineage, so v2ecoli's builders read them where they
#: have none of their own; any other family has only the views it builds itself
PARCA_LINEAGE = {"v2ecoli", "vecoli"}


def whole_cell(family: "str | None") -> "dict | None":
    """What the whole-cell page draws for a model ``family``: its ``whole_cell`` module's panels (plain data,
    read without the model's code), the ParCa lineage's where a family of it has none; None when it has none."""
    import importlib
    import importlib.util
    from pathlib import Path
    for fam in [family] + (["v2ecoli"] if family in PARCA_LINEAGE else []):
        name = f"viva_wholecell_explorer_builders.{fam}.whole_cell"
        if fam and importlib.util.find_spec(name) is not None:
            m = importlib.import_module(name)
            return {"panels": m.PANELS, "extra": list(getattr(m, "EXTRA", [])), "sources": list(getattr(m, "SOURCES", [])),
                    # for the Cell player: what the chromosome records at each tick, and which quantities are its
                    # size, machinery and mass (None where the model declares none)
                    "chromosome": getattr(m, "CHROMOSOME", None), "cell": getattr(m, "CELL", None),
                    # every copy of each protein, free or not (None where the model declares no such record)
                    "totals": getattr(m, "TOTALS", None),
                    # the processes that only move copies on and off promoters (None where the model names none)
                    "promoter_moves": getattr(m, "PROMOTER_MOVES", None),
                    # where its own code is in its checkout (None where it does not say: all of it)
                    "code": getattr(m, "CODE", None),
                    # each molecule on its own, when a recording keeps them (None where the model declares none)
                    "per_molecule": getattr(m, "PER_MOLECULE", None),
                    # recorded column -> its unit, where the model's code states one ({} where it declares none)
                    "column_units": dict(getattr(m, "COLUMN_UNITS", {})),
                    # what "Record a run" can turn on (None where the model declares nothing)
                    "record": getattr(m, "RECORD", None),
                    # the Metabolism page's maps and mapping, their files found beside the module (None: none)
                    "metabolism_map": (dict(m.METABOLISM_MAP, dir=str(Path(m.__file__).parent))
                                       if getattr(m, "METABOLISM_MAP", None) else None),
                    # the Metabolic network page's cofactors and how its reactions can be grouped (None: none)
                    "metabolic_network": getattr(m, "METABOLIC_NETWORK", None),
                    # what the Cell player's Process card can draw, each process and its picture ([] where none)
                    "processes": list(getattr(m, "PROCESSES", []))}
    return None


class NotProvided(LookupError):
    """The family builds no such view: its model has nothing it describes."""


def view_module(view: str, family: str = "v2ecoli") -> str:
    """The module that builds ``view`` for a model ``family``: the family's own
    (``viva_wholecell_explorer_builders.<family>.<view>``) where its code differs, else the shared one."""
    import importlib.util
    own = f"viva_wholecell_explorer_builders.{family}.{view}"
    if family != "v2ecoli" and importlib.util.find_spec(own) is not None:
        return own
    if family not in PARCA_LINEAGE:
        raise NotProvided(f"{family} models have no {view} view")
    return VIEWS[view][0]
