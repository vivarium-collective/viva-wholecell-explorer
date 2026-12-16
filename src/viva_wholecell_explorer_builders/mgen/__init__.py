"""Builders for viva-mgen, the process-bigraph reproduction of the Karr 2012 *Mycoplasma genitalium*
whole-cell model.

viva-mgen has no fitted-model file like E. coli's ``simData.cPickle``: its model build is the folder of
datasets it reads (``datasets/``: the iPS189 metabolic network, the gene list, Karr's complexes,
expression and regulation tables). The Explorer is given that folder as the cache, and the builders here
read it through viva-mgen's own loaders (``viva_mgen.kb``), so what they show is what the model reads.
"""

def build_sha256(data_dir) -> str:
    """The identity of a viva-mgen model build: one hash over every file of its datasets folder (name
    and bytes, in name order). The name index and every recording of the model say which build they
    came from with it, so the Explorer can tell a recording of this build from one of another."""
    import hashlib
    from pathlib import Path
    sha = hashlib.sha256()
    for f in sorted(p for p in Path(data_dir).iterdir() if p.is_file() and not p.name.startswith(".")):
        sha.update(f.name.encode() + f.read_bytes())
    return sha.hexdigest()



def measurement_columns(cell: dict) -> dict:
    """The cell's scalar observables as listener-style columns (``listeners__<group>__<field>``): every
    number in a store group, and each entry of a small map of numbers (mass fractions ...). Per-gene maps
    are amounts, recorded in the ledger. The recorder records these every bin (and a map a process fills only
    after the first step, as it fills it), and the process catalog
    declares them, so a model's measurements are listed before any run."""
    out = {}
    for group, stores in cell.items():
        if not isinstance(stores, dict):
            continue
        for k, v in stores.items():
            if isinstance(v, bool):
                v = float(v)
            if isinstance(v, (int, float)):
                out[f"listeners__{group}__{k}"] = float(v)
            elif isinstance(v, dict) and 0 < len(v) <= 20 and all(isinstance(x, (int, float)) for x in v.values()):
                for kk, x in v.items():
                    out[f"listeners__{group}__{k}__{kk}"] = float(x)
    return out


def initial_cell(**build_opts) -> dict:
    """The whole cell's state as viva-mgen builds it, before any time passes (no simulation)."""
    from process_bigraph import Composite
    from viva_mgen.composites import build_mgen
    from viva_mgen.core import build_core

    core = build_core()
    doc = build_mgen(core, **build_opts)
    doc.pop("emitter", None)
    return Composite({"state": doc}, core=core).state["cell"]
