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

