"""Facts of a viva-mgen model the viewer reads beside its other views: where its genome's origin and terminus are.

viva-mgen's chromosome (``processes/chromosome.py``) has the origin at genome position 0, which on a circle is the last
base, ``constants.GENOME_LENGTH_BP``, and the forks meet half-way round. A place in its regulation view is a genome
position, less the genome's length past half-way, so ``before`` is 0. Its gene table has every gene of the genome it
simulates and no other, so there are none to list as left out: ``other_genes`` is not given.
"""
from __future__ import annotations


def build(cache_dir, repo_root=None, ref=None, **_opts) -> dict:
    from viva_mgen.constants import GENOME_LENGTH_BP

    from viva_wholecell_explorer_builders.mgen.whole_cell import CHROMOSOME
    n = int(GENOME_LENGTH_BP)
    return {"genome": {"origin": 0, "length": n, "before": 0,
                       "sites": {"origin": {"id": CHROMOSOME["origin"], "at": n},
                                 "terminus": {"id": CHROMOSOME["terminus"], "at": n // 2}}}}
