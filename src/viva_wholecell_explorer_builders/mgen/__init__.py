"""Builders for viva-mgen, the process-bigraph reproduction of the Karr 2012 *Mycoplasma genitalium*
whole-cell model.

viva-mgen has no fitted-model file like E. coli's ``simData.cPickle``: its model build is the folder of
datasets it reads (``datasets/``: the iPS189 metabolic network, the gene list, Karr's complexes,
expression and regulation tables). The Explorer is given that folder as the cache, and the builders here
read it through viva-mgen's own loaders (``viva_mgen.kb``), so what they show is what the model reads.
"""
