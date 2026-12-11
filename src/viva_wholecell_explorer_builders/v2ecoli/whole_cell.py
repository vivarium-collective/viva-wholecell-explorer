"""The whole cell over a run, as v2ecoli records it: the panels the Explorer's whole-cell page draws.

Plain data, read by the Explorer itself (no model code is imported). Each quantity is a listener column
(``column``, a vector reduced by ``reduce``) or a unique molecule the run's ledger counts (``unique``).
``key`` names it for the page's facts beside the charts (dry mass from start to end, doubling time,
initiations per oriC ...); ``extra`` are read for those facts without a chart of their own.
"""

PANELS = [
    {"title": "Dry mass and what it is made of", "unit": "fg", "opts": {"zero": True}, "series": [
        {"key": "dry_mass", "label": "dry mass", "column": "listeners__mass__dry_mass"},
        {"key": "protein_mass", "label": "protein", "column": "listeners__mass__protein_mass"},
        {"key": "small_molecule_mass", "label": "small molecules", "column": "listeners__mass__smallMolecule_mass"},
        {"key": "rna_mass", "label": "RNA", "column": "listeners__mass__rna_mass"},
        {"key": "dna_mass", "label": "DNA", "column": "listeners__mass__dna_mass"}]},
    {"title": "Volume", "unit": "fL", "series": [
        {"key": "volume", "label": "volume", "column": "listeners__mass__volume"}]},
    {"title": "Replication", "unit": "", "opts": {"int": True, "step": True, "zero": True, "eventLabels": True}, "series": [
        {"key": "n_oric", "label": "oriC", "column": "listeners__replication_data__number_of_oric"},
        {"key": "replisomes", "label": "replisomes (forks)", "unique": "active_replisome"},
        {"key": "chromosomes", "label": "full chromosomes", "unique": "full_chromosome"}]},
    {"title": "ppGpp", "unit": "µM", "series": [
        {"key": "ppgpp", "label": "ppGpp", "column": "listeners__growth_limits__ppgpp_conc"}]},
    {"title": "Ribosome elongation rate", "unit": "aa/s", "series": [
        {"key": "elongation_rate", "label": "effective elongation rate",
         "column": "listeners__ribosome_data__effective_elongation_rate"}]},
    {"title": "tRNA charged (mean over tRNAs)", "unit": "", "opts": {"pct": True}, "series": [
        {"key": "trna_charged", "label": "charged fraction", "column": "listeners__growth_limits__fraction_trna_charged",
         "reduce": "mean"}]},
    {"title": "Active ribosomes", "unit": "", "opts": {"int": True}, "series": [
        {"key": "active_ribosomes", "label": "translating ribosomes", "unique": "active_ribosome"}]},
    {"title": "Active RNA polymerases", "unit": "", "opts": {"int": True}, "series": [
        {"key": "active_rnap", "label": "transcribing RNAPs", "unique": "active_RNAP"}]},
]

EXTRA = [{"key": "cell_mass", "label": "cell mass", "unit": "fg", "column": "listeners__mass__cell_mass"}]

#: the listeners these come from, named on the page
SOURCES = ["mass", "replication_data", "growth_limits", "ribosome_data"]
