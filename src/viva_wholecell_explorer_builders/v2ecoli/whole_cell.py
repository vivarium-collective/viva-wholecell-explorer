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

#: the chromosome at each tick, for the Cell player: where things sit on it, as the listeners write them at the
#: end of each tick -- a position in bp from oriC (+ clockwise, - counter-clockwise; replication_data's and
#: rnap_data's convention) and the chromosome domain it is on (a copy made by replication has its own)
CHROMOSOME = {
    "origin": "oriC", "terminus": "terminus",
    "forks": {"label": "replication forks", "short": "forks", "coordinate": "listeners__replication_data__fork_coordinates",
              "domain": "listeners__replication_data__fork_domains"},
    "layers": [
        {"key": "rnap", "label": "transcribing RNA polymerases", "short": "RNA polymerases",
         "coordinate": "listeners__rnap_data__active_rnap_coordinates",
         "domain": "listeners__rnap_data__active_rnap_domain_indexes",
         # how many there are (a quantity above): a tick whose list is not that long did not list them (the
         # listener writes an empty list at the first tick, before it has run), and is said, not drawn as none
         "count": "active_rnap"},
        {"key": "tf", "label": "bound transcription factors", "short": "transcription factors",
         "coordinate": "listeners__rna_synth_prob__bound_TF_coordinates",
         "domain": "listeners__rna_synth_prob__bound_TF_domains",
         # which transcription unit's promoter each is bound to, and which factor it is (its index in the
         # model's TFs): what lets the player keep only the factors on one gene's units
         "unit": "listeners__rna_synth_prob__bound_TF_TUs",
         "which": "listeners__rna_synth_prob__bound_TF_indexes"}],
    # the family tree of the copies (each copy's two children), where a run kept the model's own list of them (a run
    # recorded with per-molecule output; until viva-emitters#66 only up to the first round it records): else the
    # player works it out from when each copy starts being copied and how the model numbers new copies
    "tree": {"domains": "unique__chromosome_domain__domain_index", "children": "unique__chromosome_domain__child_domains",
             "live": "unique__chromosome_domain___entryState"},
    "events": [
        {"key": "headon", "label": "head-on collisions", "short": "head-on",
         "about": "a replication fork passed an RNA polymerase transcribing towards it; the polymerase was removed and its transcript cut short",
         "coordinate": "listeners__rnap_data__headon_collision_coordinates"},
        {"key": "codirectional", "label": "co-directional collisions", "short": "co-directional",
         "about": "a replication fork passed an RNA polymerase transcribing the same way; in this model it is removed too, its transcript cut short",
         "coordinate": "listeners__rnap_data__codirectional_collision_coordinates"}],
}

#: what the Cell player's readouts show, by the keys above: the cell's size, its machinery at work, and the parts
#: its dry mass is made of
CELL = {"volume": "volume", "machinery": ["active_ribosomes", "active_rnap", "replisomes", "n_oric", "chromosomes"],
        "mass_parts": ["protein_mass", "rna_mass", "dna_mass", "small_molecule_mass"], "mass_total": "dry_mass"}


#: each molecule on its own, for the Cell player's exact view (each transcript on its own RNA polymerase, each ribosome
#: on its own mRNA): what a recording adds to its parquet output to keep it (``emit_paths``: v2ecoli's emitter
#: writes the whole ``unique`` store for these), and, per kind, its columns: the flag that marks a row as a molecule
#: (``live``; the arrays keep free slots too: viva-emitters#63), the count of that kind the run records each tick,
#: which the live rows must equal, and the fields the player reads. A run recorded without it has none of these
#: columns, and the player draws what the listeners record instead.
PER_MOLECULE = {
    "emit_paths": [["unique", "RNA"], ["unique", "active_RNAP"], ["unique", "active_ribosome"]],
    "kinds": {
        "rna": {"live": "unique__RNA___entryState", "count": "listeners__unique_molecule_counts__RNA",
                "fields": {"id": "unique__RNA__unique_index", "unit": "unique__RNA__TU_index",
                           "polymerase": "unique__RNA__RNAP_index", "length": "unique__RNA__transcript_length",
                           "finished": "unique__RNA__is_full_transcript", "translatable": "unique__RNA__can_translate"}},
        "rnap": {"live": "unique__active_RNAP___entryState", "count": "listeners__unique_molecule_counts__active_RNAP",
                 "fields": {"id": "unique__active_RNAP__unique_index", "coordinate": "unique__active_RNAP__coordinates",
                            "domain": "unique__active_RNAP__domain_index", "forward": "unique__active_RNAP__is_forward"}},
        "ribosome": {"live": "unique__active_ribosome___entryState",
                     "count": "listeners__unique_molecule_counts__active_ribosome",
                     "fields": {"id": "unique__active_ribosome__unique_index", "protein": "unique__active_ribosome__protein_index",
                                "mrna": "unique__active_ribosome__mRNA_index",
                                "position": "unique__active_ribosome__pos_on_mRNA"}},
    },
}
