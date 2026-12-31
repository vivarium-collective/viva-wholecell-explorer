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
    # where the mass is: each compartment's molecules (count by mass, by the compartment on their ids), as the mass
    # listener sums them (mass_deriver); the molecules it tracks one by one (ribosomes, polymerases, chromosomes,
    # transcripts) it puts in the cytosol, as it does the cell's water. Its own charts only: one scale for all would
    # flatten the rest under the cytosol's, so not in the Cell player's strip, and not ticked in Compare by default
    {"title": "Mass by compartment", "unit": "fg", "player": False, "compare_default": False,
     "opts": {"wide": True, "cols": 3},             # as wide as the page, its nine charts three to a row
     "note": "each compartment's molecules, as the mass listener sums them; the cytosol's includes the cell's water and "
             "every molecule tracked one by one (ribosomes, polymerases, chromosomes, transcripts)",
     "series": [
        {"key": "mass_extracellular", "label": "extracellular mass", "column": "listeners__mass__extracellular_mass"},
        {"key": "mass_outer_membrane", "label": "outer membrane mass", "column": "listeners__mass__outer_membrane_mass"},
        {"key": "mass_periplasm", "label": "periplasm mass", "column": "listeners__mass__periplasm_mass"},
        {"key": "mass_inner_membrane", "label": "inner membrane mass", "column": "listeners__mass__inner_membrane_mass"},
        {"key": "mass_membrane", "label": "membrane mass (which membrane not said)", "column": "listeners__mass__membrane_mass"},
        {"key": "mass_cytosol", "label": "cytosol mass", "column": "listeners__mass__cytosol_mass"},
        {"key": "mass_projection", "label": "cell projection mass", "column": "listeners__mass__projection_mass"},
        {"key": "mass_pilus", "label": "pilus mass", "column": "listeners__mass__pilus_mass"},
        {"key": "mass_flagellum", "label": "flagellum mass", "column": "listeners__mass__flagellum_mass"}]},
    {"title": "Replication", "unit": "", "opts": {"int": True, "step": True, "zero": True, "eventLabels": True}, "series": [
        {"key": "n_oric", "label": "oriC", "column": "listeners__replication_data__number_of_oric"},
        {"key": "replisomes", "label": "replisomes (forks)", "unique": "active_replisome",
         "recorded": "listeners__unique_molecule_counts__active_replisome"},
        {"key": "chromosomes", "label": "full chromosomes", "unique": "full_chromosome",
         "recorded": "listeners__unique_molecule_counts__full_chromosome"}]},
    {"title": "ppGpp", "unit": "µM", "series": [
        {"key": "ppgpp", "label": "ppGpp", "column": "listeners__growth_limits__ppgpp_conc"}]},
    {"title": "Ribosome elongation rate", "unit": "aa/s", "series": [
        {"key": "elongation_rate", "label": "effective elongation rate",
         "column": "listeners__ribosome_data__effective_elongation_rate"}]},
    {"title": "tRNA charged (mean over tRNAs)", "unit": "", "opts": {"pct": True}, "series": [
        {"key": "trna_charged", "label": "charged fraction", "column": "listeners__growth_limits__fraction_trna_charged",
         "reduce": "mean"}]},
    {"title": "Active ribosomes", "unit": "", "opts": {"int": True}, "series": [
        {"key": "active_ribosomes", "label": "translating ribosomes", "unique": "active_ribosome",
         "recorded": "listeners__unique_molecule_counts__active_ribosome"}]},
    {"title": "Active RNA polymerases", "unit": "", "opts": {"int": True}, "series": [
        {"key": "active_rnap", "label": "transcribing RNAPs", "unique": "active_RNAP",
         "recorded": "listeners__unique_molecule_counts__active_RNAP"}]},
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
         # each one's id and each unit's initiations, per tick: what tells which unit it is on (polymerases.py)
         "id": "listeners__rnap_data__active_rnap_unique_indexes",
         "initiations": "listeners__rnap_data__rna_init_event",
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
        "mass_parts": ["protein_mass", "rna_mass", "dna_mass", "small_molecule_mass"], "mass_total": "dry_mass",
        # its shape, for the Cell player: a rod of fixed width that grows by lengthening, as v2ecoli's own cell geometry
        # has it (cell_shape.py: a capsule, width 1.0 µm by default)
        "shape": {"kind": "rod", "width_um": 1.0},
        # the Cell player's "Slice" look: a slice through the middle of the cell, one ribosome thick, drawn to scale. Each
        # thing in it is its recorded count × the slice's share of the cell's volume. "cytoplasm": quantities drawn in
        # the cytoplasm, clear of the nucleoids; "on_dna": on the nucleoids' DNA, counted by a quantity ("key") or by
        # how many a chromosome layer above lists ("layer"), each at its recorded place where its layer lists them;
        # "nucleoids": one per this count; "forks": replisomes (markers, not to scale), at the forks' recorded places.
        # Sizes across: the E. coli 70S ribosome 21 nm (210 Å; BioNumbers BNID 102320), so the slice is 21 nm thick;
        # RNA polymerase holoenzyme about 100 × 100 × 160 Å (Darst, Kubalek & Kornberg 1989, Nature 340:730), drawn
        # 15 nm across; a bound transcription factor drawn at 5 nm, the size of a small protein, not measured for each
        "slice": {"thickness_nm": 21, "nucleoids": "chromosomes", "forks": "replisomes",
                  "cytoplasm": [{"key": "active_ribosomes", "look": "ribosome", "nm": 21}],
                  "on_dna": [{"key": "active_rnap", "layer": "rnap", "look": "polymerase", "nm": 15},
                             {"layer": "tf", "look": "factor", "nm": 5}]},
        # it records no constriction: the player draws the septum over the stretch from the end of replication (the
        # last rise in whole chromosomes) to division, and says so
        "septum_from": "chromosomes",
        # the cell envelope, for the Cell player: where a followed molecule's copies are drawn, by the compartment the
        # model puts it in (its species' tag; names.COMPARTMENTS). "outer" and "inner": on the outer and inner
        # membrane; "between": in the periplasm between them; "envelope": anywhere across it (a membrane the model
        # does not name); "outside": just outside the cell. A compartment not listed (the cytosol) is the inside.
        "envelope": [
            {"tag": "o", "at": "outer", "label": "outer membrane"},
            {"tag": "p", "at": "between", "label": "periplasm"},
            {"tag": "i", "at": "inner", "label": "inner membrane"},
            {"tag": "m", "at": "envelope", "label": "membrane (which one not said)"},
            {"tag": "l", "at": "outside", "label": "pilus"},
            {"tag": "j", "at": "outside", "label": "cell projection"},
            {"tag": "s", "at": "outside", "label": "flagellum"},
            {"tag": "e", "at": "outside", "label": "extracellular"}]}


#: what the Cell player's Process card can draw: each process, and its picture. "assembly": complexes formed from their
#: subunits, one picked at a time. "events": the listener column with how many times each reaction happened in each
#: tick, one number per reaction, in the order of the model's reactions of type "reactions" in its name index
#: (complexation: sim_data.process.complexation.ids_reactions, the order the process is configured with,
#: sim_data.get_complexation_config, and the order the name index reads them in). "writer": the process's name in the
#: run's own record, whose recorded changes the events × stoichiometry are checked against.
#: "binding": reversible reactions, one picked at a time, whose process records what it did to molecules and not how many
#: times each reaction happened (v2ecoli/processes/equilibrium.py: Δx = S·ν, the net fluxes ν not written). "rates": the
#: listener column with each product molecule's change ÷ the time step (its ``reaction_rates``), in the order of the
#: model facts' ids "rates_of"; read only for a run without its own record of the process's changes
#: "relay": a group passed along proteins, one system picked at a time ("systems": the model facts that list them, each
#: protein with its two forms). The process solves its reactions together and records only the change in each molecule
#: (v2ecoli/processes/two_component_system.py: the change between the start and the end of the time step), and a system's
#: three reactions leave two changes, so how often each happened cannot be known: the card shows each protein's net
#: change of form. "group": what is passed, and the words for having it, gaining it and losing it
#: "track": molecules that start on a transcription unit, move along it and leave at its end; one unit picked at a time.
#: "pieces": RNAs cut into the mature RNAs on them; one RNA picked at a time.
#: "rounds": rounds of replication, each from the origin to the terminus, with what starts one.
#: "template": molecules that start at a gene on an mRNA, read along it and leave with a finished protein; one protein
#: picked at a time.
PROCESSES = [{"key": "complexation", "label": "Complexation", "picture": "assembly", "reactions": "complexation",
              "writer": "ecoli-complexation", "events": "listeners__complexation_listener__complexation_events"},
             {"key": "equilibrium", "label": "Ligand binding", "picture": "binding", "reactions": "equilibrium",
              "writer": "ecoli-equilibrium", "rates": "listeners__equilibrium_listener__reaction_rates",
              "rates_of": "equilibrium product molecule"},
             {"key": "two_component", "label": "Two-component systems", "picture": "relay", "reactions": "two_component",
              "writer": "ecoli-two-component-system", "systems": "two_component",
              "group": {"name": "phosphate", "mark": "~P", "with": "phosphorylated", "without": "unphosphorylated",
                        "gained": "phosphorylated", "lost": "dephosphorylated"}},
             # every step all bound factors are released (ecoli-tf-unbinding), then each promoter is drawn anew: bound
             # with the chance active ÷ (active + inactive) copies (transcription_regulation.p_promoter_bound_tf; 1 for a
             # factor with no inactive form), while active copies last (tf_binding.py)
             {"key": "tf_binding", "label": "Transcription factor binding", "picture": "occupancy",
              "writer": "ecoli-tf-binding", "release": "ecoli-tf-unbinding", "factors": "tf_binding", "layer": "tf",
              "chance": "listeners__rna_synth_prob__p_promoter_bound",
              "sites": "listeners__rna_synth_prob__n_available_promoters",
              "bound": "listeners__rna_synth_prob__n_promoter_bound",
              "site_copies": "listeners__rna_synth_prob__promoter_copy_number"},
             # initiation and elongation together: a polymerase starts on a unit in the one (transcript_initiation.py) and
             # moves and leaves in the other (transcript_elongation.py), or is taken off by a fork
             # (chromosome_structure.py), all within the time step. Which unit each is on: polymerases.py
             {"key": "transcription", "label": "Transcription and RNA degradation", "picture": "track", "writer": "ecoli-transcript-elongation",
              "what": ["RNA polymerase", "RNA polymerases"], "layer": "rnap",
              # what each makes as it goes, as long as the way it has come from the unit's start: transcript_elongation.py
              # adds the same number of nucleotides to the transcript's length and to the polymerase's coordinate
              "makes": ["RNA", "RNAs"],
              # what then becomes of them: rna_degradation.py. An endoRNase cuts an mRNA, still being made or not, which can
              # then not be translated (can_translate False); the step after one is both cut and full length it is removed.
              # A free tRNA or rRNA is removed in the step it is cut
              "fate": "ecoli-rna-degradation_evolver",
              "free": "APORNAP-CPLX[c]",          # sim_data.molecule_ids.full_RNAP: the inactive ones, drawn from and given back to
              # the chance each unit that can stop early (tRNA attenuation) does: all 0 where the feature is off
              "stop_chance": "listeners__transcript_elongation_listener__attenuation_probability",
              # the whole cell's numbers, not recorded per unit. did_stall: polymerases that added fewer nucleotides than
              # their rate allows in the time step, because nucleotides ran short or because they came to the end of
              # their unit (polymerize.py: sequences_limited_elongation does not tell the two apart)
              "cell": [{"column": "listeners__rnap_data__did_initialize", "label": "started"},
                       {"column": "listeners__rnap_data__did_terminate", "label": "finished"},
                       {"column": "listeners__rnap_data__n_total_collisions", "label": "cut short by a fork"},
                       {"column": "listeners__rnap_data__actual_elongations", "label": "nucleotides added"},
                       {"column": "listeners__rnap_data__did_stall", "label": "did not go at full rate",
                        "about": "added fewer nucleotides than their rate allows: nucleotides ran short, or they came to "
                                 "the end of their unit (the model does not tell the two apart)"}]},
             # every finished tRNA and rRNA transcript there is is cut in the next time step (rna_maturation.py), as long as there is
             # at least one of each enzyme it needs: how many there are sets no pace
             {"key": "maturation", "label": "RNA maturation", "picture": "pieces", "writer": "ecoli-rna-maturation",
              "enzymes": "listeners__rna_maturation_listener__maturation_enzyme_counts", "enzymes_of": "RNA maturation enzyme",
              # the nucleotides trimmed off all the RNAs cut in the time step
              "trimmed": "listeners__rna_maturation_listener__total_degraded_ntps"},
             # initiation and elongation together: a ribosome starts on an mRNA in the one (polypeptide_initiation.py), and
             # moves and leaves with a finished protein in the other (polypeptide_elongation.py). One whose mRNA is gone (degraded,
             # or lost to a fork with the polymerase making it) is taken off by chromosome_structure.py
             {"key": "translation", "label": "Translation and protein degradation", "picture": "template", "writer": "ecoli-polypeptide-elongation_evolver",
              "what": ["ribosome", "ribosomes"],
              # what then becomes of them: each time step the copies of each protein that go are drawn at random (Poisson: its
              # rate x its free copies), at most those there are, and their amino acids are given back (protein_degradation.py,
              # which acts on the counts of free monomers; its TODO names complexes and proteases)
              "fate": {"writer": "ecoli-protein-degradation",
                       # the amino acids the ribosomes added in the time step, over the whole cell
                       "used": "listeners__ribosome_data__actual_elongations",
                       "notes": ["In the model only free proteins are degraded, not those in a complex (with other proteins, or with a "
                                 "small molecule such as ATP), at work in a ribosome or RNA polymerase, or bound to DNA.",
                                 "Translation and degradation are separate processes in the model. It has no proteases, so nothing "
                                 "limits how many are degraded at once."]},
              # all those lost with their mRNA in the time step, over the whole cell (chromosome_structure.py)
              "lost": "listeners__rnap_data__n_removed_ribosomes",
              # polypeptide_elongation.py takes each next amino acid from the protein's stored sequence and has no port to
              # the mRNAs; polypeptide_initiation.py does ask that the mRNA has reached the gene
              "notes": ["A ribosome starts only where the mRNA has reached the gene. After that, in the model, it follows its "
                        "protein's sequence and does not check how much of the mRNA has been made, so on an mRNA still being "
                        "made a few go past its end. In a real cell they would wait there."],
              "cell": [{"column": "listeners__ribosome_data__did_initialize", "label": "started"},
                       {"column": "listeners__ribosome_data__did_terminate", "label": "finished"},
                       {"column": "listeners__rnap_data__n_removed_ribosomes", "label": "lost with their mRNA"}]},
             # a round starts on every origin at once in the time step in which the cell's mass for each origin reaches the
             # critical mass (chromosome_replication.py). On the DnaA branches a run's settings can have each origin start on
             # its own instead: once its low-affinity boxes have all held DnaA-ATP for a time, and after a delay
             {"key": "replication", "label": "Chromosome replication", "picture": "rounds",
              "writer": "ecoli-chromosome-replication", "origins": "n_oric",
              "starts": [{"by": "sites", "where": {"V2ECOLI_SATURATION_TRIGGERED_INIT": ["1", "true", "True"]},
                          # the group's own at each origin, all of them; the settings' names, in seconds
                          "process": "dnaa_boxes", "pool": 2, "form": 1, "called": "low-affinity DnaA boxes",
                          "hold": "V2ECOLI_SATURATION_SUSTAINED_S", "delay": "V2ECOLI_INIT_ASSEMBLY_DELAY_S"},
                         # critical_mass_per_oriC is a share: the cell's mass ÷ its origins ÷ the critical mass, from the mass and
                         # the origins at the start of the time step
                         {"by": "share", "share": "listeners__replication_data__critical_mass_per_oriC",
                          "needed": "listeners__replication_data__critical_initiation_mass", "unit": "fg",
                          "what": "cell mass"}]},
             # DnaA on its boxes (steps/dnaa_box_binding.py), where a run's settings switch those steps on
             # (V2ECOLI_DNAA_WIRING, on the DnaA branches; main's step order leaves them out). Every step it works out how
             # many boxes of each group hold DnaA-ATP and DnaA-ADP, then draws which ones at random
             # (random_state.choice within the group; the low-affinity sites within each origin's own)
             {"key": "dnaa_boxes", "label": "DnaA box binding", "picture": "sites", "writer": "dnaa-box-binding",
              "what": "DnaA", "site": ["box", "boxes"],
              # what frees a bound copy besides: a fork passing its box (chromosome_structure.py)
              "releases": ["ecoli-chromosome-structure"],
              # DnaA-ATP is a transcription factor too, and a fork frees those on promoters as well: drawn onto promoters
              # by the one, and all that are still there released by the other at the next step
              "elsewhere": {"writer": "ecoli-tf-binding", "release": "ecoli-tf-unbinding"},
              # one entry per box at the end of each step (derivers/replication_data.py)
              "columns": {"coordinate": "listeners__replication_data__dnaa_box_coordinates",
                          "domain": "listeners__replication_data__dnaa_box_domain_index",
                          "pool": "listeners__replication_data__dnaa_box_pool_label",
                          "form": "listeners__replication_data__dnaa_box_bound_form"},
              "total": "listeners__replication_data__total_DnaA_boxes",
              # dnaa_box_binding.py: DNAA_ATP_ID, DNAA_ADP_ID and its bound-form numbers (0: empty)
              "forms": [{"value": 1, "species": "MONOMER0-160[c]", "label": "DnaA-ATP"},
                        {"value": 2, "species": "MONOMER0-4565[c]", "label": "DnaA-ADP"}],
              # initial_conditions.py's pool_label; "forms": those that bind it; "per_origin": counted at each origin
              "pools": [{"value": 0, "label": "chromosome, high affinity", "forms": [1, 2]},
                        {"value": 1, "label": "oriC, high affinity", "forms": [1, 2]},
                        {"value": 2, "label": "oriC, low affinity", "forms": [1], "per_origin": True},
                        {"value": 3, "label": "dnaA promoter, high affinity", "forms": [1, 2]}],
              "origins": "n_oric",              # the quantity above that rises when an origin is replicated
              "unbound": "No DnaA box is bound in this run: the model's box-binding steps were off, as they are on "
                         "v2ecoli's main branch, where replication starts at a critical cell mass per origin. (DnaA-ATP "
                         "still binds promoters as a transcription factor: see Transcription factor binding.)"}]

#: every copy of each protein, in every form: the listener that records it, one number per monomer in the model's own
#: order; and the parts its cross-check needs beside the bulk counts: each kind of active machinery, and each TF's
#: copies bound to promoters, in the order of the model's TFs, from any of these, the first that agrees with the totals
#: (viva_wholecell_explorer.totals). "count": a list of the TF at each bound promoter; "step": a column that runs before
#: #904 summed over the ticks, so a tick's number is its increase
TOTALS = {"column": "listeners__monomer_counts", "machinery": "listeners__unique_molecule_counts__{}",
          "bound": [["listeners__rna_synth_prob__bound_TF_indexes", "count"], ["listeners__rna_synth_prob__n_actual_bound", "step"]]}

#: the unit of a recorded column, as the process that writes it declares its type (``float[fg]``, ``float[mM]`` ...)
COLUMN_UNITS = {
    "listeners__replication_data__critical_initiation_mass": "fg",        # chromosome_replication.py
    "listeners__enzyme_kinetics__counts_to_molar": "mM",                  # metabolism.py
    "listeners__fba_results__coefficient": "g·s/L",                       # metabolism.py
    "listeners__ribosome_data__effective_elongation_rate": "aa/s",        # polypeptide_elongation.py
    "listeners__ribosome_data__process_elongation_rate": "aa/s",          # polypeptide_elongation.py
}

#: what moves a transcription factor's copies on and off promoters, neither making nor removing any: binding, unbinding,
#: and the chromosome step, which releases those on a promoter as it is replicated
PROMOTER_MOVES = {"label": "moves on and off promoters (net)",
                  "processes": ["ecoli-tf-binding", "ecoli-tf-unbinding", "ecoli-chromosome-structure"]}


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

#: the Metabolism page: maps the run's reaction fluxes are drawn on (each a file beside this module, in Escher's
#: format), the mapping from the model's reactions and metabolites to the maps' ids (made by ``escher_mapping``), and
#: the unit of the fluxes the run records (fba_results.reaction_fluxes: the FBA's concentration change per step over
#: the step, metabolism.py)
METABOLISM_MAP = {
    "maps": [{"file": "escher_maps/iJO1366.Central_metabolism.json", "title": "Central metabolism"},
             {"file": "escher_maps/iJO1366.Nucleotide_metabolism.json", "title": "Nucleotide metabolism"},
             {"file": "escher_maps/iJO1366.Nucleotide_and_histidine_biosynthesis.json",
              "title": "Nucleotide and histidine biosynthesis"},
             {"file": "escher_maps/iJO1366.Fatty_acid_biosynthesis__saturated_.json",
              "title": "Fatty acid biosynthesis (saturated)"},
             {"file": "escher_maps/iJO1366.Fatty_acid_beta-oxidation.json", "title": "Fatty acid beta-oxidation"}],
    "mapping": "escher_mapping.json",
    "flux_unit": "mmol/L/s",
    # what the Metabolism page calls them, and says of them on hover
    "label": "Escher maps",
    "about": "Maps of parts of metabolism drawn by Escher's authors, with the model's reactions matched onto them",
    "source": "Escher's maps of E. coli metabolism (escher.github.io, MIT licence), drawn for the BiGG model iJO1366",
    "cite": {"text": "King et al. (2015) Escher: a web application for building, sharing, and embedding data-rich "
                     "visualizations of biological pathways. PLoS Comput Biol 11(8): e1004321",
             "url": "https://doi.org/10.1371/journal.pcbi.1004321"},
    "matched": "each of the model's reactions matched to the map's by their metabolites (EcoCyc compounds linked to "
               "BiGG's; protons and water left out), escher_mapping.py",
}

#: the Metabolic network page: the model's own reaction network (its metabolism's reactions, model_facts), drawn whole.
#: ``cofactors``: compounds so many reactions share (in any compartment) that drawing them as nodes would tie the
#: whole network into one knot -- each reaction names them instead. ``pathways``: how its reactions can be grouped by
#: pathway, built on this machine from an EcoCyc release (ecocyc_pathways; BioCyc's licence: not shipped); without it
#: the page groups them by how they connect.
METABOLIC_NETWORK = {
    "cofactors": ["PROTON", "WATER", "ATP", "ADP", "AMP", "Pi", "PPI", "NAD", "NADH", "NADP", "NADPH", "FAD", "FADH2",
                  "CO-A", "CARBON-DIOXIDE", "AMMONIUM", "OXYGEN-MOLECULE", "S-ADENOSYLMETHIONINE",
                  "ADENOSYL-HOMO-CYS", "GTP", "GDP", "UTP", "UDP", "CTP", "CDP", "Hpr-Histidine",
                  "Hpr-pi-phospho-L-histidines"],
    "flux_unit": "mmol/L/s",
    # the page's categories, drawn as KEGG's global metabolic map draws its own (kegg.jp/pathway/map01100): each a
    # colour and a region (place: centre, top, top-right, right, bottom-right, bottom, bottom-left, left, top-left;
    # below: a strip under the rest); the pathway list gives each pathway one (ecocyc_pathways.CATEGORY)
    "categories": [
        {"name": "Carbohydrates and energy", "place": "centre", "colour": "#5b63d3"},
        {"name": "Cell envelope and glycans", "place": "top", "colour": "#4fa3e3"},
        {"name": "Nucleotides", "place": "top-right", "colour": "#e0525b"},
        {"name": "Cofactors and vitamins", "place": "right", "colour": "#e0679e"},
        {"name": "Amino acids", "place": "bottom-right", "colour": "#eb9a2a"},
        {"name": "Lipids", "place": "left", "colour": "#2fa39a"},
        {"name": "Terpenoids, aromatics and secondary metabolites", "place": "top-left", "colour": "#69b33f"},
        {"name": "Other metabolism", "place": "bottom-left", "colour": "#a07f5c"},
        {"name": "Transport", "place": "below", "colour": "#8a94a6"},
        {"name": "Not in a pathway", "place": "below", "colour": "#9aa0a8"},
    ],
    "pathways": {"file": "network_groups_v2ecoli.json", "source": "EcoCyc",
                 "make": "python -m viva_wholecell_explorer_builders.v2ecoli.ecocyc_pathways "
                         "--ecocyc-dir <EcoCyc release>/data --index-dir {index_dir}"},
}

# What "Record a run" can turn on besides the model's own output: each only changes what the recording keeps, never
# what the cell does (a feature that changes the cell is a different model: a study's variant). Each says what it adds
# to the Explorer and what it costs, and how the recorder turns it on: store paths to keep ("emit_paths") or the
# model's own '<process>.<key>' settings ("config", applied as v2ecoli's config_overrides). "media": the recording may
# grow the cell in one of the cache's saved media instead of its own. Sizes: on disk, measured from a 2-minute recording
# with every option on and scaled to a 42-minute generation (a recording without options: about 500 MB).
RECORD = {
    "options": [
        {"key": "per_molecule", "label": "each molecule on its own",
         "adds": "which RNA polymerase is making which transcript and where each ribosome is on it: the Cell player's "
                 "coloured polymerases, its \"show transcripts\" and the copies' family tree",
         "size": "about 250 MB more a generation",
         "emit_paths": PER_MOLECULE["emit_paths"]},
        {"key": "synth_prob_breakdown", "label": "initiation-probability breakdown",
         "adds": "what each unit's target synthesis probability is made of (basal, after transcription factors, its "
                 "share): the steps in a unit's \"From regulation to protein\"",
         "size": "about 110 MB more a generation",
         "config": {"ecoli-transcript-initiation.emit_synth_prob_breakdown": True}},
        {"key": "rna_degraded_per_rna", "label": "degraded RNAs, per RNA",
         "adds": "how many of each RNA are degraded each tick, not only per gene",
         "size": "under 1 MB more a generation (mostly zeros, which compress away)",
         "config": {"ecoli-rna-degradation.emit_per_rna_degradation_counts": True}},
        {"key": "tf_per_unit", "label": "bound transcription factors, per unit",
         "adds": "how many of each transcription factor are bound to each transcription unit (and per gene)",
         "size": "about 12 MB more a generation (mostly zeros, which compress away)",
         "config": {"ecoli-tf-binding.emit_n_bound_TF_per_TU": True}},
    ],
    # a shift: the cell as the cache made it, grown in another of the cache's saved media
    "media": True,
    # a cell of another of the model's conditions (sim_data.conditions: its medium and doubling time): recorded from a
    # cache built for that condition, from the same ParCa fit (no ParCa run; seconds), which the Explorer builds the
    # first time it is asked for, in the model's checkout. "cache": where (relative to the checkout); "build": the
    # command, run with the checkout's Python ({condition}, {media}, {cache} filled in)
    "conditions": {
        "cache": "out/cache_{condition}",
        "build": ["scripts/build_cache.py", "--media-condition", "{condition}", "--fixed-media", "{media}",
                  "--cache", "{cache}"],
    },
}

#: the model's own code: two runs whose commits differ only elsewhere ran the same model (viva_wholecell_explorer.versions)
CODE = ["v2ecoli", "uv.lock", ":(exclude)v2ecoli/workbench_viewers.py"]
