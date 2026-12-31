"""The whole cell over a run, as viva-mgen records it: the panels the Explorer's whole-cell page draws.

Plain data, read by the Explorer itself (no model code is imported). Each quantity is one of the scalar
columns the recorder keeps (``measurement_columns``: a store group's numbers, ``listeners__<group>__<field>``),
with its meaning and units as viva-mgen's processes describe their outputs:

- ``physiology.mass``: current total dry mass (fg), MassGrowthReproductionProcess;
- ``physiology.emergent_mass``: RNA + protein + DNA counts times molecular weights (fg), the same process;
- ``physiology.metabolite_mass``: the free-metabolite pools (fg), which viva-mgen keeps as a diagnostic, not
  part of dry mass (its pool sizes are placeholders of the allocation, not calibrated amounts);
- ``physiology.volume``: cell volume (fL);
- ``physiology.growth_fraction``: growth relative to the unperturbed cell (1 = wild type), metabolism;
- ``genome.replicated_fraction`` (0 → 1) and ``genome.chromosome_copy`` (1 → 2 on completion), replication;
- ``genome.segregated_fraction``: how far the two copies have moved apart (0 → 1, after replication), chromosome;
- ``division.contraction_progress`` (0 → 1) and ``division.septum_diameter`` (nm), cytokinesis;
- ``ribosome.ribosome_30S`` / ``ribosome_50S`` and ``transcriptome.rna_pol``: subunit and polymerase counts.

``key`` names a quantity for the page's facts beside the charts; ``dry_mass`` and ``volume`` mean what
they mean for any model (the page then gives dry mass start to end, doubling time, volume start to end).
"""

PANELS = [
    {"title": "Dry mass", "unit": "fg", "opts": {"zero": True}, "series": [
        {"key": "dry_mass", "label": "dry mass", "column": "listeners__physiology__mass"},
        {"key": "emergent_mass", "label": "RNA + protein + DNA, counted from the molecules",
         "column": "listeners__physiology__emergent_mass"}]},
    {"title": "Free-metabolite pools (a diagnostic, not part of dry mass)", "unit": "fg", "opts": {"zero": True},
     "series": [{"key": "metabolite_mass", "label": "free metabolites",
                 "column": "listeners__physiology__metabolite_mass"}]},
    {"title": "Volume", "unit": "fL", "series": [
        {"key": "volume", "label": "volume", "column": "listeners__physiology__volume"}]},
    {"title": "Growth (relative to the unperturbed cell)", "unit": "", "series": [
        {"key": "growth_fraction", "label": "growth fraction", "column": "listeners__physiology__growth_fraction"}]},
    {"title": "Chromosome replication", "unit": "", "opts": {"zero": True}, "series": [
        {"key": "replicated_fraction", "label": "fraction copied", "column": "listeners__genome__replicated_fraction"},
        {"key": "chromosome_copy", "label": "chromosome copies", "column": "listeners__genome__chromosome_copy"},
        {"key": "segregated_fraction", "label": "fraction segregated", "column": "listeners__genome__segregated_fraction"}]},
    {"title": "Division", "unit": "", "opts": {"zero": True}, "series": [
        {"key": "contraction_progress", "label": "contraction (fraction of the width pinched)",
         "column": "listeners__division__contraction_progress"},
        {"key": "septum_diameter", "label": "septum diameter (nm)", "column": "listeners__division__septum_diameter"}]},
    {"title": "Ribosomal subunits", "unit": "", "opts": {"int": True}, "series": [
        {"key": "ribosome_30S", "label": "30S", "column": "listeners__ribosome__ribosome_30S"},
        {"key": "ribosome_50S", "label": "50S", "column": "listeners__ribosome__ribosome_50S"}]},
    {"title": "RNA polymerases", "unit": "", "opts": {"int": True}, "series": [
        {"key": "rna_pol", "label": "available RNA polymerases", "column": "listeners__transcriptome__rna_pol"}]},
]

EXTRA = []

#: the store groups these come from, named on the page
SOURCES = ["physiology", "genome", "division", "ribosome", "transcriptome"]

#: the chromosome at each tick, for the Cell player: viva-mgen records how much of it has been copied (a
#: fraction), not where the forks are, so the player draws that fraction, not fork positions
#: and how far its two copies have segregated, which the Cell player moves them apart by
CHROMOSOME = {"copied_fraction": "replicated_fraction", "segregated_fraction": "segregated_fraction",
              "origin": "oriC", "terminus": "terminus"}

#: what the Cell player's readouts show, by the keys above: the cell's size, how far division has gone and its
#: machinery. No parts of its dry mass: viva-mgen computes dry mass by component each step but its store
#: keeps none of it (the store starts empty and keeps only keys it already has), and the free-metabolite
#: pools are not part of dry mass
CELL = {"volume": "volume", "division": "contraction_progress", "machinery": ["ribosome_30S", "ribosome_50S", "rna_pol", "chromosome_copy"],
        "mass_parts": [], "mass_total": "dry_mass"}

#: the unit of a recorded column, as the process that writes it describes its output
COLUMN_UNITS = {
    "listeners__physiology__mass": "fg",                  # processes/mass.py
    "listeners__physiology__emergent_mass": "fg",         # processes/mass.py
    "listeners__physiology__metabolite_mass": "fg",       # processes/mass.py
    "listeners__physiology__volume": "fL",                # processes/mass.py
    "listeners__division__septum_diameter": "nm",         # processes/cytokinesis.py
}

#: the model's own code: two runs whose commits differ only elsewhere ran the same model (viva_wholecell_explorer.versions)
CODE = ["viva_mgen", "uv.lock"]
