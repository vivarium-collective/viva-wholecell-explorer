# Study 3, round 2, after #181 (3329657): choices and mistakes of the reader

Written down as they came up. No limit is changed.

## The reading

- Control: ten of ten planted errors found, before any place was graded.
- C5 and G4 are graded on the page they were graded on before (the metabolism map and the network). The plan lists them under "a reaction's page"; that page was read too, and says the same.
- I11, I15, I19 and I20 had to pass twice. All four say that the count is missing, and give the undamaged run's production and consumption.
- Spot check: all ten pages are the same, line for line.
- The code read was the branch of #181, whose files are identical to main at 3329657.
- new_numbers.py first compared no reaction at all: it picked rows by a type label the list words differently. It now picks them by id.

## Found beside the places (not one of the ten limits; for Rashmi to decide)

- Two real runs side by side (basal_s0 and mgen_s0), metabolites list: production and consumption are not set beside viva-mgen's, which is right, but the page does not say why.
  The reactions list does. The reason is only given when no column of the list can be paired; here the counts can.

## False alarms on the unaltered runs

- None on basal_s0, with_aa_s0, generation 7 and mgen_s0, on the three lists, a reaction's page and a transcription factor's page.
- "No process in this run binds transcription factors to promoters" (viva-mgen) is true: none of the 14 processes that changed counts does, and the model's code says that
  promoter occupancy is "collapsed to the fold-change law above driven by continuous TF activity" (viva_mgen/processes/rna.py).
- viva-mgen's 271 metabolites without a count are not in the run's list of molecules.
