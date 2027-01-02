# Study 3, round 2, after #180 (a46d323): choices and mistakes of the reader

Written down as they came up. No limit is changed.

## The reading

- Control: ten of ten planted errors found, before any page was graded. No page was saved half-loaded by the test in ../again.py.
- D3 and D6 (spot check): the run and the lineage were put back in the copy, read once by the new version, and moved out again, as in the earlier readings.
- Spot check: nine of the ten pages are the same, line for line. N13 says the same at its gap ("no value recorded"), but it was saved while the panel of
  replication forks beside it was still loading. It was opened again and the whole page is the same. (In that second try the page moved under the pointer
  once that panel arrived, so the gap itself is quoted from the first.) Counted as not different, so the other places were not read again.
- The medium's name (C16, N19, N20) was looked at while fixing. It is the only text these runs record.

## On damaged copies: a true gap, with too much called missing (I11, I15; for Rashmi to decide)

- A metabolite whose id is missing from the run's list says so for its counts, which is right. Its FBA production and consumption say the same ("no total" for CA+2,
  "not recorded" for CAMP), although the reaction rates were recorded; the unaltered copy shows 576 and 131 molecules/s. No false value is shown.
  The second reading shows the same for both and did not note it.

## False alarms on the unaltered runs (not one of the ten limits)

- v2ecoli, two replayed runs and generations 7, 9 and 10: none. Every field and list column called missing is absent from the files, every "no total" has a copy in the run's
  list and names places that were not counted, the medium's name is as in the file, and no unit was found in the model's code for a field marked as having none.
- viva-mgen (mgen_s0), where the same message is wrong:
  1. "mean net flux not recorded in this run" (Reactions) and "FBA production and FBA consumption not recorded in this run" (Metabolites). The run has every reaction's flux:
     reaction_fluxes.npz, 351 reactions at 540 times, which the Metabolism page draws. In the lists this came with #180. A reaction's own page says "Reaction fluxes not
     recorded in this run" too, and did so before #180. The code that decides it looks only for v2ecoli's kind of output (server._rates_for, MetabolismFluxes.available).
  2. "promoter-bound copies not shown: worked out from the changes made by each process, which are not recorded in this run" (Transcription factors). The run does record those changes.
     What is missing is the process: viva-mgen has none that binds factors to promoters. Came with #180.

## A value the run does not hold, on an unaltered viva-mgen run

- The page of a transcription factor (MG_127_MONOMER) shows "promoter-bound copies (mean) 0.00, maximum bound 0". viva-mgen does not count bound copies. The code returns zeros when a run
  has no process that binds or releases factors (regulation.py, bound_per_tick). Not from #180. It was found beside the places, not at one of them, so the count of false values from a
  defect stays 0. It is the kind of fault this study looks for, and is reported with the result.
