# Comparing variants

*Compare variants* (top bar) compares any number of variants, molecule by molecule: a panel of knockouts
against wild type, a dose series, several variants with several seeds each.

- **Replicates and variants.** A replicate is one independent simulation: a seed's lineage, or a single run. A variant is a
  set of replicates set up the same way. The seeds of each variant on this machine are offered ready-made; any lineage or run can be added by hand.
- **Contrasts.** Each variant against a reference, every pair, each variant against the one before it, or a linear
  trend over the variants in order. The methods name the reference. In *Compare with*, and when opened as a comparison
  from there, it is the run chosen in *Compare with*: increased means higher in the open run.
- **Molecules and cell properties.** Every molecule each replicate recorded is tested (proteins, complexes,
  metabolites, RNAs and other; a kind can be left out). A protein is tested by its total copies: the model's listener,
  cross-checked every time against the count of each form (free, in complexes, in active machinery, on promoters); one that
  disagrees takes the sum of its forms, and the methods name it. A complex is
  tested by its total copies too, the sum of its forms. Free copies can be tested on their own. Cell properties are tested beside them: the generation
  time, what the model's whole-cell declaration names (masses, volume, ppGpp …) and any single-number field
  its listeners record, each with its own t test (they are in different units), as a ratio or a difference.
- **The value compared.** One number per replicate per molecule: the mean over each generation, or the value at
  birth or at division; as a concentration (counts/µm³, when every replicate recorded the cell's volume) or per cell; over every complete generation (its division recorded) or a window of them. A generation that replicates share, the same simulation in two seeds, is left out. The methods say which version of the model
  each variant ran, and a comparison whose replicates ran different model code carries a warning. Every variant is measured the same way.
- **The test.** limma's method: a linear model on log2(value + 1) with variances moderated across molecules, so
  3-5 seeds per variant give a usable test, then Benjamini-Hochberg q over every molecule and contrast. With one
  replicate in every variant there is nothing to test against: fold changes only, said so. A molecule absent from one
  side is tested like the others and marked ◆, or shown untested (◇) when only one replicate has it; one below the
  minimum abundance (2 unless set) in every variant is not tested.
- **The result.** A methods line saying exactly what was done; for each contrast the numbers up and down and a
  volcano plot (an MA plot when nothing could be tested); heatmaps of the significant molecules, by contrast and per
  replicate, ranked by effect size or q and clustered; every molecule with each variant's mean, fold changes and q, and
  each replicate's value on request. It downloads as CSV with the methods line first.
- **Contributions to the difference.** For any molecule, what the difference between two variants is made of: the initial
  count's share and each process's (its net change, weighted as the counts are), which add up to it. Under a molecule's
  replicate values here, and near the top of its page with a run in *Compare with*. It needs recorded runs, which store
  every change by process; it says where a difference arose, not what made that process act differently. A process with ▸ opens the level below: for a
  protein or RNA, the steps that multiply to its change (gene copies, initiations, mRNA lifetime, translation, dilution), with
  the regulators upstream; for a complex, its subunits and whether one is used up; for a metabolite, its reactions and its
  target concentration.
  What only moves a transcription factor on and off promoters is one net row, which opens to its parts.
  Synthesis whose share changed more by how much each copy counts than by how many were made says "mostly less
  dilution" (each copy counts more) or "mostly more dilution", with the factor.
- **Largest contribution to the difference.** Over a whole comparison: the changed molecules of each kind, counted by what
  contributed most to each (the initial count or a process). A row filters the plots and the table to its molecules.
- **Saved comparisons.** A comparison can be saved under a name, in the workspace's `.explorer/comparisons/` as
  a small YAML file: the recipe, not the results. Opening it reads its runs again and says if one has gone.

- **On the lists and in the chat.** A saved comparison adds a log2 fold change and q column per contrast to the
  lists of proteins, complexes, metabolites, transcription factors and units (and a filter for the molecules
  called). The chat's `groups` tool reads a saved comparison, cited, so its numbers are checked like any other.
  Its `contributions` tool reads a molecule's Contributions to the difference, in a saved comparison or between two
  runs as Compare with compares them, and the steps behind one process. Under an answer, a button for each place
  cited opens it: Compare variants with the molecule selected, or the molecule's page with the two runs compared,
  the cited process's steps open.

Compare with and Multiseed run the same analysis on their two sides, with the same criteria, for molecules and for
every measurement: what differs from the compared run or seeds is marked on its list or Measurements page, and
*Open as a comparison* opens the two on Compare variants, where the same molecules are shown as different. The builder explains each setting as it is chosen.
