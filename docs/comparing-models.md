# Comparing two models

Start the Explorer on one model with `--compare-with` another (or choose it under *Compare with*). The two can
be of one organism or of different ones, or two branches of the same model.

<img src="img/compare-front.png" width="920" alt="The Explorer's front page for the whole-cell model of E. coli K-12 MG1655 (v2ecoli), compared with the whole-cell model of M. genitalium G37 (viva-mgen), with a recorded run of each open. The top bar carries a badge for each model. Each card gives both models' numbers, v2ecoli's first: 3,552 and 273 metabolites (175 in both), 4,309 and 482 proteins and genes (266 in both), 1,157 and 201 complexes (66 in both), 3,277 and 525 transcription units (111 in both), 23 and 5 transcription factors, 7,983 and 552 reactions (139 in both), 46 and 31 processes (25 in both), 30,012 and 754 parameters, and both models' measurements. Unique molecules and media and conditions are marked v2ecoli only; the whole cell and the process map open the 42-minute recorded run.">

*One Explorer on two models: v2ecoli compared with viva-mgen. Each card gives both models' numbers and how many
items they have in common; what only one model has is marked as such.*

- **Badges.** The top bar carries a badge for each model: its name and organism.
- **Front page and lists.** Every card and list gives both models' numbers, and how many items the two have
  in common. In each list, items are matched one to one, and each match states what it rests on (for example,
  the same gene symbol). Pages only one model has are marked as such.
- **Molecule pages.** A molecule's page shows its counterpart in the other model, with both models' values row
  by row. With a recorded run of each model open, its count over time is drawn for both on one chart, aligned
  from birth to division (each model's own time on its own axis), and *Production and consumption by process* lists both models'
  processes.
- **Switching models.** Whole-model pages (the process map, the model pipeline, whole-cell quantities, media, measurements)
  have a switch to the other model's page. When both models have a recorded run, the other cards on a molecule
  page (the process order within a time step, when each process acted, regulation, reactions) switch between the two runs.

<img src="img/compare-molecule.png" width="920" alt="The page for phosphocarrier protein HPr (PTSH-MONOMER) of v2ecoli, with viva-mgen compared and a recorded run of each open. A box under the name gives its counterpart in viva-mgen: PtsH, MG_041_MONOMER, matched by the same gene symbol. Each row of the left column gives both models' values, v2ecoli's first: common name, model id, bulk id, gene (ptsH EG10788 and ptsH MG_041), 13.4k and 232 molecules in the initial state, and 3 and 2 reactions. The count over time draws both, aligned from birth to division, each on its own axis: in v2ecoli it rises from 13,383 to 22,288 over 42 minutes; in viva-mgen it rises from 232 to about 1,420 and falls back to about 1,070 over 9 hours. Production and consumption by process lists both models' processes: in v2ecoli polypeptide elongation (+15,454) and protein degradation (-6,549), in viva-mgen translation (+1,853) and protein decay (-1,017). The process order within a time step has a switch between the two models.">

*The same protein in both models: how the two were matched, both models' values row by row, and its count in
each model's recorded run, drawn together from birth to division.*
