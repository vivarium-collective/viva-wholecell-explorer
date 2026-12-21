# A molecule's page

Every molecule, gene, reaction and process has a page. For a molecule with a recorded run open, the page
follows it from its regulation to its reactions:

- **Production and consumption by process.** Every process that produced or consumed the molecule over the run, with the totals, and the
  order in which those processes act within each time step (*Process order within a time step*): which one runs first, and
  how many copies each adds or removes on average.

<img src="img/molecule-page-changes.png" width="920" alt="Production and consumption of dihydrofolate reductase by process in a recorded v2ecoli run: polypeptide elongation made 355 copies and protein degradation removed 33. Beside it, the process order within a time step: of the processes that run each time step, protein degradation acts first and polypeptide elongation later, removing 0.013 and adding 0.14 copies per time step on average.">

- **From regulation to protein.** The transcription factors and ppGpp that control each transcription unit the
  gene is on, then the transcription unit, the mRNA and the protein, each with its rates and the file each rate
  comes from, and what the run recorded for each. Below, the reactions the molecule takes part in, with how fast
  each ran in the run.

<img src="img/molecule-page-regulation.png" width="920" alt="Further down the same page: from regulation to protein. IHF activates the folA promoter, TyrR binds it with no fitted effect, and ppGpp raises its transcription; then the transcription unit, the mRNA and the protein, each with its rates, their sources, and the values this run recorded. Last, the reaction it catalyses, dihydrofolate to tetrahydrofolate, at a mean of 1,862 per second in this run.">
