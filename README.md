# viva-ecoli-explorer

Explore a whole-cell *E. coli* model and its runs: molecules, genes, transcription units,
regulation, processes, where each value comes from, and what a run recorded.

Each model is read **by its own code**. What the Explorer shows about a model comes from builders
that run inside the model's own checkout, with that checkout's Python, and write plain, versioned
data; the viewer itself imports no model code. One Explorer therefore reads runs from any branch,
and compares any two models or runs.

Model families: v2ecoli (builders in `viva_ecoli_explorer_builders/v2ecoli`).

History: this package was split out of `v2ecoli/browser` in
[vivarium-collective/v2ecoli](https://github.com/vivarium-collective/v2ecoli), with its history.
