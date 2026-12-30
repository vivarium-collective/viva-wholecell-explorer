# viva-wholecell-explorer

[![tests](https://github.com/vivarium-collective/viva-wholecell-explorer/actions/workflows/tests.yml/badge.svg)](https://github.com/vivarium-collective/viva-wholecell-explorer/actions/workflows/tests.yml)
[![release](https://img.shields.io/github/v/release/vivarium-collective/viva-wholecell-explorer)](https://github.com/vivarium-collective/viva-wholecell-explorer/releases)
[![read-only workbench](https://img.shields.io/badge/read--only_workbench-live-2ea44f)](https://vivaworkbench.org/app/?data=https%3A%2F%2Fvivarium-collective.github.io%2Fviva-wholecell-explorer%2Fworkbench)
[![license](https://img.shields.io/github/license/vivarium-collective/viva-wholecell-explorer)](LICENSE)

**The Whole-Cell Explorer: an interactive browser for whole-cell models built with
[Vivarium](https://github.com/vivarium-collective) and process-bigraph, and for their simulation output.**

Open it on a model to browse its molecules, genes, regulation, reactions, processes and parameters, each traced to its
source data. Open a simulation to follow every molecule's count over time and the processes behind each change, and
compare runs, variants or whole models.

<img src="docs/img/molecule-page.png" width="920" alt="A molecule page in the Whole-Cell Explorer, for dihydrofolate reductase (folA) of the E. coli whole-cell model v2ecoli, with a recorded simulation of one generation (42 minutes, to division) open. The top bar names the model read on its badge. The left column gives the protein's identifiers, gene, initial count (398) and compartment. The main panel shows its count over the generation, rising in steps from 398 to 720; its production and consumption by process, with polypeptide elongation making 355 copies and protein degradation removing 33; and the order in which those two processes act within each time step.">

*An enzyme of the E. coli model over one recorded generation: its count, the processes that changed it, and
the order in which they act within a time step.*

It reads [v2ecoli](https://github.com/vivarium-collective/v2ecoli), the Covert lab's
[vEcoli](https://github.com/CovertLab/vEcoli) and [viva-mgen](https://github.com/vivarium-collective/viva-mgen)
(*M. genitalium*). The viewer holds no model-specific code: each model is connected through its **builders**
([Adding a model](docs/adding-a-model.md)).

## Features

| | |
|---|---|
| **Browse the model** | Search by name, gene or identifier. Every molecule, gene, reaction, process and parameter has a page, with its values and the file each comes from. [A molecule's page](docs/molecule-page.md) |
| **Inspect a simulation** | Each molecule's count over time and the processes that changed it; whole-cell time courses; the process map; lineages across generations and seeds. |
| **Play a run** | The Cell player steps through a run: the chromosome as it replicates, the cell and its contents (as a slice through it, to scale, where the model declares one), a protein, complex or RNA followed from gene to copies, and a process drawn on its own (a complex assembled from its subunits, a ligand binding its protein, a sensor passing its phosphate to its regulator, a transcription factor binding its promoters, a protein filling its binding sites along the chromosome, or RNA polymerases transcribing a unit and what becomes of the RNAs they make). |
| **See the genome** | Every gene at its position on the chromosome, as a ring or in rows, with a close-up of its transcription units and the transcription factors acting on them. Search it for a gene, a unit, a factor or a position. With a run open, colour the genes by mRNA abundance, or by its difference from a second run. |
| **Metabolism** | A run's reaction fluxes on the network of all reactions and, where the model has them, on Escher maps. |
| **Compare variants** | Any number of variants, each a set of replicates, tested molecule by molecule with false-discovery-rate control; volcano plots, heatmaps, methods. [Comparing variants](docs/comparing-variants.md) |
| **Find where a difference comes from** | A molecule's difference between two variants split by process, then by the steps behind each process. |
| **Compare two models** | Two models or two branches side by side, their items matched one to one. [Comparing two models](docs/comparing-models.md) |
| **Verify a simulation** | Data checks on every run; a replay re-executes a generation and compares it with the original at each time step. |
| **Ask** | A chat assistant with read-only tools; every answer cites the data it came from. |

## Quick start

You need the model (a checkout with its own `.venv`, or its package installed) and a model build: `out/cache` in
v2ecoli, `out/kb` in vEcoli, `datasets/` in viva-mgen.

```bash
git clone https://github.com/vivarium-collective/viva-wholecell-explorer
uv pip install -e ./viva-wholecell-explorer

viva-wholecell-explorer --model-repo ~/code/v2ecoli --cache ~/code/v2ecoli/out/cache --open
```

It serves on http://127.0.0.1:8334. The first start builds the model's views, which takes a few minutes.
To compare with another model, add `--compare-with <checkout or package:name>`.

Runs appear in the Run menu: a model's multigeneration simulations, a workspace's study runs, and runs recorded from
the Explorer itself (**Record a run**), which store every change each process made to every molecule.
[Runs and every option](docs/running.md), or `viva-wholecell-explorer --help`.

## Using the Explorer in a workspace

A model's own workspace needs nothing configured. A workspace that installs models names them under
`ui.explorer.models` in `workspace.yaml`. The Explorer opens as a viewer in the workbench, and serves its read-only
tools to chat assistants over MCP. [Workspaces, the workbench and chat](docs/workspace.md)

## Development

Code layout, tests and the checks to run before a pull request: [CONTRIBUTING.md](CONTRIBUTING.md). Rules for any
change, by a person or an agent: [AGENTS.md](AGENTS.md).

## Validation

Nine studies will check whether the Explorer shows a model and its simulations for what they are. Their designs and pass
limits are public; the results are added as the studies run.
Browse them in the
[read-only workbench](https://vivaworkbench.org/app/?data=https%3A%2F%2Fvivarium-collective.github.io%2Fviva-wholecell-explorer%2Fworkbench),
with nothing to install, or start from the [list of studies](https://vivarium-collective.github.io/viva-wholecell-explorer/).

## Licence and credits

Apache 2.0. Split out of `v2ecoli/browser` in
[vivarium-collective/v2ecoli](https://github.com/vivarium-collective/v2ecoli), with its history.

The Metabolism page ships Escher's maps of *E. coli* metabolism under their own MIT licence, and its network follows
the way KEGG's global map is drawn (no KEGG map or data is included). Citations: [docs/credits.md](docs/credits.md).
