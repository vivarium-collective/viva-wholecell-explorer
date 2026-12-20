# viva-wholecell-explorer

[![tests](https://github.com/vivarium-collective/viva-wholecell-explorer/actions/workflows/tests.yml/badge.svg)](https://github.com/vivarium-collective/viva-wholecell-explorer/actions/workflows/tests.yml)
[![release](https://img.shields.io/github/v/release/vivarium-collective/viva-wholecell-explorer)](https://github.com/vivarium-collective/viva-wholecell-explorer/releases)
[![license](https://img.shields.io/github/license/vivarium-collective/viva-wholecell-explorer)](LICENSE)

**The Whole-Cell Explorer: an interactive browser for whole-cell models built with
[Vivarium](https://github.com/vivarium-collective) and process-bigraph, and for their simulation output.**
One Explorer for every model: the model it reads is named on its badge, in the top bar (its logo, if its
builder declares one, its name, organism and build), and a model compared with it has a badge of its own.
Open the Explorer on a model's repository to
browse its molecular species, genes, regulation, reactions and processes, each traced to its source data.
Open a simulation to follow molecule counts over time, and the processes responsible for each change.

<img src="docs/img/molecule-page.png" width="920" alt="A molecule page in the Whole-Cell Explorer, for dihydrofolate reductase (folA) of the E. coli whole-cell model v2ecoli, with a recorded simulation of one generation (42 minutes, to division) open. The top bar names the model read on its badge. The left column gives the protein's identifiers, gene, initial count (398) and compartment. The main panel shows its count over the generation, rising in steps from 398 to 720; what changed it, with polypeptide elongation making 355 copies and protein degradation removing 33; and the order in which those two processes act within each time step.">

*An enzyme of the E. coli model over one recorded generation: its count, the processes that changed it, and
the order in which they act within a time step.*

The Explorer is meant to contain no model-specific code ([AGENTS.md](AGENTS.md), rule 1): each model is
connected through its **builders**. Names of models still in the viewer from before that rule are counted,
file by file, and may only go down (`tests/test_viewer_names_no_model.py`). Builders are
model-side modules, executed in the model's own environment, that export the model's contents as
versioned JSON views (see [Adding a model](docs/adding-a-model.md)). Builders currently exist for three models:
two of *E. coli*,
[v2ecoli](https://github.com/vivarium-collective/v2ecoli) and the Covert lab's
[vEcoli](https://github.com/CovertLab/vEcoli), and one of *Mycoplasma genitalium*,
[viva-mgen](https://github.com/vivarium-collective/viva-mgen).

<img src="docs/img/compare-front.png" width="920" alt="The Explorer's front page for the whole-cell model of E. coli K-12 MG1655 (v2ecoli), compared with the whole-cell model of M. genitalium G37 (viva-mgen), with a recorded run of each open. The top bar carries a badge for each model. Each card gives both models' numbers, v2ecoli's first: 3,552 and 273 metabolites (175 in both), 4,309 and 482 proteins and genes (266 in both), 1,157 and 201 complexes (66 in both), 3,277 and 525 transcription units (111 in both), 23 and 5 transcription factors, 7,983 and 552 reactions (139 in both), 46 and 31 processes (25 in both), 30,012 and 754 parameters, and both models' measurements. Unique molecules and media and conditions are marked v2ecoli only; the whole cell and the process map open the 42-minute recorded run.">

*One Explorer on two models: v2ecoli compared with viva-mgen. Each card gives both models' numbers and how many
items they have in common; what only one model has is marked as such.*

---

## Features

| | |
|---|---|
| **Search and inspect the model** | Search by common name, gene symbol or model identifier (for the *E. coli* models also EcoCyc identifiers and b-numbers). Each molecule page reports its initial count, the reactions it participates in, its regulators, and a link to the model's reference database (EcoCyc, for *E. coli*). |
| **Inspect the model's construction** | Tables of proteins, RNAs, complexes, metabolites, reactions, transcription units and transcription factors, with their parameters and the ParCa input file each parameter derives from. |
| **Inspect a simulation** | Whole-cell time courses over a generation; each molecule's count over time, with the processes that changed it; the process map (which processes exchange molecules at each time step); listener measurements; and lineages across generations and seeds. |
| **Attribute changes to processes** | A recorded simulation stores every change each process made to each molecule, so the processes that produced or consumed a molecule can be identified at each time step. |
| **Verify a simulation** | Data checks on every simulation. A replay re-executes one generation with the original command and compares the result with the original at each time step. |
| **Compare** | Two simulations, two seeds, a variant against its baseline, or two branches of the model; and two models side by side, of one organism or of different ones (Compare with: both models' numbers on the front page, and in each list the items both have, matched one to one, each match with what it rests on). |
| **Play a run** | The Cell player steps through a recorded run on one timeline: the chromosome as replication shapes it (forks, transcribing RNA polymerases, bound factors and collisions, where the model records them), the cell with its chromosome and contents, and every declared quantity with a cursor at that moment. Follow one protein to see its gene, transcription, mRNA, ribosomes and copies, time step by time step. |
| **Compare variants** | Any number of variants (knockouts, doses, conditions), each a set of seeds or runs, compared molecule by molecule with a moderated t test and false-discovery-rate control; volcano plots, a heatmap, every sample's value, and a methods line saying what was done. |
| **Query with a chat assistant** | A set of read-only tools for a chat assistant; every answer cites the data it was derived from. |

---

## Quick start

You need:
- the model: a checkout with its own `.venv`, or its package installed in the environment you run the
  Explorer from (as the workbench installs v2ecoli and viva-mgen);
- a model build ("cache"): ParCa's output, `out/cache` in v2ecoli and `out/kb` in vEcoli; for viva-mgen,
  its `datasets/` folder (an installed viva-mgen carries it in the package).

Install the Explorer into any Python 3.11+ environment. The model checkout's environment is fine,
since the viewer itself only needs `numpy`, `pyarrow` and `pyyaml`.

```bash
git clone https://github.com/vivarium-collective/viva-wholecell-explorer
uv pip install -e ./viva-wholecell-explorer
```

Start it on a model:

```bash
# v2ecoli
viva-wholecell-explorer --model-repo ~/code/v2ecoli --cache ~/code/v2ecoli/out/cache --open

# vEcoli
viva-wholecell-explorer --model-repo ~/code/vEcoli --cache ~/code/vEcoli/out/kb --open

# a model installed in this environment, compared with another
viva-wholecell-explorer --model-repo package:v2ecoli --cache out/cache --compare-with package:viva_mgen --open
```

It serves on http://127.0.0.1:8334. The first start builds the model's views, which takes a few
minutes; later starts reuse them until the model build or its code changes.

### Runs

- **Multigeneration simulations** written by a model are listed in the Run menu, from the repository's
  `out` folder or `--lineages-dir`.
- **Simulations from workbench studies** are listed with `--workspace <folder>`.
- **Record a run** (in the Run menu) executes the model for a set duration in its own environment and
  stores every change to every molecule; this is what allows a change in a count to be attributed to
  the processes responsible. Recordings are stored in `--runs-dir`.
- **Replay** (on a generation of a simulation) re-executes that generation under the original
  conditions: the same code environment, settings, initial state and random seed. The result is
  compared with the original at each time step and reported as identical, or with the first time step
  at which it diverges.

### Options

| Option | Default | |
|---|---|---|
| `--model-repo` | the checkout the cache lies in, else the current folder's | the model: its checkout, or `package:<name>` for one installed in this environment (`package:<name>@<python>` for another environment's); also `VIVA_WHOLECELL_EXPLORER_MODEL_REPO` |
| `--cache` | `out/cache` | the model build to read |
| `--port`, `--host` | `8334`, `127.0.0.1` | where to serve |
| `--open` | off | open a browser tab |
| `--lineages-dir` | `out` | folders of multigeneration runs for the Run menu (repeatable) |
| `--workspace` | the model checkout | workspaces whose study runs to list (repeatable) |
| `--runs-dir` | `out/browser/runs` | where recordings and replays are kept |
| `--run` | | an extra recorded run folder (repeatable) |
| `--index-dir` | `out/browser` | where the built views are kept |
| `--compare-with` | | another model to compare with: its checkout -- any model, or another branch of this one -- or `package:<name>[@<python>]`, and, optionally, its build (default: where the model keeps it; repeatable) |

## A molecule's page

Every molecule, gene, reaction and process has a page. For a molecule with a recorded run open, the page
follows it from its regulation to its reactions:

- **Production and consumption by process.** Every process that produced or consumed the molecule over the run, with the totals, and the
  order in which those processes act within each time step (*Process order within a time step*): which one runs first, and
  how many copies each adds or removes on average.

<img src="docs/img/molecule-page-changes.png" width="920" alt="What changed dihydrofolate reductase in a recorded v2ecoli run: polypeptide elongation made 355 copies and protein degradation removed 33. Beside it, the process order within a time step: of the processes that run each time step, protein degradation acts first and polypeptide elongation later, removing 0.013 and adding 0.14 copies per time step on average.">

- **From regulation to protein.** The transcription factors and ppGpp that control each transcription unit the
  gene is on, then the transcription unit, the mRNA and the protein, each with its rates and the file each rate
  comes from, and what the run recorded for each. Below, the reactions the molecule takes part in, with how fast
  each ran in the run.

<img src="docs/img/molecule-page-regulation.png" width="920" alt="Further down the same page: from regulation to protein. IHF activates the folA promoter, TyrR binds it with no fitted effect, and ppGpp raises its transcription; then the transcription unit, the mRNA and the protein, each with its rates, their sources, and the values this run recorded. Last, the reaction it catalyses, dihydrofolate to tetrahydrofolate, at a mean of 1,862 per second in this run.">

## Comparing two models

Start the Explorer on one model with `--compare-with` another (or choose it under *Compare with*). The two can
be of one organism or of different ones, or two branches of the same model.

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

<img src="docs/img/compare-molecule.png" width="920" alt="The page for phosphocarrier protein HPr (PTSH-MONOMER) of v2ecoli, with viva-mgen compared and a recorded run of each open. A box under the name gives its counterpart in viva-mgen: PtsH, MG_041_MONOMER, matched by the same gene symbol. Each row of the left column gives both models' values, v2ecoli's first: common name, model id, bulk id, gene (ptsH EG10788 and ptsH MG_041), 13.4k and 232 molecules in the initial state, and 3 and 2 reactions. The count over time draws both, aligned from birth to division, each on its own axis: in v2ecoli it rises from 13,383 to 22,288 over 42 minutes; in viva-mgen it rises to about 1,250 and falls back over 9 hours 41 minutes. What changed it lists both models' processes: in v2ecoli polypeptide elongation (+15,454) and protein degradation (-6,549), in viva-mgen translation (+1,791) and protein decay (-1,068). The process order within a time step has a switch between the two models.">

*The same protein in both models: how the two were matched, both models' values row by row, and its count in
each model's recorded run, drawn together from birth to division.*

## Comparing variants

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
  Synthesis whose share changed more by the cell's volume than by the copies made says "mostly dilution".
- **Largest contribution to the difference.** Over a whole comparison: the changed molecules of each kind, counted by what
  contributed most to each (the initial count or a process). A row filters the plots and the table to its molecules.
- **Saved comparisons.** A comparison can be saved under a name, in the workspace's `.explorer/comparisons/` as
  a small YAML file: the recipe, not the results. Opening it reads its runs again and says if one has gone.

- **On the lists and in the chat.** A saved comparison adds a log2 fold change and q column per contrast to the
  lists of proteins, complexes, metabolites, transcription factors and units (and a filter for the molecules
  called). The chat's `groups` tool reads a saved comparison, cited, so its numbers are checked like any other.

Compare with and Multiseed run the same analysis on their two sides, with the same criteria, for molecules and for
every measurement: what differs from the compared run or seeds is marked on its list or Measurements page, and
*Open as a comparison* opens the two on Compare variants, where the same molecules are shown as different. The builder explains each setting as it is chosen.

## Using the Explorer in a workspace

The Explorer is not part of every workbench workspace. A workspace has it when the Explorer is installed
in the workspace's environment (`pip install git+https://github.com/vivarium-collective/viva-wholecell-explorer`)
and the workspace says which models it reads. It reads whole-cell models the builders know (v2ecoli,
vEcoli, viva-mgen); for any other, see [Adding a model](docs/adding-a-model.md).

**A model's own workspace** (its checkout, such as v2ecoli's): nothing to configure. The Explorer opens
the workspace's model, with its build where the model keeps it.

**A workspace that installs models** (from the workbench's catalog, or as dependencies): name them in
`workspace.yaml`. The first one opens; the others are offered under *Compare with*, where every card
switches between them.

```yaml
ui:
  explorer:
    models:
      - package: v2ecoli          # installed in this workspace's environment
        build: out/cache          # its model build (relative to the workspace)
      - package: viva_mgen        # its build ships inside the package: no build needed
      - checkout: ../vEcoli       # a model in its own checkout and environment
        build: ../vEcoli/out/kb
```

- `package:` is a model installed in the workspace's own environment: its builders and recordings run with
  that environment's Python. `checkout:` is a model in its own checkout, run with that checkout's `.venv`
  (for a model whose dependencies cannot be installed alongside the others).
- Each run is read by its own model's code: the model whose build it ran with, by content, so a copy of
  the build that a run keeps beside its output counts as that model's.
- A workspace that names no model, and is not a model's checkout, gets no Explorer: no model is assumed.

**The Explorer's card in the workbench.** The workbench lists the viewers of the workspace's own package
(its `workbench_viewers` module). A model's package hands the card on when the Explorer is installed
(v2ecoli does). A workspace with no model package of its own adds one line to its package's
`workbench_viewers.py`:

```python
from viva_wholecell_explorer.workbench_viewers import get_viewers   # noqa: F401
```

**vEcoli through v2ecoli's `vecoli` composite.** That composite runs upstream vEcoli inside one
process-bigraph node, and its runs keep only the observables a study asks for. For them the Explorer shows
the model and those recorded columns; per-process changes to each molecule are not recorded there.

## Integration with the workbench and chat assistants

- **Workbench:** see [Using the Explorer in a workspace](#using-the-explorer-in-a-workspace). The Explorer
  opens as a viewer alongside a simulation.
- **Chat assistants:** the read-only tools are served over MCP at `/mcp`. An assistant can look up
  molecules, summarise and plot a simulation's recorded variables, and run its data checks. Every
  answer is cited, and the values in an answer can be verified against the cited data.
- **Chat without the workbench:** the Explorer's Chat panel answers on its own with an AI already on your
  computer, nothing to install and no key to enter: [Claude Code](https://claude.com/claude-code) with your own
  login, or a local model in [Ollama](https://ollama.com) or LM Studio (one that can use tools). It finds them
  when the panel opens; pick one there. The AI gets only the Explorer's read-only tools (Claude Code's own
  tools, settings, hooks and plugins are left off), and every number in an answer is checked against what it
  cites. Only the Explorer's own page on your computer can start a chat. Inside the workbench, the panel uses
  the workbench's chat instead.

## Adding a model

Each model is connected through its builders, run in the model's own environment; the Explorer itself contains
no model code. How the Explorer reads a model, and how to connect a new one: [docs/adding-a-model.md](docs/adding-a-model.md).

## Development

Code layout, tests, CI and the checks to run before a pull request: [CONTRIBUTING.md](CONTRIBUTING.md). Rules for
any change, by a person or an agent: [AGENTS.md](AGENTS.md).

## Licence and history

Apache 2.0. Split out of `v2ecoli/browser` in
[vivarium-collective/v2ecoli](https://github.com/vivarium-collective/v2ecoli), with its history.

The Metabolism page draws on Escher's maps of *E. coli* metabolism, shipped in
`src/viva_wholecell_explorer_builders/v2ecoli/escher_maps/` under their own MIT licence (© The Regents of the
University of California; see the `LICENSE` file there), from [escher/escher.github.io](https://github.com/escher/escher.github.io).
Escher: King ZA, Dräger A, Ebrahim A, Sonnenschein N, Lewis NE, Palsson BO (2015). Escher: a web application for
building, sharing, and embedding data-rich visualizations of biological pathways. *PLoS Comput Biol* 11(8): e1004321.
[doi:10.1371/journal.pcbi.1004321](https://doi.org/10.1371/journal.pcbi.1004321)

The Metabolism page's map of all reactions follows the way KEGG's global map of metabolic pathways is drawn
([map01100](https://www.kegg.jp/pathway/map01100)): reactions as lines between metabolites, and each class of
metabolism in its own colour and region. The drawing is the Explorer's own, made from the model's network; no KEGG
map or data is included. KEGG: Kanehisa M, Goto S (2000). KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic
Acids Res* 28(1): 27–30. [doi:10.1093/nar/28.1.27](https://doi.org/10.1093/nar/28.1.27)

Each section of that map, and each section opened on its own, is laid out by the method of Karp and Paley and of
Becker and Rojas: a loop of reactions drawn as a circle, the rest in layers (`network_map.py`). Karp PD, Paley SM
(1994). Automated drawing of metabolic pathways. *Proceedings of the Third International Conference on
Bioinformatics and Genome Research*. Becker MY, Rojas I (2001). A graph layout algorithm for drawing metabolic
pathways. *Bioinformatics* 17(5): 461–467. Its lines and metabolites are drawn the way Escher draws them (above).
