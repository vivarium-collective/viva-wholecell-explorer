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

<img src="docs/img/molecule-page.png" width="920" alt="A molecule page in the Whole-Cell Explorer, for the protein PTS system HPr (ptsH, MG_041) of the M. genitalium whole-cell model, with a recorded simulation of one full cell cycle open. The top bar names the model read, viva-mgen, on its badge. The left column gives the protein's identifiers, gene, initial count (232) and compartment. The main panel shows its count over the cycle, rising from 232 to about 1,250 and ending at 955; a table of what changed it, with translation making 1,791 copies and protein decay removing 1,068; and a bar chart of when, giving each process's net change in every 10-minute window.">

*A protein of the M. genitalium model over one recorded cell cycle: its count, the processes that changed it,
and when each acted.*

The Explorer is meant to contain no model-specific code ([AGENTS.md](AGENTS.md), rule 1): each model is
connected through its **builders**. Names of models still in the viewer from before that rule are counted,
file by file, and may only go down (`tests/test_viewer_names_no_model.py`). Builders are
model-side modules, executed in the model's own environment, that export the model's contents as
versioned JSON views (see [Adding a model](#adding-a-model)). Builders currently exist for three models:
two of *E. coli*,
[v2ecoli](https://github.com/vivarium-collective/v2ecoli) and the Covert lab's
[vEcoli](https://github.com/CovertLab/vEcoli), and one of *Mycoplasma genitalium*,
[viva-mgen](https://github.com/vivarium-collective/viva-mgen).

<img src="docs/img/compare-front.png" width="920" alt="The Explorer's front page for the whole-cell model of E. coli K-12 MG1655 (v2ecoli), compared with the whole-cell model of M. genitalium G37 (viva-mgen). The top bar carries a badge for each model. Each card gives both models' numbers, v2ecoli's first: 3,552 and 273 metabolites (175 in both), 4,309 and 482 proteins and genes (266 in both), 1,157 and 201 complexes (66 in both), 3,277 and 525 transcription units (111 in both), 23 and 5 transcription factors (0 in both), 7,983 and 552 reactions (139 in both), 46 and 31 processes (25 in both), 30,012 and 754 parameters, and both models' measurements. Unique molecules and media and conditions are marked v2ecoli only.">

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
| **Query with a chat assistant** | A set of read-only tools for a chat assistant; every answer cites the data it was derived from. |

## Comparing two models

Start the Explorer on one model with `--compare-with` another (or choose it under *Compare with*). The two can
be of one organism or of different ones, or two branches of the same model.

- **Badges.** The top bar carries a badge for each model: its name and organism.
- **Front page and lists.** Every card and list gives both models' numbers, and how many items the two have
  in common. In each list, items are matched one to one, and each match states what it rests on (for example,
  the same gene symbol). Pages only one model has are marked as such.
- **Molecule pages.** A molecule's page shows its counterpart in the other model, with both models' values row
  by row.
- **Switching models.** Whole-model pages (the process map, the pipeline, the whole cell, media, measurements)
  have a switch to the other model's page. When both models have a recorded run, each card on a molecule page
  switches between the two runs.

<img src="docs/img/compare-molecule.png" width="920" alt="The page for the protein phosphocarrier protein HPr (PTSH-MONOMER) of v2ecoli, with viva-mgen compared. A box under the name gives its counterpart in viva-mgen: PtsH, MG_041_MONOMER, matched by the same gene symbol. Each row of the left column gives both models' values, v2ecoli's first: common name, model id, bulk id, gene (ptsH EG10788 and ptsH MG_041), 13.4k and 232 molecules in the initial state, and 3 and 2 reactions. The main panel shows v2ecoli's regulation of the protein: CRP-cyclic-AMP activates the transcription unit ptsHI-crr, then the ptsH mRNA and the protein, with their rates and sources, and the reactions it takes part in.">

*The same protein in both models: its counterpart in viva-mgen, how the two were matched, and both models'
values row by row.*

---

## Architecture

<img src="docs/img/how-it-works.png" width="920" alt="How the Explorer reads a model. On the model's side, run in the model's own environment: the model repository (v2ecoli, vEcoli, viva-mgen) holds the model build and the simulation. Builders, one per view and per model, export the build as versioned JSON views: name_index (molecules, reactions), process_catalog (processes and their wiring), regulation (genes, RNAs, transcription factors), model_facts (the model's lists) and model_identity (organism, database), keyed by the build and the builders' code. A recorder hooks every process's update during a simulation and writes a recording: every change each process made to each molecule, and the cell's measurements, checked against the cell at every step. On the Explorer's side, with no model code: viva-wholecell-explorer, a local web server and page, reads the views and recordings and serves searchable molecule, gene, reaction and process pages, lists of the model's contents, a molecule's count over a run with the processes that changed it, the process map, measurements, lineages and comparisons, offering only what the model supports. It is read by a browser, the vivarium-workbench, or a chat assistant. A conformance check confirms that the views, a recording and the Explorer's pages agree, for every model.">

The viewer never imports model code. Everything it knows about a model comes from **views**:
versioned JSON written by the builders, which run inside the model's repository with its own Python.
Each view is keyed by the model build, the model's code, the builders and the simulation's settings.
A simulation produced on any branch is therefore displayed with that branch's own processes and
settings, and a single Explorer can compare simulations from different branches.

| Model | Recognised by | Supported |
|---|---|---|
| **v2ecoli** | a v2ecoli checkout | model pages, process catalog, runs (full history and distilled), recording, replays |
| **vEcoli** | a vEcoli checkout | the same: replays use the run's own Nextflow command, through vEcoli's runner |
| **viva-mgen** | a viva-mgen checkout; its model build is its `datasets/` folder | model pages: molecules, genes and their RNAs and proteins, complexes, reactions, transcription factors, processes; recording (a whole cell cycle, in minutes), molecule counts over time with the processes that changed them, the process map, plots and measurements, the whole-cell page, the model pipeline. Not yet: replays, media |

## Adding a model

A model is added as a **family**: the package that marks a checkout of it (in
`viva_wholecell_explorer/checkout.py`), and its builders in `viva_wholecell_explorer_builders/<family>/`.
Each builder writes one view, run with the model's own Python:

| View | What it gives the Explorer |
|---|---|
| `name_index` | every molecule and reaction: names, kinds, compartments, starting counts, what catalyses what |
| `process_catalog` | every process: its class, the stores its ports are wired to, its settings and source |
| `regulation` | genes, their RNAs and proteins, transcription factors, complexes |
| `model_facts` | the model's lists (amino acids, NTPs, exchanges ...) that pages group things by |

Three more (`parca_sources`, `cache_check`, `workflow_branch`) describe a ParCa model build and the code
it was made from.

A family may also declare its whole-cell page in `whole_cell.py` (plain data, no model code): the panels,
each quantity's recorded column, label and unit, with where in the model each meaning comes from.

A family also gives a `model_identity` view: its organism (in the model's own words), its logo, the
database its ids link to (or none) and a few things to try first. The page assumes no organism.

Models from v2ecoli's ParCa lineage (v2ecoli, vEcoli) share v2ecoli's builders where they have none of
their own. Any other family has only the views it builds; for a view it does not build, the page goes
without. viva-mgen (`viva_wholecell_explorer_builders/mgen/`) is the example of such a family.

The page offers only what the model supports (the server says which, in `/api/meta`): simulations where
the family has a recorder (`replays.RECORDERS`); the whole-cell page where the family declares its panels
(`whole_cell.py`: each panel's recorded columns, labels and units, read as plain data); and the pages that
read a ParCa build (media and conditions, ParCa's parameter tables, replays) for the ParCa lineage. For any other model they are hidden, and opened by their
address they say why.

A family's recorder writes the same ledger as the *E. coli* models': every change each process made to
each molecule, checked against the model's own amounts at every recorded step. viva-mgen's
(`ledger_mgen.py`) keeps amounts as real numbers where the model does (its proteins), sums the changes
over 60-second bins, and writes the cell's scalar observables as `measurements.npz`.

### Checking a model

`python -m viva_wholecell_explorer.conformance` checks that the Explorer shows a model correctly. Run it
with the model's own Python; it builds the model's views, starts an Explorer, and reads its pages:

```
python -m viva_wholecell_explorer.conformance --model-repo <checkout> --cache <build> [--run <recording>]
```

It checks the views (every molecule has a name, a kind and its compartments; every species belongs to one
entry; reactions, catalysts, complexes and regulation name molecules that have pages; every process is
wired), a recording (every step closes; every species it recorded has a page, or the recording says why;
starting amounts are the model's), and the pages themselves (every molecule page loads; a page shows the
ledger's counts, unrounded; a molecule the run did not record says why, and lists leave it blank).
What the model's own data says, such as a reaction naming a molecule the cell keeps no amount of, is
reported as a notice, not a failure. `tests/test_conformance.py` runs it on each model the machine has
and, in CI, proves each check catches the mistake it is for.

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

## Using the Explorer in a workspace

The Explorer is not part of every workbench workspace. A workspace has it when the Explorer is installed
in the workspace's environment (`pip install git+https://github.com/vivarium-collective/viva-wholecell-explorer`)
and the workspace says which models it reads. It reads whole-cell models the builders know (v2ecoli,
vEcoli, viva-mgen); for any other, see [Adding a model](#adding-a-model).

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

## Development

```
src/viva_wholecell_explorer/            the viewer: server, pages (static/index.html), runs, replays, recorder
src/viva_wholecell_explorer_builders/   the builders, run inside a model checkout
    v2ecoli/                        shared by the two E. coli models (they share ParCa's model data)
    vecoli/                         vEcoli's own, where it differs (its process catalog)
    mgen/                           viva-mgen's own (not ParCa: no shared builders)
tests/
```

Run the tests with a v2ecoli checkout's Python. By default, the tests that need the model use the
checkout's `out/cache`:

```bash
PYTHONPATH=src VIVA_WHOLECELL_EXPLORER_MODEL_REPO=~/code/v2ecoli \
  ~/code/v2ecoli/.venv/bin/python -m pytest -q
```

To run quickly without loading the model, set `V2ECOLI_CACHE_DIR` to a folder that doesn't exist;
the tests that need the model are then skipped. The tests that rebuild model values from ParCa's input
files also skip, saying why, when the cache is not what the checkout's inputs make (an older cache, or a
shipped fixture not regenerated since its inputs changed): rebuild the cache to run them. That check runs
the model's own code, so it is a test helper (`tests/parca_inputs.py`), not part of the viewer.
viva-mgen's builders are tested end to end when `VIVA_MGEN_REPO` names a viva-mgen checkout with its
`.venv` (`tests/test_mgen_builders.py`); without one those tests skip.

CI (`.github/workflows/tests.yml`) runs the tests on every pull request with no model checkout, on
Python 3.11 and 3.12: a test that needs the model's code, build or environment is marked `needs_model`
or skips by itself, saying what it needed (`tests/conftest.py`). So CI checks everything that runs on
synthetic data; the tests with a model are yours to run before a pull request.

Before a pull request, also run the two end-to-end
checks against a v2ecoli checkout:

- `python -m viva_wholecell_explorer.check_server` checks the server's answers;
- `uv run --with playwright python -m viva_wholecell_explorer.check_browser` clicks through the pages in
  a headless browser.

A test keeps the viewer free of model imports (`tests/test_viewer_imports_no_model.py`). Anything
that needs the model belongs in a builder.

### EcoCyc links

Molecules and reactions link to EcoCyc. A few ids the current EcoCyc release lacks are named
without a link, from a small list made per release (`viva_wholecell_explorer_builders/v2ecoli/ecocyc_missing.json`,
by `ecocyc_release.py` from that release's data files).

## Licence and history

Apache 2.0. Split out of `v2ecoli/browser` in
[vivarium-collective/v2ecoli](https://github.com/vivarium-collective/v2ecoli), with its history.
