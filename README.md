# viva-wholecell-explorer

**Explore a whole-cell model and what its runs did.** For whole-cell models built with
[Vivarium](https://github.com/vivarium-collective) and process-bigraph: open the Explorer on a model's
checkout to browse its molecules, genes, regulation, reactions and processes, with where each value comes
from. Then open a run to see what happened, tick by tick, and why.

The Explorer itself knows no model. A model plugs in through its **builders**: a little code, run with
the model's own code and environment, that describes the model as plain JSON the Explorer reads (see
[Adding a model](#adding-a-model)). Three models have builders today: two of *E. coli*,
[v2ecoli](https://github.com/vivarium-collective/v2ecoli) and the Covert lab's
[vEcoli](https://github.com/CovertLab/vEcoli), and one of *Mycoplasma genitalium*,
[viva-mgen](https://github.com/vivarium-collective/viva-mgen).

---

## What you can do with it

| | |
|---|---|
| **Look up anything in the model** | Search by common name, gene or the model's own id (for the *E. coli* models also EcoCyc ids and b-numbers). A molecule's page shows its count at the start of a cell, the reactions it takes part in, what regulates it, and a link to the model's database (EcoCyc, for *E. coli*). |
| **See how the model is built** | Browse tables of proteins, RNAs, complexes, metabolites, reactions, transcription units and transcription factors. Each table shows its parameters and the ParCa input file each one comes from. |
| **Open a run** | See the whole cell over a generation, a molecule's count with the processes that changed it, the process map (who feeds whom each tick), the listener measurements, and a lineage across generations and seeds. |
| **Ask why a count changed** | A recorded run keeps every change every process made to every molecule, so a page can show what made or used a molecule, at which tick. |
| **Check a run** | Data checks on every run. A replay re-runs one generation with the run's own command and compares it with the original, tick by tick. |
| **Compare** | Two runs, two seeds, a variant against its baseline, or two branches of the model. |
| **Ask questions** | A small set of read-only tools for a chat assistant, each answer cited to the data it came from. |

## How it reads a model

```
   the Explorer (this package)                       a model checkout (v2ecoli, vEcoli, ...)
  ┌──────────────────────────────┐                  ┌────────────────────────────────────┐
  │ viva_wholecell_explorer      │   runs builders  │ viva_wholecell_explorer_builders   │
  │  the viewer: pages, charts,  │ ───────────────▶ │  run with the checkout's own .venv │
  │  runs. Imports no model code │                  │  and code, read its model build    │
  │                              │ ◀─────────────── │                                    │
  └──────────────────────────────┘   plain JSON     └────────────────────────────────────┘
                                      "views"
```

The viewer never imports the model. Everything it knows about a model comes from **views**: plain,
versioned JSON written by the builders, which run inside the model's checkout with its Python.
Each view is keyed by the model build, the model's code, the builders and the run's settings. So a
run made on any branch is shown with that branch's own processes and settings, and one Explorer
can compare runs from different branches.

| Model | Recognised by | What works |
|---|---|---|
| **v2ecoli** | a v2ecoli checkout | model pages, process catalog, runs (full history and distilled), recording, replays |
| **vEcoli** | a vEcoli checkout | the same: replays use the run's own Nextflow command, through vEcoli's runner |
| **viva-mgen** | a viva-mgen checkout; its model build is its `datasets/` folder | model pages: molecules, genes and their RNAs and proteins, complexes, reactions, transcription factors, processes. Not yet: runs, the model pipeline, media |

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

A family also gives a `model_identity` view: its organism (in the model's own words), its logo, the
database its ids link to (or none) and a few things to try first. The page assumes no organism.

Models from v2ecoli's ParCa lineage (v2ecoli, vEcoli) share v2ecoli's builders where they have none of
their own. Any other family has only the views it builds; for a view it does not build, the page goes
without. viva-mgen (`viva_wholecell_explorer_builders/mgen/`) is the example of such a family.

The page offers only what the model supports (the server says which, in `/api/meta`): runs where the
family has a recorder (`replays.RECORDERS`: v2ecoli and vEcoli today), and the pages that read a ParCa
build (the model pipeline, media and conditions, ParCa's parameter tables) for the ParCa lineage. For any
other model they are hidden, and opened by their address they say why. Supplying them for another family
(its own recorder, its own pipeline) is the next step.

## Quick start

You need:
- a model checkout with its own `.venv`;
- a model build ("cache"): ParCa's output, `out/cache` in v2ecoli and `out/kb` in vEcoli; for viva-mgen,
  its `datasets/` folder.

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
```

It serves on http://127.0.0.1:8334. The first start builds the model's views, which takes a few
minutes. Later starts reuse them until the model build or its code changes.

### Runs

- **Multigeneration runs** a model wrote are listed in the Run menu, from the checkout's `out`
  folder or `--lineages-dir`.
- **Workbench studies' runs** are listed with `--workspace <folder>`.
- **Record a run** (in the Run menu) runs the model for a while, in its own environment, and keeps
  every change to every molecule. It's what makes "what changed this count" answerable. Recorded
  runs go to `--runs-dir`.
- **Replay** (on a generation of a run) re-runs that generation as the run did it: the same code
  environment, settings, starting state and seed. It then compares the result with the original,
  tick by tick, and marks it "identical" or shows where it first differs.

### Options

| Option | Default | |
|---|---|---|
| `--model-repo` | the checkout the cache lies in, else the current folder's | the model's checkout; also `VIVA_WHOLECELL_EXPLORER_MODEL_REPO` |
| `--cache` | `out/cache` | the model build to read |
| `--port`, `--host` | `8334`, `127.0.0.1` | where to serve |
| `--open` | off | open a browser tab |
| `--lineages-dir` | `out` | folders of multigeneration runs for the Run menu (repeatable) |
| `--workspace` | the model checkout | workspaces whose study runs to list (repeatable) |
| `--runs-dir` | `out/browser/runs` | where recordings and replays are kept |
| `--run` | | an extra recorded run folder (repeatable) |
| `--index-dir` | `out/browser` | where the built views are kept |

## With the workbench and a chat

- **Workbench:** the v2ecoli workbench plugin starts the Explorer and opens it as a viewer beside a
  run ([v2ecoli#1064](https://github.com/vivarium-collective/v2ecoli/pull/1064) moves it to this
  package).
- **Chat:** the read-only tools are served over MCP at `/mcp`. A chat assistant can look up
  molecules, summarise a run's fields, plot them, and check a run's data. Every answer is cited,
  and the numbers in an answer can be re-checked against what it cites.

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
