# Working on viva-wholecell-explorer

Read this before changing anything here. It applies to people and to coding agents alike.

The Explorer is a viewer for **any** whole-cell model built with Vivarium / process-bigraph. Someone should
be able to point it at a model it has never seen and get correct pages, or pages that say what is missing.
Three rules follow from that, and tests hold each one.

## The two packages

| Package | What it is | May it name a model? |
|---|---|---|
| `src/viva_wholecell_explorer/` | the viewer: server, page, run reader, checks | **no** |
| `src/viva_wholecell_explorer_builders/<family>/` | one folder per model: runs in the model's own environment and exports what the viewer needs as JSON views or plain-data declarations | yes, that is its job |

The viewer never imports model code (`tests/test_viewer_imports_no_model.py`). Everything it knows about a
model comes from that model's builders.

## Rule 1. The viewer is model-agnostic

In `viva_wholecell_explorer/` (Python, and the page in `static/`), never write:

- a model, family or organism name (`"v2ecoli"`, `"mgen"`, *E. coli* ...);
- a recorded column (`listeners__mass__dry_mass`), a store path, or a unique-molecule type (`active_ribosome`);
- a molecule, gene, reaction or process id;
- a reference database (EcoCyc), or a path into a model build (`sim_data.…`);
- a unit, label or meaning that belongs to one model's data.

Instead, the model declares it in its builder and the viewer reads the declaration. The whole-cell page
is the pattern: each family's `whole_cell.py` names its panels, their recorded columns, labels and units,
and the page draws whatever is declared (`viva_wholecell_explorer_builders.whole_cell`).

What a model provides today (see README, *Adding a model*):

- views: `name_index`, `process_catalog`, `regulation`, `model_facts`, `model_identity`,
  `model_pipeline` (a model without ParCa);
- declarations: `whole_cell` (the whole-cell page);
- a recorder that writes the run ledger.

How a workspace says which models it reads (installed packages or checkouts, and comparing them): README,
*Using the Explorer in a workspace*.

Model names still in the viewer from before this rule are counted per file in `tests/model_literals.json`.
`tests/test_viewer_names_no_model.py` is a ratchet: a file may not gain one, and when you remove one you
lower its count. When a page needs something about a model, add it to the builders' contract. Never add a
special case to the viewer. When a feature only one model can fill is unavoidable, gate it on what the
model *declares* it supports (`/api/meta` `supports`), never on its name.

## Rule 2. Display only what exists

Details and checks: [`src/viva_wholecell_explorer/AGENTS.md`](src/viva_wholecell_explorer/AGENTS.md).
In short:

- every number shown is recorded by a run or defined by the model;
- nothing is interpolated, imputed, smoothed, resampled or defaulted;
- a value not recorded is `null` and the page says "not recorded". `0` is a measurement;
- a gap is fixed by recording it, never by filling it.

Never edit a run's output files (the integrity check refuses the run afterwards, and rightly).

## Rule 3. No guessing

- **Ids and names:** look them up in the model's own views. Never type one from memory, and never assume an
  id in one model means the same thing in another.
- **Meanings and units:** take them from the model's own declarations or its code's documentation, and
  cite the source beside the declaration (as `builders/mgen/whole_cell.py` does). If the model does not say,
  leave it undeclared and let the page say it is unknown.
- **Matching across models or builds:** pair only on a stated basis (the same id, gene symbol, subunits,
  participants, role ...). Every pair carries its basis. A key with more than one candidate pairs
  nothing. Never align records by position, and never pair by similarity of name alone
  (`tests/test_matching.py`).
- **A surprising value:** report it as found ("viva-mgen gives every protein the same half-life"). Never
  "correct" it in the viewer. If it is the model's behaviour, it belongs to the model's repository.

## Tests

- **No hard-coded expected numbers.** Compute the expected value from the data the test reads, or from a
  named synthetic fixture built to make the property visible (non-monotone, with gaps, with ties). A
  constant copied from one run tests nothing and breaks on the next build.
- Test what the user would see, through the server's replies or the page, not a private helper alone.
- **Suites:**
  - fast: `pytest`, with and without a model checkout (CI runs the latter);
  - `needs_model`: end-to-end tests with a checkout (`VIVA_WHOLECELL_EXPLORER_MODEL_REPO`, plus
    `VIVA_MGEN_REPO` for viva-mgen);
  - before a pull request: `python -m viva_wholecell_explorer.check_server` and `check_browser`.
- Simulations and recordings are heavy. On a shared machine, run them one at a time.

## Before you finish

- A change to what a page shows: open the page in a browser, for every model it applies to. A page that
  works for one model and is silently empty for another is a failure.
- A new view, or a changed one: raise its schema (`viva_wholecell_explorer_builders.VIEWS`) so cached
  views are rebuilt.
- Say what you checked and what you did not. "Tests pass" means you ran them.
