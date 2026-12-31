# Contributing to the Whole-Cell Explorer

Read [AGENTS.md](AGENTS.md) first: the rules every change to the Explorer follows. To connect a new model,
see [Adding a model](docs/adding-a-model.md).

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
synthetic data. A second job, *model: viva-mgen*, runs the Explorer on a real model: it checks out
viva-mgen (public) at a pinned commit, runs the tests that need it, and clicks through the pages in a
headless browser with no run and with a short recorded run (`tests/test_browser_walk.py`), failing on any
page error. A failed walk keeps a screenshot of the page it was waiting on (the run's `walk-shots`
artifact). The pin (`VIVA_MGEN_REF` in the workflow) moves in its own pull request. The tests with a
v2ecoli checkout are yours to run before a pull request.

To walk the pages locally: `VIVA_MGEN_REPO=<viva-mgen checkout> python -m pytest tests/test_browser_walk.py`
(Playwright's Chromium, `playwright install chromium`, or else the installed Chrome).

A third job, *workbench (main): viva-mgen*, checks the Explorer as a workbench card, against the
workbench's latest `main` rather than a release, so a workbench change that breaks the card shows on the
next pull request here. The workbench serves viva-mgen's workspace; `tests/test_workbench_card.py` checks
the card is listed, starts the Explorer under the workbench's address, and opens it in the workbench's
panel and in a new tab, failing on any error in the Explorer's page (another viewer's error on the
workbench's page is printed, not failed). Locally, it needs a viva-mgen checkout whose `.venv` has the
workbench and this Explorer (`uv sync --extra workspace --extra explorer`, then `uv pip install -e
<this checkout>`); the workbench runs with a home folder of its own, so it adds nothing to your list of
workspaces.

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
