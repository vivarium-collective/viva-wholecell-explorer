# Running the Explorer: runs and options

## Runs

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

## Options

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
