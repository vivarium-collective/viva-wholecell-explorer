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
| `--port`, `--host` | `8334`, `127.0.0.1` | where to serve (see Safety below before changing `--host`) |
| `--allow-host` | none | another name requests may be addressed to, when `--host` is not this computer's own address |
| `--open` | off | open a browser tab |
| `--lineages-dir` | `out` | folders of multigeneration runs for the Run menu (repeatable) |
| `--workspace` | the model checkout | workspaces whose study runs to list (repeatable) |
| `--runs-dir` | `out/browser/runs` | where recordings and replays are kept |
| `--run` | | an extra recorded run folder (repeatable) |
| `--index-dir` | `out/browser` | where the built views are kept |
| `--compare-with` | | another model to compare with: its checkout -- any model, or another branch of this one -- or `package:<name>[@<python>]`, and, optionally, its build (default: where the model keeps it; repeatable) |

## Safety

- **Only this computer, by default.** The Explorer listens on `127.0.0.1`, has no sign-in, and answers only requests
  addressed to this computer. A web page on another site, or another program's page on this computer, cannot start
  a recording, a replay, a chat turn or a saved comparison: only the Explorer's own page can.
- **Another `--host` opens it to the network.** Anyone who can reach that address can read its runs and start
  recordings and replays. Use it only on a network you trust, and name the address others use with `--allow-host`.
- **From another device.** "This computer" is the one running the Explorer. To browse an Explorer that runs on
  a lab server or an HPC node from your laptop, tunnel to it, which opens nothing to the network:

  ```
  ssh -L 8334:localhost:8334 <server>        # then open http://localhost:8334 on your laptop
  ```

  To open it by the server's own address instead (`http://<server>:8334`), start it with
  `--host 0.0.0.0 --allow-host <server>`, naming the address you will type in the browser; without
  `--allow-host` it refuses requests addressed to that name. Anyone who can reach the address can then use it.
  Through a tunnel everything works as on the server, the chat included: it runs the server's AI, with the
  server's sign-in. By the server's address the chat is refused, since a turn runs that AI at its owner's cost.
- **Replaying a run runs its code.** A replay loads the run's saved states and, in exact mode, its own code and
  settings. Replay only runs you or someone you trust made.

