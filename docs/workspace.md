# Using the Explorer in a workspace

The Explorer is not part of every workbench workspace. A workspace has it when the Explorer is installed
in the workspace's environment (`pip install git+https://github.com/vivarium-collective/viva-wholecell-explorer`)
and the workspace says which models it reads. It reads whole-cell models the builders know (v2ecoli,
vEcoli, viva-mgen); for any other, see [Adding a model](adding-a-model.md).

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

## The workbench and chat assistants

- **Workbench:** the Explorer opens as a viewer alongside a simulation (above).
- **Chat assistants:** the read-only tools are served over MCP at `/mcp`. An assistant can look up
  molecules, summarise and plot a simulation's recorded variables, look up one of the model's parameters (its
  value, source and the process settings it feeds), and run its data checks. Every
  answer is cited, and the values in an answer can be verified against the cited data.
- **Chat without the workbench:** the Explorer's Chat panel answers on its own with an AI already on your
  computer, nothing to install and no key to enter: [Claude Code](https://claude.com/claude-code) with your own
  login, or a local model in [Ollama](https://ollama.com) or LM Studio (one that can use tools). It finds them
  when the panel opens; pick one there. Claude Code means the one for the terminal, signed in (run `claude`
  once): the Claude desktop app alone is not enough, and the panel says so when it finds none or finds it not
  signed in. The AI gets only the Explorer's read-only tools (Claude Code's own
  tools, settings, hooks and plugins are left off), and every number in an answer is checked against what it
  cites. Only the Explorer's own page on your computer can start a chat. Inside the workbench, the panel uses
  the workbench's chat instead.
