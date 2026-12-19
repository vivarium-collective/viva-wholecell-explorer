"""Recording a vEcoli run: the same ledger as v2ecoli's (ledger.py), from vEcoli's vivarium-core engine.

The recorder (``ledger.LedgerRecorder``) reads a cell as v2ecoli keeps it: a state dict with
``global_time`` and ``agents/<id>`` holding the ``bulk`` array, the ``unique`` arrays, and each
process (its instance and its wiring). vEcoli's engine keeps those in a store tree and a separate
process dict, so ``EngineView`` presents them that way, read live from the engine. Processes are
hooked where vivarium-core calls them (``next_update``), each update returned as a dict.

Runs in vEcoli's own environment, from its checkout:

    python -m viva_wholecell_explorer.ledger_vecoli --repo <vEcoli> --cache <vEcoli>/out/kb --out <run dir>

builds the cell (``EcoliSim``, configs/default.json), runs it in stretches with the recorder on,
stops at division, and writes ``ledger.npz`` + ``meta.json`` and the run's own parquet output.
"""
from __future__ import annotations

import argparse
import os
import sys
from collections.abc import Mapping
from pathlib import Path

from viva_wholecell_explorer.ledger import LedgerRecorder, Recording


def _flat(d, path=()):
    for k, v in (d or {}).items():
        if isinstance(v, dict):
            yield from _flat(v, path + (str(k),))
        else:
            yield path + (str(k),), v


class _Cell(Mapping):
    """One agent, as the recorder reads a cell: ``bulk``, ``unique`` (live, from the engine's stores)
    and a node per process: {"instance", "address", "outputs": its wiring}."""

    def __init__(self, engine, aid: str, nodes: dict):
        self._engine, self._aid, self._nodes = engine, aid, nodes

    def _store(self, *path):
        try:
            return self._engine.state.get_path(("agents", self._aid) + path)
        except Exception:                    # noqa: BLE001 -- no such store: nothing there
            return None

    def __getitem__(self, key):
        if key == "bulk":
            s = self._store("bulk")
            if s is None:
                raise KeyError(key)
            return s.value
        if key == "unique":
            s = self._store("unique")
            return {} if s is None else {str(k): v.value for k, v in (s.inner or {}).items()}
        return self._nodes[key]

    def __iter__(self):
        yield "bulk"
        yield "unique"
        yield from self._nodes

    def __len__(self):
        return 2 + len(self._nodes)


class _State(Mapping):
    """The engine's state, as the recorder reads it: ``global_time`` and ``agents``."""

    def __init__(self, engine, cells: dict):
        self._engine, self._cells = engine, cells

    def __getitem__(self, key):
        if key == "global_time":
            return float(self._engine.global_time)
        if key == "agents":
            return self._cells
        raise KeyError(key)

    def __iter__(self):
        return iter(("global_time", "agents"))

    def __len__(self):
        return 2


class EngineView:
    """A vivarium-core engine with ``.state`` shaped as the recorder reads a v2ecoli composite."""

    def __init__(self, engine):
        self.engine = engine
        nodes: dict = {}
        for path, inst in list(_flat(engine.processes)) + list(_flat(engine.steps)):
            if len(path) < 3 or path[0] != "agents":
                continue
            topo = engine.topology
            for k in path:
                topo = (topo or {}).get(k, {})
            nodes.setdefault(path[1], {})[path[-1]] = {"instance": inst, "address": "vivarium-core",
                                                     "outputs": dict(topo or {})}
        self.state = _State(engine, {aid: _Cell(engine, aid, n) for aid, n in nodes.items()})


class VivariumCoreRecorder(LedgerRecorder):
    """The ledger recorder, hooked where vivarium-core calls a process: its ``next_update``."""

    HOOK = "next_update"

    def _hook_classes(self):
        """For each process's class, the class in its MRO that defines ``next_update`` (the one the
        call resolves to); the recorder counts only the outermost call per instance."""
        found = []
        cell = self.comp.state["agents"].get(self.agent_id)
        for key in (cell or {}):
            node = cell[key] if key not in ("bulk", "unique") else None
            if not isinstance(node, dict) or "instance" not in node:
                continue
            for cls in type(node["instance"]).__mro__:
                if self.HOOK in cls.__dict__:
                    if cls not in found:
                        found.append(cls)
                    break
        return found


def _record(sim, out_dir: Path, cache_dir: Path, seed: int, generation: int, chunk: float, log,
            extra_meta: dict) -> dict:
    """Run a built EcoliSim with the recorder on: its own run(), whose experiment loop is replaced by
    stretches of ``chunk`` seconds with a check after each, stopping at division."""
    from ecoli.processes.cell_division import DivisionDetected
    result: dict = {}

    def recorded(time_to_update: float = 0.0):
        engine = sim.ecoli_experiment
        rec = Recording(EngineView(engine), log=log, recorder=VivariumCoreRecorder)
        done = 0.0
        with rec:
            while done < time_to_update:
                step = min(chunk, time_to_update - done)
                try:
                    engine.update(step)
                except DivisionDetected:
                    rec.division(done + step)
                    break
                done += step
                if not rec.checkpoint(done):
                    break
        try:
            engine.emitter.success = True
            engine.emitter.finalize()
        except Exception:                    # noqa: BLE001 -- an emitter without these: nothing to close
            pass
        result.update(rec.finish(out_dir, cache_dir=cache_dir, seed=seed, generation=generation,
                                 agent_id=rec.rec.agent_id, duration=done, parquet_dir=out_dir / "parquet",
                                 extra_meta=extra_meta))

    sim.update_experiment = recorded
    sim.run()
    return result


def _redirect(sim, out_dir: Path) -> None:
    """Send everything the run writes into ``out_dir``, under its own experiment id: never into the
    original run's folders (a run's config names its output folder and experiment)."""
    sim.emitter = sim.config["emitter"] = "parquet"
    sim.emitter_arg = sim.config["emitter_arg"] = {"out_dir": str(out_dir / "parquet")}
    sim.experiment_id = sim.config["experiment_id"] = out_dir.name
    sim.daughter_outdir = sim.config["daughter_outdir"] = str(out_dir / "daughters")


def record_run(repo, cache_dir, out_dir, duration=300.0, seed=0, chunk=60.0, log=print) -> dict:
    """Build vEcoli's cell (its default config, this model build), run it ``duration`` seconds in
    ``chunk`` stretches with the recorder on (stopping at division), and write the recording."""
    from ecoli.experiments.ecoli_master_sim import CONFIG_DIR_PATH, EcoliSim

    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(out_dir)                         # vEcoli writes division files into the working folder
    sim = EcoliSim.from_file(CONFIG_DIR_PATH + "default.json")
    sim_data = str(Path(cache_dir).resolve() / "simData.cPickle")
    sim.sim_data_path = sim.config["sim_data_path"] = sim_data
    sim.seed = sim.config["seed"] = int(seed)
    sim.max_duration = sim.config["max_duration"] = float(duration)
    _redirect(sim, out_dir)
    sim.build_ecoli()
    return _record(sim, out_dir, Path(cache_dir), seed, 1, chunk, log,
                   {"model": "vecoli", "repo": str(Path(repo).resolve())})


# --------------------------------------------------------------------------- #
# replaying a generation of a vEcoli run
# --------------------------------------------------------------------------- #

def run_root(lineage) -> Path:
    """The run's folder for a lineage folder (``<run>/history/experiment_id=../variant=../lineage_seed=..``)."""
    p = Path(lineage).resolve()
    return p.parents[3] if len(p.parents) > 3 and p.parents[2].name == "history" else p


def _commands(root: Path) -> list:
    """Every simulation command Nextflow ran for the run: its arguments, as {option: value}."""
    import shlex
    out = []
    for f in sorted((root / "nextflow").rglob(".command.sh")):
        text = f.read_text(encoding="utf-8", errors="replace").replace("\\\n", " ")
        line = next((ln for ln in text.splitlines() if "ecoli_master_sim.py" in ln), None)
        if line is None:
            continue
        toks = shlex.split(line)
        args = toks[toks.index(next(t for t in toks if t.endswith("ecoli_master_sim.py"))) + 1:]
        opts, key = {}, None
        for t in args:
            if t.startswith("--"):
                key = t[2:]
                opts[key] = True
            elif key is not None:
                opts[key] = t
                key = None
        out.append(opts)
    return out


def generation_command(lineage, generation: int, agent_id=None) -> dict:
    """The options vEcoli's runner was given for ``generation`` of a lineage (variant and lineage
    seed from its folder; the agent followed, when given): from the run's own Nextflow task."""
    p = Path(lineage).resolve()
    parts = dict(x.split("=", 1) for x in p.parts if "=" in x)
    found = []
    for o in _commands(run_root(p)):
        if str(o.get("variant")) != parts.get("variant") or str(o.get("lineage_seed")) != parts.get("lineage_seed"):
            continue
        out = str(o.get("daughter_outdir", ""))
        if f"generation={generation}" not in Path(out).parts:
            continue
        if agent_id is not None and str(o.get("agent_id")) != str(agent_id):
            continue
        found.append(o)
    if len(found) != 1:
        raise LookupError(f"{len(found)} simulation commands for generation {generation} of {p} in its Nextflow tasks")
    return found[0]


def _argv(opts: dict) -> list:
    argv = []
    for k, v in opts.items():
        argv += [f"--{k}"] if v is True else [f"--{k}", str(v)]
    return argv


def compare_with_original(lineage, generation: int, agent_id, replay_parquet: Path) -> dict:
    """The replay against the original generation, tick by tick (replay_generation.compare_with)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    from viva_wholecell_explorer import parquet_guard
    from viva_wholecell_explorer.lineages import history_files
    from viva_wholecell_explorer.replay_generation import compare_with
    parquet_guard.install()                  # vEcoli's time column, read as global_time
    orig_files = history_files(Path(lineage), generation, agent_id)
    if not orig_files:
        return {"compared": False, "reason": "the original run has no time-series output for this generation"}
    # only what the comparison uses: the time and every single-valued numeric column (vEcoli's list
    # columns are not all readable whole -- some rows' lists differ in length)
    def numeric(f):
        sch = pq.read_schema(f)
        return [x.name for x in sch if x.name == "global_time" or pa.types.is_integer(x.type)
                or pa.types.is_floating(x.type) or pa.types.is_boolean(x.type)]
    orig = pa.concat_tables([pq.read_table(f, columns=numeric(f)) for f in orig_files],
                            promote_options="permissive").sort_by("global_time")
    files = sorted(Path(replay_parquet).glob(f"**/history/**/generation={generation}/**/*.pq"))
    return compare_with(orig, "full history", files)


def replay_generation(repo, lineage, generation: int, out_dir, chunk=60.0, log=print) -> dict:
    """Run ``generation`` of a vEcoli lineage again with the command its run gave it (same config,
    model build, starting state, seed, lineage seed, agent and start time), the recorder on and its
    output sent to ``out_dir``; then compare it with the original, tick by tick."""
    import json
    import sys as _sys
    from ecoli.experiments.ecoli_master_sim import EcoliSim
    from viva_wholecell_explorer import parquet_guard
    from viva_wholecell_explorer.lineages import lineage_meta

    parquet_guard.install()                   # read the original's history as the Explorer does (vEcoli's names)
    lineage = Path(lineage).resolve()
    meta = lineage_meta(lineage) or {}
    agent = next((g.get("agent_id") for g in meta.get("gens") or [] if g.get("gen") == generation), None)
    opts = generation_command(lineage, generation, agent)
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(out_dir)
    _sys.argv = ["ecoli_master_sim.py"] + _argv(opts)
    sim = EcoliSim.from_cli()
    _redirect(sim, out_dir)
    sim.build_ecoli()
    root = run_root(lineage)
    cache = root / "parca" / "kb"
    rp = {"source_run": str(lineage), "experiment_id": meta.get("name"), "generation": generation,
          "agent_id": agent, "config": {"runner": "ecoli_master_sim.py", "options": opts},
          "model": "vecoli"}
    _record(sim, out_dir, cache, int(opts.get("seed", 0)), generation, chunk, log,
            {"model": "vecoli", "repo": str(Path(repo).resolve()), "replay": rp})
    check = compare_with_original(lineage, generation, agent, out_dir / "parquet")
    m = json.loads((out_dir / "meta.json").read_text(encoding="utf-8"))
    m.setdefault("replay", rp)["check"] = check
    (out_dir / "meta.json").write_text(json.dumps(m, indent=1), encoding="utf-8")
    return check


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--repo", required=True, help="the vEcoli checkout (its code runs the cell)")
    ap.add_argument("--cache", help="the model build (out/kb), for a new recording")
    ap.add_argument("--out", required=True, help="the recording's folder (in the Explorer's runs folder)")
    ap.add_argument("--duration", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--chunk", type=float, default=60.0)
    ap.add_argument("--replay", help="a lineage folder: replay its --generation instead of recording a new run")
    ap.add_argument("--generation", type=int, default=1)
    a = ap.parse_args(argv)
    if a.replay:
        check = replay_generation(a.repo, a.replay, a.generation, a.out, chunk=a.chunk)
        print({k: check.get(k) for k in ("compared", "ticks", "identical", "first_difference_time")})
        return 0
    record_run(a.repo, a.cache, a.out, duration=a.duration, seed=a.seed, chunk=a.chunk)
    return 0


if __name__ == "__main__":
    sys.exit(main())
