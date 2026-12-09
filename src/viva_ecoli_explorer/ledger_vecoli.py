"""Recording a vEcoli run: the same ledger as v2ecoli's (ledger.py), from vEcoli's vivarium-core engine.

The recorder (``ledger.LedgerRecorder``) reads a cell as v2ecoli keeps it: a state dict with
``global_time`` and ``agents/<id>`` holding the ``bulk`` array, the ``unique`` arrays, and each
process (its instance and its wiring). vEcoli's engine keeps those in a store tree and a separate
process dict, so ``EngineView`` presents them that way, read live from the engine. Processes are
hooked where vivarium-core calls them (``next_update``), each update returned as a dict.

Runs in vEcoli's own environment, from its checkout:

    python -m viva_ecoli_explorer.ledger_vecoli --repo <vEcoli> --cache <vEcoli>/out/kb --out <run dir>

builds the cell (``EcoliSim``, configs/default.json), runs it in stretches with the recorder on,
stops at division, and writes ``ledger.npz`` + ``meta.json`` and the run's own parquet output.
"""
from __future__ import annotations

import argparse
import os
import sys
from collections.abc import Mapping
from pathlib import Path

from viva_ecoli_explorer.ledger import LedgerRecorder, Recording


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


def record_run(repo, cache_dir, out_dir, duration=300.0, seed=0, chunk=60.0, log=print) -> dict:
    """Build vEcoli's cell (its default config, this model build), run it ``duration`` seconds in
    ``chunk`` stretches with the recorder on (stopping at division), and write the recording."""
    from ecoli.experiments.ecoli_master_sim import CONFIG_DIR_PATH, EcoliSim
    from ecoli.processes.cell_division import DivisionDetected

    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(out_dir)                         # vEcoli writes division files into the working folder
    sim = EcoliSim.from_file(CONFIG_DIR_PATH + "default.json")
    sim_data = str(Path(cache_dir).resolve() / "simData.cPickle")
    sim.sim_data_path = sim.config["sim_data_path"] = sim_data
    sim.seed = sim.config["seed"] = int(seed)
    sim.max_duration = sim.config["max_duration"] = float(duration)
    sim.emitter = sim.config["emitter"] = "parquet"
    sim.emitter_arg = sim.config["emitter_arg"] = {"out_dir": str(out_dir / "parquet")}
    sim.experiment_id = sim.config["experiment_id"] = out_dir.name
    sim.build_ecoli()
    result: dict = {}

    def recorded(time_to_update: float = 0.0):
        engine = sim.ecoli_experiment
        view = EngineView(engine)
        rec = Recording(view, log=log, recorder=VivariumCoreRecorder)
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
        result.update(rec.finish(out_dir, cache_dir=Path(cache_dir), seed=seed, generation=1,
                                 agent_id=rec.rec.agent_id, duration=done,
                                 parquet_dir=out_dir / "parquet",
                                 extra_meta={"model": "vecoli", "repo": str(Path(repo).resolve())}))

    sim.update_experiment = recorded
    sim.run()
    return result


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--repo", required=True, help="the vEcoli checkout (its code runs the cell)")
    ap.add_argument("--cache", required=True, help="the model build (out/kb)")
    ap.add_argument("--out", required=True, help="the recording's folder (in the Explorer's runs folder)")
    ap.add_argument("--duration", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--chunk", type=float, default=60.0)
    a = ap.parse_args(argv)
    out = record_run(a.repo, a.cache, a.out, duration=a.duration, seed=a.seed, chunk=a.chunk)
    print({k: out.get(k) for k in ("closed", "divided", "rows") if isinstance(out, dict)})
    return 0


if __name__ == "__main__":
    sys.exit(main())
