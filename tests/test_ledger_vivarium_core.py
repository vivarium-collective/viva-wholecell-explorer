"""The recorder on a vivarium-core-shaped engine (ledger_vecoli): processes hooked at next_update,
each change attributed to the process that returned it, counted once when a subclass calls its
parent's next_update, and every tick checked against the cell's counts. No vEcoli needed."""
import numpy as np

from viva_wholecell_explorer.ledger import Recording
from viva_wholecell_explorer.ledger_vecoli import EngineView, VivariumCoreRecorder


class _Store:
    def __init__(self, value=None, inner=None):
        self.value, self.inner = value, inner or {}


class _Tree:
    def __init__(self, cells):
        self.cells = cells

    def get_path(self, path):
        _, aid, *rest = path
        node = self.cells[aid]
        for k in rest:
            node = node[k]
        return node


class Base:
    def __init__(self, gives):
        self.gives = gives

    def next_update(self, timestep, states):
        return {"bulk": [(np.array([i]), d) for i, d in self.gives]}


class Child(Base):
    def next_update(self, timestep, states):          # calls its parent's: must count once
        return super().next_update(timestep, states)


class FakeEngine:
    """Runs its processes in order each tick and applies their bulk updates, as an engine would."""

    def __init__(self, procs, counts):
        bulk = np.zeros(len(counts), dtype=[("id", "U8"), ("count", "i8")])
        bulk["id"] = [f"m{i}" for i in range(len(counts))]
        bulk["count"] = counts
        self.bulk = bulk
        self.global_time = 0.0
        self.processes = {"agents": {"0": {}}}
        self.steps = {"agents": {"0": dict(procs)}}
        self.topology = {"agents": {"0": {name: {"bulk": ("bulk",)} for name in procs}}}
        self.state = _Tree({"0": {"bulk": _Store(bulk), "unique": _Store(inner={})}})

    def update(self, interval):
        for _ in range(int(interval)):
            for inst in self.steps["agents"]["0"].values():
                for idx, d in inst.next_update(1.0, {})["bulk"]:
                    self.bulk["count"][idx] += d
            self.global_time += 1.0


def test_vivarium_core_changes_are_attributed_and_every_tick_checks():
    gives = {"maker": [(0, 3), (2, 1)], "user": [(0, -2)], "child": [(1, 5)]}
    procs = {"maker": Base(gives["maker"]), "user": Base(gives["user"]), "child": Child(gives["child"])}
    start = [10, 4, 7]
    engine = FakeEngine(procs, start)
    rec = Recording(EngineView(engine), log=lambda *a: None, recorder=VivariumCoreRecorder)
    ticks = 4
    with rec:
        engine.update(ticks)
        assert rec.checkpoint(float(ticks))
    r = rec.rec
    names = [p[-1] for p in r.writers]
    tick, writer, idx, delta = r.arrays()
    for name, changes in gives.items():
        w = names.index(name)
        for i, d in changes:
            got = delta[(writer == w) & (idx == i)]
            assert got.sum() == d * ticks, (name, i, got.sum())          # once per tick, not twice for Child
    final = np.asarray(start) + sum(np.bincount([i for i, _ in c], weights=[d for _, d in c], minlength=3)
                                    for c in gives.values()) * ticks
    assert (engine.bulk["count"] == final).all()
    assert (rec.initial + r.net_since_start(r.n_rows) == engine.bulk["count"]).all()
    checks = r.tick_checks.arrays()
    assert len(checks["bulk"]) >= ticks - 1 and checks["bulk"].all()


def test_a_recording_stops_at_the_time_asked_for(tmp_path, monkeypatch):
    """In stretches of 2 s, the last one shorter: every second once, and none after."""
    import sys
    from types import ModuleType, SimpleNamespace
    from viva_wholecell_explorer import ledger_vecoli
    for name in ("ecoli", "ecoli.processes", "ecoli.processes.cell_division"):
        monkeypatch.setitem(sys.modules, name, ModuleType(name))
    sys.modules["ecoli.processes.cell_division"].DivisionDetected = type("DivisionDetected", (Exception,), {})
    engine, asked = FakeEngine({"maker": Base([(0, 3)])}, [10, 4]), []

    def update(step, run=engine.update):
        assert step > 0, "still running after the time asked for"
        asked.append(step)
        run(step)
    engine.update = update
    monkeypatch.setattr(ledger_vecoli.Recording, "finish", lambda self, out_dir, **kw: {"duration": kw["duration"]})
    sim = SimpleNamespace(ecoli_experiment=engine, run=lambda: sim.update_experiment(5.0))
    assert ledger_vecoli._record(sim, tmp_path, tmp_path, 0, 1, 2.0, lambda *a: None, {}) == {"duration": 5.0}
    assert asked == [2.0, 2.0, 1.0] and engine.global_time == 5.0


def _task(root, name, opts):
    d = root / "nextflow" / "nextflow_workdirs" / name
    d.mkdir(parents=True)
    lines = ["PYTHONUNBUFFERED=1 python /x/ecoli/experiments/ecoli_master_sim.py \\"]
    lines += [f"    --{k} {v!r} \\" if not isinstance(v, bool) else f"    --{k} \\" for k, v in opts.items()]
    lines[-1] = lines[-1].rstrip(" \\")
    (d / ".command.sh").write_text("\n".join(lines) + "\nexport other=$(cat x.txt)\n", encoding="utf-8")


def test_a_generations_own_command_is_found_in_the_runs_nextflow_tasks(tmp_path):
    """A vEcoli generation is replayed with the command its run gave it: found among the run's
    Nextflow tasks by its variant, lineage seed, generation (its daughters' folder) and agent."""
    from viva_wholecell_explorer.ledger_vecoli import generation_command, run_root
    run = tmp_path / "out" / "exp"
    lineage = run / "history" / "experiment_id=exp" / "variant=1" / "lineage_seed=0"
    lineage.mkdir(parents=True)
    want = {}
    for g, seed, agent in ((3, 7, "000"), (1, 5, "0"), (2, 6, "00")):          # out of order
        opts = {"config": "/c.json", "variant": "1", "seed": str(seed), "lineage_seed": "0", "agent_id": agent,
                "daughter_outdir": f"{run}/daughter_states/variant=1/seed=0/generation={g}/agent_id={agent}"}
        _task(run, f"t{g}", opts)
        want[g] = opts
    _task(run, "other_lineage", dict(want[2], lineage_seed="1"))             # another lineage's generation 2
    assert run_root(lineage) == run.resolve()
    for g, opts in want.items():
        got = generation_command(lineage, g, opts["agent_id"])
        assert got["seed"] == opts["seed"] and got["agent_id"] == opts["agent_id"]


def test_a_vecoli_generations_replay_plan_checks_its_command_state_and_build(tmp_path):
    """The Replay button's plan for a vEcoli lineage: blocked when the generation's starting state is
    gone, ok when its command, state and build are on disk; the code is never more than unverified
    (vEcoli does not record its commit)."""
    from viva_wholecell_explorer.replays import vecoli_plan
    run = tmp_path / "out" / "exp"
    lineage = run / "history" / "experiment_id=exp" / "variant=1" / "lineage_seed=0" / "generation=2" / "agent_id=00"
    lineage.mkdir(parents=True)
    (lineage / "1.pq").write_bytes(b"")
    lineage = lineage.parents[1]
    build = run / "variant_sim_data" / "1.cPickle"
    build.parent.mkdir(parents=True)
    build.write_bytes(b"x")
    state = run / "daughter_states" / "variant=1" / "seed=0" / "generation=1" / "agent_id=0" / "daughter_state_0.json"
    state.parent.mkdir(parents=True)
    state.write_text("{}", encoding="utf-8")
    _task(run, "t2", {"config": "/c.json", "sim_data_path": str(build), "initial_state_file": str(state),
                      "variant": "1", "seed": "1", "lineage_seed": "0", "agent_id": "00",
                      "daughter_outdir": f"{run}/daughter_states/variant=1/seed=0/generation=2/agent_id=00"})
    import viva_wholecell_explorer.lineages as lin
    orig = lin.lineage_meta
    lin.lineage_meta = lambda p: {"gens": [{"gen": 2, "agent_id": "00"}]}
    try:
        states = {c["label"]: c["state"] for c in vecoli_plan({"path": str(lineage)}, 2)["checks"]}
        assert states["Command"] == states["Starting state"] == states["Model build"] == "ok"
        assert states["Code"] != "ok"
        state.unlink()
        plan = vecoli_plan({"path": str(lineage)}, 2)
        assert not plan["exact"] and {c["label"]: c["state"] for c in plan["checks"]}["Starting state"] == "blocked"
    finally:
        lin.lineage_meta = orig
