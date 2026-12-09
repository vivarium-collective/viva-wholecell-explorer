"""The recorder on a vivarium-core-shaped engine (ledger_vecoli): processes hooked at next_update,
each change attributed to the process that returned it, counted once when a subclass calls its
parent's next_update, and every tick checked against the cell's counts. No vEcoli needed."""
import numpy as np

from viva_ecoli_explorer.ledger import Recording
from viva_ecoli_explorer.ledger_vecoli import EngineView, VivariumCoreRecorder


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
