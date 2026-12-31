"""The job that runs a generation again (replay_generation.py), with small stand-ins for the model and the workbench: whose
code it runs, which generation it records, and what it says of the result. Needs no model."""
from __future__ import annotations

import importlib.util
import json
import sqlite3
import sys
from pathlib import Path
from types import ModuleType
from types import SimpleNamespace as NS

import pytest

from viva_wholecell_explorer import ledger, replays, stores

HAS_DILL = importlib.util.find_spec("dill") is not None
SCRIPT = Path(replays.__file__).with_name("replay_generation.py")


def _module(monkeypatch, name, **attrs):
    m = ModuleType(name)
    m.__dict__.update(attrs)
    monkeypatch.setitem(sys.modules, name, m)
    return m


def _load(monkeypatch, *argv, model="/model"):
    """The script, read as a job started with ``argv`` reads it; the model it imports lies in ``model``."""
    _module(monkeypatch, "v2ecoli", __file__=f"{model}/v2ecoli/__init__.py")
    if not HAS_DILL:
        _module(monkeypatch, "dill")
    monkeypatch.setattr(sys, "argv", [str(SCRIPT), *argv])
    spec = importlib.util.spec_from_file_location("replay_job_under_test", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    monkeypatch.setattr(m, "apply_recorded_env", lambda *a: {})        # the settings have their own tests
    return m


# ---- whose code, which run -------------------------------------------------------------------------------------

@pytest.mark.parametrize("argv", [["--run", "r", "--code", "/runs/own"], ["--code", "/runs/own", "--run", "r"]])
def test_a_replay_with_a_runs_own_code_refuses_any_other(monkeypatch, argv):
    with pytest.raises(AssertionError, match="not the run's code"):
        _load(monkeypatch, *argv, model="/the/explorers")
    _load(monkeypatch, *argv, model="/runs/own")


def test_a_folder_without_a_runs_summary_is_refused_and_one_with_it_is_read(tmp_path, monkeypatch):
    m = _load(monkeypatch)
    with pytest.raises(SystemExit, match="not a multigen runner output"):
        m.run_config(tmp_path)
    cfg = {"cache_dir": "c", "seed": 3, "experiment_id": "x"}
    (tmp_path / "a_summary.json").write_text(json.dumps({"run_config": cfg}))
    assert m.run_config(tmp_path) == cfg


# ---- the replay against the original ---------------------------------------------------------------------------

def _table(times, **cols):
    import pyarrow as pa
    return pa.table({"global_time": [float(t) for t in times], **{f"listeners__m__{k}": [float(x) for x in v] for k, v in cols.items()}})


def _compared(m, tmp_path, orig, replay):
    import pyarrow.parquet as pq
    pq.write_table(replay, tmp_path / "0.pq")
    return m.compare_with(orig, "its own output", [tmp_path / "0.pq"])


def test_a_replay_is_the_same_only_if_every_value_at_every_shared_step_is(tmp_path, monkeypatch):
    m = _load(monkeypatch)
    orig = _table([0, 1, 2, 3], a=[1, 2, 3, 4], b=[5, 5, 5, 5], only_here=[0] * 4)
    same = _compared(m, tmp_path, orig, _table([0, 1, 2, 3], a=[1, 2, 3, 4], b=[5, 5, 5, 5]))
    assert (same["compared"], same["identical"], same["columns"], same["ticks"], same["first_difference_time"]) == (True, True, 2, 4, None)
    off = _compared(m, tmp_path, orig, _table([0, 1, 2, 3], a=[1, 2, 3, 5], b=[5, 5, 4, 4]))
    assert not off["identical"] and off["first_difference_time"] == 2
    assert [(d["column"], d["first_time"], d["n_ticks_differ"], d["max_rel"]) for d in off["differences"]] == [("listeners__m__b", 2, 2, 0.2), ("listeners__m__a", 3, 1, 0.25)]


def test_a_run_that_kept_nothing_to_compare_with_is_said_to(tmp_path, monkeypatch):
    m = _load(monkeypatch)
    for orig in (None, _table([], a=[])):
        got = _compared(m, tmp_path, orig, _table([0], a=[1]))
        assert got == {"compared": False, "reason": "the original run has no time-series output for this generation"}
    assert m.compare_with(_table([0], a=[1]), "x", [])["reason"] == "replay wrote no history"


# ---- which generation is recorded ------------------------------------------------------------------------------

class Recorder:
    """Stands in for ledger.Recording: keeps what the job tells it."""
    made: list = []

    def __init__(self, comp, agent_id=None):
        self.rec, self.divided, self.start_s, self.told = NS(agent_id=agent_id, flush_batch=lambda: None), False, comp.state["global_time"], []
        Recorder.made.append(self)

    def __enter__(self): return self
    def __exit__(self, *exc): return False
    def checkpoint(self, t): self.told.append(("checked", t))

    def division(self, t):
        self.divided = True
        self.told.append(("divided", t))

    def finish(self, out, extra_meta, **kw):
        return {**extra_meta, **{k: kw[k] for k in ("generation", "agent_id", "seed")}}


def _stand_ins(monkeypatch, tmp_path):
    Recorder.made = []
    monkeypatch.setattr(ledger, "Recording", Recorder)
    monkeypatch.setattr(replays, "env_names_read", lambda *a: set())
    monkeypatch.setattr(replays, "explorer_code", lambda: {})
    (tmp_path / "out").mkdir()
    _module(monkeypatch, "v2ecoli.core", build_core=lambda: "core")
    return _load(monkeypatch)


def _sweep(monkeypatch, tmp_path, generations):
    """A sweep whose cells each live 120 s and divide; the clock runs on from one to the next."""
    m = _stand_ins(monkeypatch, tmp_path)
    given = {}

    class Cell:
        def __init__(self, start): self.state = {"global_time": start, "agents": {"0": {}}}

        def run(self, dt):
            self.state["global_time"] += dt
            if self.state["global_time"] % 120 == 0:
                self.state["agents"] = {"00": {}, "01": {}}

    class Lineage:
        def _build_generation(self): self._composite = Cell(120.0 * self._generation)

    class Composite:
        def __init__(self, doc, core):
            given.update(doc=doc)
            self.state = {"branches": {"b": {"complete": False}}}

        def run(self, dt):
            for g in range(generations):
                x = Lineage()
                x._generation = g
                x._build_generation()
                for _ in range(4):
                    x._composite.run(30.0)
            self.state["branches"]["b"]["complete"] = True
    _module(monkeypatch, "process_bigraph", Composite=Composite)
    _module(monkeypatch, "v2ecoli.workflow")
    _module(monkeypatch, "v2ecoli.workflow.lineage", LineageProcess=Lineage)
    _module(monkeypatch, "v2ecoli.workflow.meta_composite", _branch_key=lambda s: "b", _lineage_node=lambda s, c: dict(c), register_workflow_processes=lambda c: None)
    _module(monkeypatch, "v2ecoli.workflow.variants",
            expand_branches=lambda c: [NS(variant_index=v, seed=s, variant_name=f"v{v}", overrides={"k": v}) for v in (0, 1) for s in (0, 1)])
    (tmp_path / "workflow_config.json").write_text(json.dumps({"config": {"experiment_id": "x", "generations": 9}}))
    (tmp_path / "run").mkdir()
    return m, given


def test_a_sweeps_branch_is_run_from_its_start_and_only_the_generation_asked_for_is_recorded(tmp_path, monkeypatch):
    m, given = _sweep(monkeypatch, tmp_path, generations=2)
    m.replay_workflow_branch(NS(workflow_root=tmp_path, branch="1:0", out=tmp_path / "out", generation=1, cache_dir=None, run=tmp_path / "run", code=None))
    assert given["doc"]["state"]["global_time"] == 0 and given["doc"]["state"]["branches"]["b"]["generations"] == 2
    (r,) = Recorder.made
    assert r.start_s == 120 and r.told == [("checked", 60), ("divided", 120)]      # its own seconds, not the sweep's
    meta = json.loads((tmp_path / "out" / "meta.json").read_text())
    assert (meta["generation"], meta["agent_id"], meta["seed"], meta["replay"]["perturbations"]) == (1, "00", 0, {"k": 1})
    assert meta["replay"]["started_from"] == "the start of the branch (generation 0 re-simulated, not recorded)"


def test_a_branch_that_never_reaches_the_generation_says_so(tmp_path, monkeypatch):
    m, _ = _sweep(monkeypatch, tmp_path, generations=1)
    with pytest.raises(SystemExit, match="never reached generation 1"):
        m.replay_workflow_branch(NS(workflow_root=tmp_path, branch="1:0", out=tmp_path / "out", generation=1, cache_dir=None, run=tmp_path / "run", code=None))


@pytest.mark.parametrize("generation, cell, started", [(1, "0", "the start of the lineage"), (2, "01", "the start of the lineage (generation 1 re-simulated, not recorded)"),
                                                       (3, "010", "the start of the lineage (generations 1–2 re-simulated, not recorded)")])
def test_a_workbench_run_is_built_as_it_was_and_the_cell_it_followed_is_recorded(tmp_path, monkeypatch, generation, cell, started):
    m = _stand_ins(monkeypatch, tmp_path)
    given = {}
    # the cells there are after each generation, of 120 s; after the first none ends in 0, so the first of them is followed
    after = {1: {"01": {}, "02": {}}, 2: {"010": {}, "011": {}}, 3: {"0100": {}, "0101": {}}}

    class Composite:
        def __init__(self, doc, core): self.state = {"global_time": 0.0, "agents": {"0": {}}}

        def run(self, dt):
            self.state["global_time"] += dt
            if self.state["global_time"] % 120 == 0:
                self.state["agents"] = after[self.state["global_time"] // 120]

    def multigen(comp, max_generations, **kw):
        given.update(kw, max_generations=max_generations)
        for _ in range(2 * max_generations):
            comp.run(60.0)
    _module(monkeypatch, "process_bigraph", Composite=Composite)
    _module(monkeypatch, "process_bigraph.composite_generator", _REGISTRY={"spec": "entry"}, apply_core_extensions=lambda e, c: c, discover_generators=lambda: None,
            build_generator=lambda entry, overrides: given.update(overrides=overrides) or {"state": {}})
    lib = _module(monkeypatch, "vivarium_workbench.lib", composite_runs=NS())
    _module(monkeypatch, "vivarium_workbench", lib=lib)
    _module(monkeypatch, "v2ecoli.library")
    _module(monkeypatch, "v2ecoli.library.xarray_run", run_multigen_xarray=multigen, view_from_emit_paths=lambda p: p)
    monkeypatch.setattr(stores, "zarr_lineages", lambda p: [])
    con = sqlite3.connect(tmp_path / "runs.db")
    con.execute("CREATE TABLE runs_meta (run_id TEXT, manifest_json TEXT)")
    con.execute("INSERT INTO runs_meta VALUES ('r1', ?)", (json.dumps({"spec_id": "spec", "params": {"seed": 4, "n_steps": 600}, "n_steps": 600}),))
    con.commit()
    con.close()
    m.replay_workbench_run(NS(workbench_db=tmp_path / "runs.db", workbench_run="r1", out=tmp_path / "out", run=tmp_path / "s.zarr", code=None, cache_dir=None,
                              generation=generation, lineage=None))
    assert given["overrides"] == {"seed": 4} and (given["max_steps"], given["max_generations"]) == (600, generation)
    (r,) = Recorder.made
    assert r.rec.agent_id == cell and r.told == [("checked", 120 * generation - 60), ("divided", 120 * generation)]
    meta = json.loads((tmp_path / "out" / "meta.json").read_text())
    assert meta["replay"]["started_from"] == started and meta["replay"]["config"]["runner"]["params"] == {"seed": 4}
