"""Study 4, test 6: one short simulation, with the Explorer's recorder (on) or without it (off), its whole state read after every step.

    python observe.py <v2ecoli|viva-mgen|vEcoli> <on|off> <checkout> <build> <out folder> --seconds 600 --seed 0

Run with the model's own Python, from any folder. "on" calls the Explorer's own record_run; "off" builds and runs the cell with the same
calls to the model and imports nothing from the Explorer. Both are advanced one second at a time by the same code here, so the state can be
read at every step (the recorder itself asks for 60 s at a time).

Written: steps.jsonl.gz, one line per step: the time and a SHA-256 of every part of the state (the models' random numbers included);
counts.npz, the molecule counts at every step; planted.json, the same hashes at one step with one count raised by 1, for the control.
"""
import argparse
import gzip
import hashlib
import json
import os
import random
import sys
import time
from collections.abc import Mapping
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("model"), ap.add_argument("arm", choices=["on", "off"]), ap.add_argument("repo"), ap.add_argument("build"), ap.add_argument("out")
ap.add_argument("--seconds", type=int, default=600)
ap.add_argument("--seed", type=int, default=0)
a = ap.parse_args()
repo, build, out = Path(a.repo).resolve(), Path(a.build).resolve(), Path(a.out).resolve()
out.mkdir(parents=True)
run_dir = out / "run"                 # the same name in both arms: a run's name can end up in its state
PLANT_AT = random.Random(20270110).randint(1, a.seconds)
opaque, skipped = set(), set()
# Python's and numpy's shared generators start at random in every new process, and no model sets them. Both arms start them at the same
# value, before anything is imported or built, so that a recorder that draws from them shows as a difference.
random.seed(a.seed), np.random.seed(a.seed)


def sha(*parts):
    h = hashlib.sha256()
    for p in parts:
        h.update(p if isinstance(p, bytes) else str(p).encode())
        h.update(b"\0")
    return h.hexdigest()[:24]


def one(x, path):
    """A value as bytes that are equal only if the value is, to the last bit."""
    if x is None or isinstance(x, (bool, int, str, bytes)):
        return f"{type(x).__name__}:{x!r}".encode()
    if isinstance(x, float):
        return b"float:" + np.float64(x).tobytes()
    if isinstance(x, np.generic):
        return f"{x.dtype}:".encode() + x.tobytes()
    if isinstance(x, np.ndarray):
        if x.dtype.hasobject:
            return b"array:" + b"|".join(one(y, path) for y in x.ravel().tolist())
        if x.dtype.names:             # field by field: the padding between fields holds no data
            return f"{x.shape}:".encode() + b"|".join(n.encode() + one(x[n], path) for n in x.dtype.names)
        return f"{x.dtype.str}{x.shape}:".encode() + np.ascontiguousarray(x).tobytes()
    if isinstance(x, (list, tuple)):
        return type(x).__name__.encode() + b"(" + b"|".join(one(y, path) for y in x) + b")"
    if isinstance(x, (set, frozenset)):
        return b"set(" + b"|".join(sorted(one(y, path) for y in x)) + b")"
    if isinstance(x, Mapping):
        return b"{" + b"|".join(one(str(k), path) + one(v, path) for k, v in sorted(x.items(), key=lambda kv: str(kv[0]))) + b"}"
    if hasattr(x, "magnitude") and hasattr(x, "units"):
        return b"quantity:" + one(x.magnitude, path) + str(x.units).encode()
    if hasattr(x, "asNumber") and hasattr(x, "strUnit"):
        return b"quantity:" + one(x.asNumber(), path) + x.strUnit().encode()
    if isinstance(x, (np.random.RandomState, np.random.Generator, random.Random)):
        return b"generator:" + one(x.get_state() if isinstance(x, np.random.RandomState) else x.bit_generator.state
                                   if isinstance(x, np.random.Generator) else x.getstate(), path)
    opaque.add(f"{'/'.join(path)} ({type(x).__name__})")       # listed in info.json, so that nothing is left out unseen
    held = {k: v for k, v in getattr(x, "__dict__", {}).items() if isinstance(v, (np.random.RandomState, np.random.Generator, random.Random))}
    return f"opaque:{type(x).__name__}:".encode() + one(held, path)          # a process object: of it, only its random numbers are read


def rng_of(inst, path, parts):
    for k, v in sorted(vars(inst).items()):
        if isinstance(v, np.random.RandomState):
            parts["random numbers:" + "/".join(path) + "." + k] = sha(one(v.get_state(), path))
        elif isinstance(v, np.random.Generator):
            parts["random numbers:" + "/".join(path) + "." + k] = sha(one(v.bit_generator.state, path))
        elif isinstance(v, random.Random):
            parts["random numbers:" + "/".join(path) + "." + k] = sha(one(v.getstate(), path))


def walk(x, path, parts):
    if isinstance(x, Mapping):
        if "instance" in x:           # a process: not state, but the random numbers it holds are
            skipped.add("/".join(path))
            return rng_of(x["instance"], path, parts) if hasattr(x["instance"], "__dict__") else None
        if any(isinstance(v, (Mapping, np.ndarray)) for v in x.values()):
            for k, v in x.items():
                walk(v, path + (str(k),), parts)
            return None
    parts["/".join(path)] = sha(one(x, path))
    return None


def parts_of(state, extra=()):
    parts = {}
    walk(state, (), parts)
    for path, inst in extra:          # vivarium-core keeps its processes apart from its state
        skipped.add("/".join(path))
        rng_of(inst, path, parts)
    parts["random numbers:numpy"] = sha(one(np.random.get_state(), ()))
    parts["random numbers:python"] = sha(one(random.getstate(), ()))
    return parts


class Observer:
    def __init__(self, read, counts, plant):
        self.read, self.counts, self.plant = read, counts, plant
        self.fh = gzip.open(out / "steps.jsonl.gz", "wt")
        self.n, self.rows, self.t0 = 0, [], time.time()

    def look(self):
        t, state, extra = self.read()
        self.fh.write(json.dumps({"step": self.n, "time": t, "parts": parts_of(state, extra)}) + "\n")
        c = self.counts(state)
        self.rows.append(dict(c) if isinstance(c, dict) else np.array(c))
        if self.n == PLANT_AT:
            what, planted = self.plant(state)
            (out / "planted.json").write_text(json.dumps({"step": self.n, "what": what, "parts": parts_of(planted, extra)}))
        self.n += 1

    def steps(self, advance, seconds):
        if self.n == 0:
            if a.model == "v2ecoli":     # the model means to seed this generator but leaves it random (plan.yaml, recorder.same_start)
                self.read()[1]["agents"]["0"]["allocator_rng"].seed(a.seed)
            self.look()               # the state before the first step
        assert float(seconds).is_integer(), seconds
        for _ in range(int(seconds)):
            advance(1.0)
            self.look()

    def close(self):
        self.fh.close()
        names = []
        if isinstance(self.rows[0], dict):       # viva-mgen: molecules come and go, so each is kept by name; NaN where it is not there
            names = sorted(set().union(*self.rows))
            self.rows = [np.array([r.get(n, np.nan) for n in names]) for r in self.rows]
        np.savez_compressed(out / "counts.npz", counts=np.stack(self.rows), names=np.array(names, dtype=str))


def replaced(state, path, value):
    """A copy of the state with one value replaced; the state itself is left alone."""
    new = dict(state)
    new[path[0]] = value if len(path) == 1 else replaced(state[path[0]], path[1:], value)
    return new


def bulk_plus_one(state):
    bulk = state["agents"]["0"]["bulk"].copy()
    i = random.Random(20270110).choice(np.flatnonzero(bulk["count"]).tolist())
    bulk["count"][i] += 1
    return f"agents/0/bulk: {bulk['id'][i]} +1", replaced(state, ("agents", "0", "bulk"), bulk)


def watch(cls, name, make):
    """Every outermost call of cls.name(seconds) is made one second at a time, and looked at after each."""
    orig, st = getattr(cls, name), {"obs": None, "busy": False}

    def run(self, interval, *x, **k):
        if st["busy"]:
            return orig(self, interval, *x, **k)
        st["busy"] = True
        try:
            st["obs"] = st["obs"] or make(self)
            st["obs"].steps(lambda s: orig(self, s, *x, **k), interval)
        finally:
            st["busy"] = False

    setattr(cls, name, run)
    return st


if a.model == "v2ecoli":
    import v2ecoli as package
    from process_bigraph import Composite
    st = watch(Composite, "run", lambda c: Observer(lambda: (float(c.state["global_time"]), c.state, ()),
                                                    lambda s: s["agents"]["0"]["bulk"]["count"], bulk_plus_one))
    if a.arm == "on":
        from viva_wholecell_explorer.ledger import record_run
        record_run(build, run_dir, duration=a.seconds, seed=a.seed)
    else:
        from v2ecoli import build_composite
        from v2ecoli.composites._helpers import parquet_emitter
        from v2ecoli.core import cache_fixed_media
        run_dir.mkdir()
        media = cache_fixed_media(str(build))
        with parquet_emitter(out_dir=str(run_dir / "parquet"), experiment_id="run", lineage_seed=a.seed, generation=1, agent_id="1") as emit:
            comp = build_composite("ecoli_baseline", cache_dir=str(build), seed=a.seed, **({"media": media} if media else {}))
            emit.bind(comp)
            for s in range(0, a.seconds, 60):
                comp.run(min(60, a.seconds - s))
elif a.model == "viva-mgen":
    os.environ["VIVA_MGEN_DATASETS"] = str(build)
    import viva_mgen as package
    from process_bigraph import Composite

    def amounts(s):
        got = {}
        for g, group in s["cell"].items():
            for k, v in (group.items() if isinstance(group, Mapping) else ()):
                got.update({f"{g}/{k}/{j}": x for j, x in v.items()} if isinstance(v, Mapping) else {f"{g}/{k}": v})
        return {k: float(v) for k, v in got.items() if isinstance(v, (int, float))}

    def one_more(s):
        at = [(g, k, j) for g in sorted(s["cell"]) if isinstance(s["cell"][g], Mapping) for k in sorted(s["cell"][g])
              if isinstance(s["cell"][g][k], Mapping) for j in sorted(s["cell"][g][k]) if isinstance(s["cell"][g][k][j], float) and s["cell"][g][k][j] > 0]
        g, k, j = random.Random(20270110).choice(at)
        return f"cell/{g}/{k}: {j} +1", replaced(s, ("cell", g, k, j), s["cell"][g][k][j] + 1)

    st = watch(Composite, "run", lambda c: Observer(lambda: (float(c.state.get("global_time", 0.0)), c.state, ()),
                                                    amounts, one_more))
    if a.arm == "on":
        from viva_wholecell_explorer.ledger_mgen import record_run
        record_run(repo, build, run_dir, a.seconds, seed=a.seed)
    else:
        from viva_mgen.composites import build_mgen
        from viva_mgen.core import build_core
        core = build_core()
        doc = build_mgen(core, interval=1.0, seed=a.seed)
        doc.pop("emitter", None)
        comp = Composite({"state": doc}, core=core)
        for s in range(0, a.seconds, 60):
            comp.run(min(60, a.seconds - s))
else:
    import ecoli as package
    from ecoli.experiments.ecoli_master_sim import CONFIG_DIR_PATH, EcoliSim
    from ecoli.library.schema import not_a_process
    from vivarium.core.engine import Engine

    def processes(tree, path=()):
        for k, v in (tree or {}).items():
            yield from processes(v, path + (str(k),)) if isinstance(v, Mapping) else [(path + (str(k),), v)]

    st = watch(Engine, "update", lambda e: Observer(
        lambda: (float(e.global_time), e.state.get_value(condition=not_a_process), [*processes(e.processes), *processes(e.steps)]),
        lambda s: s["agents"]["0"]["bulk"]["count"], bulk_plus_one))
    if a.arm == "on":
        from viva_wholecell_explorer.ledger_vecoli import record_run
        record_run(repo, build, run_dir, duration=a.seconds, seed=a.seed)
    else:
        run_dir.mkdir()
        os.chdir(run_dir)
        sim = EcoliSim.from_file(CONFIG_DIR_PATH + "default.json")
        for key, value in {"sim_data_path": str(build / "simData.cPickle"), "seed": a.seed, "max_duration": float(a.seconds), "emitter": "parquet",
                           "emitter_arg": {"out_dir": str(run_dir / "parquet")}, "experiment_id": "run",
                           "daughter_outdir": str(run_dir / "daughters")}.items():
            setattr(sim, key, value)
            sim.config[key] = value
        sim.build_ecoli()
        sim.run()

assert Path(next(iter(package.__path__))).resolve().is_relative_to(repo), f"{package.__path__} is not in {repo}"
explorer = sorted(m for m in sys.modules if m.startswith("viva_wholecell_explorer"))
assert bool(explorer) == (a.arm == "on"), explorer
obs = st["obs"]
obs.close()
(out / "info.json").write_text(json.dumps({
    "model": a.model, "arm": a.arm, "seconds": a.seconds, "seed": a.seed, "states_read": obs.n, "wall_s_simulating": round(time.time() - obs.t0, 1),
    "explorer_modules": explorer, "not_state_processes": sorted(skipped), "opaque": sorted(opaque)}, indent=1))
print(a.model, a.arm, "states read:", obs.n, "wall", round(time.time() - obs.t0), "s; opaque:", len(opaque), flush=True)
