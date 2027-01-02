"""Where a run's output ends, against the end its own records give.

"Divided" is written by the recorder, or by the lineage's runner, apart from the per-tick output. When the output
lost its end (a copy that stopped, a full disk, files removed) the two disagree, and the cut cycle must not be shown,
or averaged, as a whole one. Nothing is estimated here; two things that were both recorded are compared:

* an Explorer recording: the last time step in its ledger and the last one in its output;
* a lineage with a summary: a generation's final dry mass in the summary and the last dry mass in its output;
* a lineage without one: the mother's last dry mass and what her two daughters began with together (a division
  shares the mass out, it makes none).

The answer is ``{"state", "end_s", "why"}``: ``state`` is "complete", "cut" or "unchecked" (the records to compare
are not there), ``end_s`` the output's last time step on the generation's own clock. None: there is no output, or
nothing that says the generation divided.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

SAME = 1e-6             # relative: one number, written twice
#: relative: a daughter's first recorded step can come after one step of growth (about 0.05% at the fastest growth
#: recorded so far), so a mother this little lighter than her daughters is not called cut
SHARED = 1e-3


def is_cut(ends: "dict | None") -> bool:
    return bool(ends) and ends.get("state") == "cut"


def clock(s: float) -> str:
    m, r = divmod(int(round(s)), 60)
    return f"{m} min {r} s" if m else f"{r} s"


def _last(files) -> list:
    """The file holding the last time steps: the emitters number a cell's files by the steps written so far. All of
    them when they are named otherwise."""
    files = [Path(f) for f in files]
    return [max(files, key=lambda f: int(f.stem))] if files and all(f.stem.isdigit() for f in files) else files


def _first(files) -> list:
    files = [Path(f) for f in files]
    return [min(files, key=lambda f: int(f.stem))] if files and all(f.stem.isdigit() for f in files) else files


def _at(files, column: str, end: bool) -> "tuple | None":
    """(time, value) at the last (``end``) or first time step these files hold; the value None where not recorded."""
    import pyarrow.parquet as pq
    best = None
    for f in _last(files) if end else _first(files):
        have = set(pq.read_schema(f).names)
        if "global_time" not in have:
            continue
        t = pq.read_table(f, columns=["global_time"] + ([column] if column in have else []))
        if not t.num_rows:
            continue
        tt = np.asarray(t["global_time"].to_numpy(), dtype=float)
        i = int(tt.argmax() if end else tt.argmin())
        v = t[column][i].as_py() if column in have else None
        if best is None or (tt[i] > best[0] if end else tt[i] < best[0]):
            best = (float(tt[i]), None if v is None or not np.isfinite(v) else float(v))
    return best


def judge(end_s: float, mass: "float | None", recorded: "float | None", daughters: "list | None") -> dict:
    """One divided generation: its output's last dry mass against the summary's, else against its two daughters'."""
    out = {"state": "unchecked", "end_s": end_s, "why": "no second record of its end to compare with"}
    if mass is None:
        return dict(out, why="its output has no dry mass at its last time step to compare")
    if recorded is not None:
        same = abs(mass - recorded) <= SAME * abs(recorded)
        return dict(out, state="complete" if same else "cut",
                    why=f"the summary gives {recorded:.1f} fg dry mass at division; the output's last is {mass:.1f} fg")
    if daughters and len(daughters) == 2 and None not in daughters:
        both = sum(daughters)
        return dict(out, state="cut" if mass < both * (1 - SHARED) else "complete",
                    why=f"its two daughters began with {both:.1f} fg dry mass together; the output's last is {mass:.1f} fg")
    return out


def of_files(gens: list, files: dict, column: str) -> dict:
    """gen -> its ending, for the divided generations of a lineage kept as history files; ``files``: (generation,
    agent) -> its files."""
    out = {}
    for g in gens:
        n, agent = g.get("gen"), g.get("agent_id") or "0" * int(g.get("gen") or 0)
        mine = files.get((n, agent))
        if g.get("divided") is not True or not mine:
            continue
        end, start = _at(mine, column, True), _at(mine, column, False)
        if end is None:
            continue
        born = [_at(files[k], column, False) for k in ((n + 1, agent + "0"), (n + 1, agent + "1")) if k in files] \
            if g.get("final_dry_mass_recorded") is None else []
        out[n] = judge(end[0] - start[0], end[1], g.get("final_dry_mass_recorded"), [b[1] for b in born if b])
    return out


def of_table(gens: list, path, column: str) -> dict:
    """As ``of_files``, for a lineage kept as one distilled table."""
    import pyarrow.parquet as pq
    have = set(pq.read_schema(path).names)
    time = "global_time" if "global_time" in have else "time"
    if not {"generation", time} <= have:
        return {}
    t = pq.read_table(path, columns=["generation", time] + [c for c in ("agent_id", column) if c in have])
    gen = np.asarray(t["generation"].to_numpy(zero_copy_only=False), dtype=float)
    tt = np.asarray(t[time].to_numpy(zero_copy_only=False), dtype=float)
    agent = np.asarray(t["agent_id"].to_pylist(), dtype=object) if "agent_id" in have else None
    mass = np.asarray(t[column].to_numpy(zero_copy_only=False), dtype=float) if column in have else None

    def rows(n, a):
        return np.flatnonzero((gen == n) & (agent == a)) if agent is not None else np.flatnonzero(gen == n)

    def at(k):
        return None if mass is None or not np.isfinite(mass[k]) else float(mass[k])
    out = {}
    for g in gens:
        n, a = g.get("gen"), g.get("agent_id") or "0" * int(g.get("gen") or 0)
        mine = rows(n, a)
        if g.get("divided") is not True or not mine.size:
            continue
        last = mine[tt[mine].argmax()]
        born = [rows(n + 1, a + x) for x in "01"] if agent is not None else []
        out[n] = judge(float(tt[last] - tt[mine].min()), at(last), g.get("final_dry_mass_recorded"),
                       [at(b[tt[b].argmin()]) for b in born if b.size])
    return out


def of_run(run) -> "dict | None":
    """An Explorer recording: the last time step of its output against its ledger's. None also for
    output changed since it was first read (integrity.py): its pages refuse it, with the reason."""
    import pyarrow.parquet as pq

    from viva_wholecell_explorer.integrity import check_parquet
    m, recorded = run.meta, float(run.last_recorded)
    start = float(m.get("start_time_s") or 0.0)
    end = None
    try:
        if m.get("measurements") and (Path(run.dir) / m["measurements"]).is_file():
            names, values = run._measurements()
            end = float(values[:, names.index("global_time")].max()) if len(values) else None
        elif m.get("parquet_dir"):
            want = {f"generation={m.get('generation', 1)}"}
            if m.get("parquet_agent_id") is not None:
                want.add(f"agent_id={m['parquet_agent_id']}")
            group = Path(m["parquet_dir"])
            last = check_parquet(group, _last(f for f in group.glob("**/history/**/*.pq") if want <= set(f.parts)))
            ends = [pq.read_table(f, columns=["global_time"])["global_time"].to_numpy() for f in last]
            ends = [float(x.max()) for x in ends if len(x)]
            end = max(ends) if ends else None
    except (OSError, ValueError, KeyError):
        end = None
    if end is None:
        return None
    return {"state": "cut" if end < recorded - SAME * max(1.0, abs(recorded)) else "complete", "end_s": end - start,
            "why": f"the recording goes on to {clock(recorded - start)}"}
