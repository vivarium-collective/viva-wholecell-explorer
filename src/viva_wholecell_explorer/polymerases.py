"""Which transcription unit each RNA polymerase is on, worked out from what any run records.

A run lists its polymerases at each tick (an id, a position, a chromosome copy) and counts each unit's initiations, but
does not say which unit a polymerase is transcribing. A polymerase is first listed at the tick it starts, as far past its
unit's start as it goes in one step: so a new one is on a unit that fired at that tick, in that unit's direction, at one
of the few distances polymerases have in that run. It stays on that unit for as long as it is listed. Its copy at the
start is the gene copy that fired.

Nothing is guessed: a polymerase that fits several units is on none here, and neither is one there from birth (it started
in the mother cell) or one first listed after a tick whose list was not complete. A run whose new polymerases do not fit
its initiations (ticks left out of its output, another build of the model) gives no answer at all.
"""
from __future__ import annotations

import threading

import numpy as np

from viva_wholecell_explorer import run_view

#: no polymerase goes this far (nt) in its first tick: what is looked through for a start
REACH = 400
#: the share of a run's new polymerases that must fit an initiation for the run's records to be what this reads
FIT = 0.99

_FOUND: dict = {}                  # run name -> what ``of_run`` made of it
_LOCK = threading.Lock()


def follow(off, ids, coord, fired, start, sign, whole) -> "dict | None":
    """``off``: where each tick's polymerases begin in ``ids`` and ``coord`` (and end: one more); ``fired``: per tick, how many
    transcripts each unit started; ``start``, ``sign``: each unit's start and direction (1, -1); ``whole``: whether each
    tick's list is complete. {"unit": the unit of each listed polymerase (-1: not known), "first": where in the lists
    each one whose unit is known is listed first, "fit": the share of new ones that fit}; None when too few do."""
    ids, coord, whole = np.asarray(ids), np.asarray(coord), np.asarray(whole, bool)
    row = np.repeat(np.arange(len(off) - 1), np.diff(off))
    if not len(ids):
        return None
    _, first, back = np.unique(ids, return_index=True, return_inverse=True)
    unit = np.full(len(first), -1, np.int32)
    born = row[0]                                        # the first tick with a list: those there from before it
    new: dict = {}
    for k, at in enumerate(first):
        r = row[at]
        if r > born and whole[r] and whole[r - 1]:
            new.setdefault(int(r), []).append(k)
    steps, seen, tried, fitted = [], {}, 0, 0
    for r, ks in new.items():
        n = np.asarray(fired[r])
        us = np.flatnonzero(n > 0)
        d = (coord[first[ks]][:, None] - start[us][None]) * sign[us][None]
        can = (d >= 0) & (d <= REACH)
        tried, fitted = tried + len(ks), fitted + int(can.any(axis=1).sum())
        for x in d[can.sum(axis=1) == 1][can[can.sum(axis=1) == 1]]:
            seen[int(x)] = seen.get(int(x), 0) + 1
        steps.append((np.asarray(ks), us, n[us].astype(int), d, can))
    if not tried or fitted < FIT * tried:
        return None
    # the distances polymerases have after their first tick in this run: those of the ones that fit a single unit
    usual = [x for x, n in seen.items() if n >= max(2, 1e-3 * sum(seen.values()))]
    for ks, us, left, d, can in steps:
        todo = np.ones(len(ks), bool)

        def settle(can, left=left, todo=todo, ks=ks, us=us):
            """Those that fit one unit are on it; a unit all of whose initiations are taken is no longer open."""
            more = True
            while more:
                more = False
                open_ = can & (left > 0)
                for a in np.flatnonzero(todo & (open_.sum(axis=1) == 1)):
                    b = int(np.flatnonzero(open_[a])[0])
                    if left[b] > 0:
                        unit[ks[a]], todo[a], more = us[b], False, True
                        left[b] -= 1
        near = can & np.isin(d, usual)
        settle(np.where(near.any(axis=1)[:, None], near, can))
    return {"unit": unit[back], "first": first[unit >= 0], "fit": fitted / tried}


def of_run(h, run, chrom: dict) -> "dict | None":
    """``follow`` for a run, kept: {"rows": tick time -> (from, to) in "unit", "unit", "starts": unit -> {tick time: {copy:
    initiations}}}; None when the model declares no such records, the run lacks them, or they do not fit."""
    x = next((x for x in chrom.get("layers") or [] if x.get("id") and x.get("initiations")), None)
    if x is None or getattr(h, "regulation", None) is None or not h._same_layout(run):
        return None
    with _LOCK:
        if run.name in _FOUND:
            return _FOUND[run.name]
    out = _read(h, run, x)
    with _LOCK:
        _FOUND[run.name] = out
    return out


def _read(h, run, x: dict) -> "dict | None":
    cols = [x["id"], x["coordinate"], x["domain"], x["initiations"]]
    t = run_view.history_table(run, ["global_time", *cols])
    if not all(c in t.column_names for c in cols) or not len(t):
        return None

    def lists(c):
        a = t[c].combine_chunks()
        if not hasattr(a, "offsets"):
            return None
        o = a.offsets.to_numpy()
        return a.flatten().to_numpy(zero_copy_only=False), np.concatenate([[0], np.cumsum(np.diff(o) * ~np.asarray(a.is_null()))])
    got = [lists(c) for c in cols]
    tus = (h.regulation() or {}).get("tus") or []
    if any(g is None for g in got) or not tus:
        return None
    (ids, off), (coord, o2), (dom, o3), (fired, o4) = got
    n4 = np.diff(o4)
    if not (np.array_equal(off, o2) and np.array_equal(off, o3)) or not np.isin(n4, (0, len(tus))).all():
        return None                                      # lists that do not line up, or another model's units
    none = np.zeros(len(tus), int)
    per_tick = [fired[o4[r]:o4[r + 1]] if n4[r] else none for r in range(len(n4))]
    sizes = np.diff(off)
    whole = (n4 > 0) & (sizes > 0)
    f = follow(off, ids, coord, per_tick, np.array([u["coordinate"] for u in tus]),
               np.array([1 if u["forward"] else -1 for u in tus]), whole)
    if f is None:
        return None
    times = [float(v) for v in t["global_time"].to_numpy()]
    row = np.repeat(np.arange(len(sizes)), sizes)
    starts: dict = {}
    for k in f["first"]:
        at = starts.setdefault(int(f["unit"][k]), {}).setdefault(times[row[k]], {})
        at[int(dom[k])] = at.get(int(dom[k]), 0) + 1
    return {"rows": {t: (int(off[r]), int(off[r + 1])) for r, t in enumerate(times)}, "unit": f["unit"], "starts": starts}


def units_at(found: "dict | None", t: float, n: int) -> "list | None":
    """The unit of each of the ``n`` polymerases listed at a tick, None for one not known; None when none is."""
    a, b = (found or {}).get("rows", {}).get(float(t), (0, 0))
    if not n or b - a != n:
        return None
    return [int(u) if u >= 0 else None for u in found["unit"][a:b]]


def starts_of(found: "dict | None", unit: int, times) -> "dict | None":
    """{player tick: [[chromosome copy, transcripts started on it], ...]} of one unit; None when not known for the run."""
    if found is None:
        return None
    at = found["starts"].get(int(unit)) or {}
    return {str(i): [[d, n] for d, n in sorted(at[float(t)].items())] for i, t in enumerate(times) if float(t) in at}
