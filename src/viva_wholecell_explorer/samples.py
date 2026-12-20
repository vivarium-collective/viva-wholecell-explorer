"""One value per molecule for one sample (a seed's lineage, or one run), made the way a comparison asks.

A comparison fixes how every sample's value is made, so all variants are measured alike:

* ``at``: ``mean`` (the average over each generation's ticks), ``birth`` (its first recorded tick) or
  ``division`` (its last);
* ``per``: ``cell`` (molecules per cell) or ``um3`` (per µm³: each tick's count by that tick's volume, from the
  quantity the model's whole-cell spec names ``volume``, only when it is recorded in fL = µm³);
* ``first_gen`` / ``last_gen``: the generations used (a window that leaves out a start-up transient);
* ``incomplete``: whether a generation whose division is not recorded counts too (by default not: the last one,
  cut off when the run stopped, would weigh as much as a whole one).

Only the followed cell of each generation is read (not the daughter stubs written after a division), and
each generation weighs the same. What a sample did not record is absent from its values, never 0.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

AT = ("mean", "birth", "division")
PER = ("cell", "um3")
DEFAULT = {"at": "mean", "per": "cell", "first_gen": None, "last_gen": None, "incomplete": False}


class NotRecorded(ValueError):
    """The sample did not record what the settings need (molecule counts, or the cell's volume)."""


def settings(d: "dict | None") -> dict:
    """The value settings, checked; anything not given takes its default."""
    s = dict(DEFAULT, **{k: v for k, v in (d or {}).items() if k in DEFAULT and v not in ("", None)})
    if s["at"] not in AT:
        raise ValueError(f"'at' must be one of {', '.join(AT)}")
    if s["per"] not in PER:
        raise ValueError(f"'per' must be one of {', '.join(PER)}")
    s["incomplete"] = s["incomplete"] in (True, 1, "1", "true")
    for k in ("first_gen", "last_gen"):
        if s[k] is not None:
            try:
                s[k] = int(s[k])
            except (TypeError, ValueError):
                raise ValueError(f"{k} must be a whole number") from None
    if s["first_gen"] is not None and s["last_gen"] is not None and s["first_gen"] > s["last_gen"]:
        raise ValueError("first_gen is after last_gen")
    return s


def describe(s: dict, runs: bool = False) -> str:
    """The settings in words, for a methods line; ``runs``: every sample is a single run, so one generation each."""
    what = {"mean": "mean count over each generation", "birth": "count at birth (first recorded time point)",
            "division": "count at division (last recorded time point)"}[s["at"]]
    if s["per"] == "um3":
        what = what.replace("count", "concentration (molecules/µm³: each time step's count by its volume)", 1)
    if runs:
        return what.replace("each generation", "the run")
    whole = "" if s.get("incomplete") else "complete "
    gens = (f"all {whole}generations" if s["first_gen"] is None and s["last_gen"] is None else
            f"{whole}generations {s['first_gen'] if s['first_gen'] is not None else 'first'}"
            f"–{s['last_gen'] if s['last_gen'] is not None else 'last'}")
    return f"{what}, then averaged over {gens}, each weighing the same"


def describe_brief(s: dict, runs: bool = False) -> str:
    """The settings in a few words, for a methods table."""
    what = {"mean": "Mean count per generation", "birth": "Count at birth", "division": "Count at division"}[s["at"]]
    if s["per"] == "um3":
        what = {"mean": "Mean concentration per generation", "birth": "Concentration at birth",
                "division": "Concentration at division"}[s["at"]] + " (molecules/µm³)"
    if runs:
        return what.replace("per generation", "over the run")
    whole = "" if s.get("incomplete") else "complete "
    gens = (f"all {whole}generations" if s["first_gen"] is None and s["last_gen"] is None else
            f"{whole}generations {s['first_gen'] if s['first_gen'] is not None else 'first'}"
            f"–{s['last_gen'] if s['last_gen'] is not None else 'last'}")
    return f"{what}, averaged over {gens} (equal weight)"


def volume_column(spec: "dict | None") -> "tuple | None":
    """(recorded column, unit) of the quantity a whole-cell spec names ``volume``, or None."""
    for p in (spec or {}).get("panels") or []:
        for x in p.get("series") or []:
            if x.get("key") == "volume" and x.get("column"):
                return x["column"], p.get("unit", "")
    for x in (spec or {}).get("extra") or []:
        if x.get("key") == "volume" and x.get("column"):
            return x["column"], x.get("unit", "")
    return None


def _pick(arr: np.ndarray, at: str) -> np.ndarray:
    """ticks × species -> one row: the mean, the first tick or the last."""
    return arr.mean(axis=0) if at == "mean" else arr[0] if at == "birth" else arr[-1]


def _window(meta: dict, s: dict) -> list:
    return [x for x in meta["gens"] if (s["first_gen"] is None or x["gen"] >= s["first_gen"])
            and (s["last_gen"] is None or x["gen"] <= s["last_gen"])]


def _gens(meta: dict, s: dict) -> list:
    """The generations used: those in the window whose division is recorded. One cut off when the run stopped
    would weigh as much as a whole one, so it is left out unless ``incomplete`` asks for it."""
    g = _window(meta, s)
    if not g:
        raise NotRecorded("no recorded generation in the window asked for")
    if s.get("incomplete"):
        return g
    whole = [x for x in g if x.get("divided") is True]
    if not whole:
        raise NotRecorded("no complete generation in the window (division not recorded); "
                          "select 'include incomplete generations' to use it")
    return whole


def records_volume(lineage, volume: "tuple | None") -> bool:
    """Whether a lineage kept the volume its model declares, in fL, so its concentrations can be made."""
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.integrity import check_parquet
    from viva_wholecell_explorer.lineages import history_files, lineage_meta
    if volume is None or volume[1] not in ("fL", "µm³"):
        return False
    path = Path(lineage) / "distilled.pq"
    if (lineage_meta(lineage) or {}).get("kept") == "distilled":
        files = check_parquet(lineage, [path]) if path.exists() else []
    else:
        files = check_parquet(lineage, history_files(lineage)[:1])
    return bool(files) and volume[0] in pq.read_schema(files[0]).names


def incomplete_gens(lineage, s: dict) -> list:
    """The numbers of the generations in the window left out because their division is not recorded."""
    from viva_wholecell_explorer.lineages import lineage_meta
    meta = None if s.get("incomplete") else lineage_meta(lineage)
    return [x["gen"] for x in _window(meta, s) if x.get("divided") is not True] if meta else []


def lineage_values(lineage, s: dict, volume: "tuple | None" = None) -> dict:
    """species id -> value for one lineage, under settings ``s`` (``settings``). ``volume``: the model's
    (column, unit) for per-µm³ values. Raises NotRecorded when the lineage cannot give what is asked."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.integrity import check_parquet
    from viva_wholecell_explorer.lineages import bulk_ids, history_files, lineage_meta
    from viva_wholecell_explorer.run_view import column_species
    meta = lineage_meta(lineage)
    if meta is None:
        raise NotRecorded("not a lineage")
    vcol = None
    if s["per"] == "um3":
        if volume is None:
            raise NotRecorded("its model's whole-cell spec names no volume")
        if volume[1] not in ("fL", "µm³"):
            raise NotRecorded(f"its volume is recorded in {volume[1] or 'an undeclared unit'}, not fL")
        vcol = volume[0]
    gens = _gens(meta, s)
    per_gen = []
    if meta["kept"] == "full history":
        ids = None
        for g in gens:
            rows = []
            for f in check_parquet(lineage, history_files(lineage, g["gen"], g.get("agent_id"))):
                have = set(pq.read_schema(f).names)
                if vcol is not None and vcol not in have:
                    raise NotRecorded(f"generation {g['gen']} recorded no volume")
                cols = ["global_time", "bulk__count"] + ([vcol] if vcol else [])
                t = pq.read_table(f, columns=[c for c in cols if c in have])
                if ids is None:
                    ids = bulk_ids(f) or []
                c = t["bulk__count"].combine_chunks()
                if not len(c):
                    continue
                arr = c.values.to_numpy(zero_copy_only=False).reshape(len(c), -1).astype(float)
                if vcol:
                    v = np.asarray(t[vcol].to_numpy(zero_copy_only=False), dtype=float)
                    ok = np.isfinite(v) & (v > 0)
                    arr, v = arr[ok], v[ok]
                    arr = arr / v[:, None]
                tt = (np.asarray(t["global_time"].to_numpy(), dtype=float) if "global_time" in t.column_names
                      else np.arange(len(c), dtype=float))
                rows.append((tt[:len(arr)] if not vcol else tt[ok], arr))
            if rows:
                tt = np.concatenate([r[0] for r in rows])
                arr = np.vstack([r[1] for r in rows])[np.argsort(tt, kind="stable")]
                if len(arr):
                    per_gen.append(_pick(arr, s["at"]))
        if ids is None or not per_gen:
            raise NotRecorded("no molecule counts in the generations asked for")
        m = np.mean(per_gen, axis=0)
        return {sp: float(m[i]) for i, sp in enumerate(ids)}
    if meta["kept"] == "distilled":
        sp = column_species(lineage)
        path = Path(lineage) / "distilled.pq"
        if not sp or not path.exists():
            raise NotRecorded("its distilled table names no molecule counts")
        check_parquet(lineage, [path])
        have = set(pq.read_schema(path).names)
        cols = [c for c in sp if c in have]
        if vcol is not None and vcol not in have:
            raise NotRecorded("its distilled table kept no volume")
        clock = "global_time" if "global_time" in have else "time" if "time" in have else None
        extra = ["agent_id"] if "agent_id" in have else []
        t = pq.read_table(path, columns=["generation"] + extra + ([clock] if clock else []) + cols
                          + ([vcol] if vcol else []))
        vals = {c: [] for c in cols}
        for g in gens:
            sub = t.filter(pc.equal(t["generation"], g["gen"]))
            if g.get("agent_id") and "agent_id" in t.column_names:
                mine = sub.filter(pc.equal(sub["agent_id"], g["agent_id"]))
                sub = mine if mine.num_rows else sub
            if clock:
                sub = sub.sort_by(clock)
            if not sub.num_rows:
                continue
            v = np.asarray(sub[vcol].to_numpy(zero_copy_only=False), dtype=float) if vcol else None
            for c in cols:
                x = np.asarray(sub[c].to_numpy(zero_copy_only=False), dtype=float)
                ok = np.isfinite(x) & (np.isfinite(v) & (v > 0) if vcol else True)
                x = x[ok] / (v[ok] if vcol else 1.0)
                if x.size:
                    vals[c].append(_pick(x[:, None], s["at"])[0])
        out = {sp[c]: float(np.mean(v)) for c, v in vals.items() if v}
        if not out:
            raise NotRecorded("no molecule counts in the generations asked for")
        return out
    raise NotRecorded(f"it kept {meta['kept'] or 'no history'}, not molecule counts")


TRAJ_BINS = 40


def _bin(frac: np.ndarray, arr: np.ndarray, bins: int) -> np.ndarray:
    """ticks × species -> bins × species: each species' mean over the ticks recorded in each slice of the cycle;
    NaN where no tick of it was recorded there (a tick it did not record counts for nothing, not as 0)."""
    idx = np.clip((frac * bins).astype(int), 0, bins - 1)
    seen = np.isfinite(arr)
    tot, n = np.zeros((bins, arr.shape[1])), np.zeros((bins, arr.shape[1]))
    np.add.at(tot, idx, np.where(seen, arr, 0.0))
    np.add.at(n, idx, seen.astype(float))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, tot / np.where(n > 0, n, 1.0), np.nan)


def _frac(tt: np.ndarray) -> np.ndarray:
    span = float(tt.max() - tt.min()) if len(tt) else 0.0
    return (tt - tt.min()) / span if span > 0 else np.zeros(len(tt))


def lineage_trajectories(lineage, s: dict, volume: "tuple | None" = None, bins: int = TRAJ_BINS) -> tuple:
    """(species ids, bins × species): each molecule through the cell cycle -- its value in each of ``bins``
    equal slices of a generation, from birth (0) to division (1), averaged over the generations ``s`` asks for.
    Per cell or per µm³ as ``s`` says; the point in the cycle (``s["at"]``) does not apply."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.integrity import check_parquet
    from viva_wholecell_explorer.lineages import bulk_ids, history_files, lineage_meta
    from viva_wholecell_explorer.run_view import column_species
    meta = lineage_meta(lineage)
    if meta is None:
        raise NotRecorded("not a lineage")
    vcol = None
    if s["per"] == "um3":
        if volume is None or volume[1] not in ("fL", "µm³"):
            raise NotRecorded("its volume is not recorded in fL")
        vcol = volume[0]
    per_gen, ids = [], None
    if meta["kept"] == "full history":
        for g in _gens(meta, s):
            tts, arrs = [], []
            for f in check_parquet(lineage, history_files(lineage, g["gen"], g.get("agent_id"))):
                have = set(pq.read_schema(f).names)
                if vcol is not None and vcol not in have:
                    raise NotRecorded(f"generation {g['gen']} recorded no volume")
                t = pq.read_table(f, columns=[c for c in ["global_time", "bulk__count"] + ([vcol] if vcol else []) if c in have])
                if ids is None:
                    ids = bulk_ids(f) or []
                c = t["bulk__count"].combine_chunks()
                if not len(c):
                    continue
                arr = c.values.to_numpy(zero_copy_only=False).reshape(len(c), -1).astype(float)
                tt = (np.asarray(t["global_time"].to_numpy(), dtype=float) if "global_time" in t.column_names
                      else np.arange(len(c), dtype=float))
                if vcol:
                    v = np.asarray(t[vcol].to_numpy(zero_copy_only=False), dtype=float)
                    ok = np.isfinite(v) & (v > 0)
                    arr, tt = arr[ok] / v[ok][:, None], tt[ok]
                tts.append(tt), arrs.append(arr)
            if arrs:
                tt = np.concatenate(tts)
                per_gen.append(_bin(_frac(tt), np.vstack(arrs), bins))
    elif meta["kept"] == "distilled":
        sp = column_species(lineage)
        path = Path(lineage) / "distilled.pq"
        if not sp or not path.exists():
            raise NotRecorded("its distilled table names no molecule counts")
        check_parquet(lineage, [path])
        have = set(pq.read_schema(path).names)
        cols = [c for c in sp if c in have]
        clock = "global_time" if "global_time" in have else "time" if "time" in have else None
        if clock is None or (vcol is not None and vcol not in have):
            raise NotRecorded("its distilled table kept no clock" if clock is None else "its distilled table kept no volume")
        extra = ["agent_id"] if "agent_id" in have else []
        t = pq.read_table(path, columns=["generation", clock] + extra + cols + ([vcol] if vcol else []))
        ids = [sp[c] for c in cols]
        for g in _gens(meta, s):
            sub = t.filter(pc.equal(t["generation"], g["gen"]))
            if g.get("agent_id") and "agent_id" in t.column_names:
                mine = sub.filter(pc.equal(sub["agent_id"], g["agent_id"]))
                sub = mine if mine.num_rows else sub
            if not sub.num_rows:
                continue
            arr = np.column_stack([np.asarray(sub[c].to_numpy(zero_copy_only=False), dtype=float) for c in cols])
            tt = np.asarray(sub[clock].to_numpy(zero_copy_only=False), dtype=float)
            if vcol:
                v = np.asarray(sub[vcol].to_numpy(zero_copy_only=False), dtype=float)
                ok = np.isfinite(v) & (v > 0)
                arr, tt = arr[ok] / v[ok][:, None], tt[ok]
            per_gen.append(_bin(_frac(tt), arr, bins))
    else:
        raise NotRecorded(f"it kept {meta['kept'] or 'no history'}, not molecule counts")
    if not per_gen or not ids:
        raise NotRecorded("no molecule counts in the generations asked for")
    with np.errstate(invalid="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)       # a slice no generation reached stays NaN
            return ids, np.nanmean(np.stack(per_gen), axis=0)


def _run_column(run, column: str) -> tuple:
    """(times, values) of one recorded column of a run, from its own output; (None, None) without it."""
    from viva_wholecell_explorer import run_view
    t = None
    try:
        if getattr(run, "meta", None) is not None and run_view.CellSeries.available(run):
            t = run_view.history_table(run, ["global_time", column])
    except (OSError, KeyError, TypeError):         # no history on this machine: its measurements table, if any
        t = None
    if (t is None or column not in t.column_names) and getattr(run, "_read_measurements", None) is not None:
        try:
            t = run._read_measurements([column])
        except (OSError, KeyError, TypeError):
            t = None
    if t is None or column not in t.column_names or "global_time" not in t.column_names:
        return None, None
    return tuple(np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=float) for c in ("global_time", column))


def run_volume(run, volume: "tuple | None") -> "np.ndarray | None":
    """The cell's volume (fL = µm³) at each tick this run's counts are given at, NaN where it was not recorded; None
    when the run did not keep it. A recording gives its counts with their times: each is matched to the volume
    recorded at that very time, never to a neighbour. A run without times gives both from the same table."""
    if volume is None or volume[1] not in ("fL", "µm³"):
        return None
    vt, v = _run_column(run, volume[0])
    if v is None:
        return None
    times = getattr(run, "times", None)
    if times is not None and len(times):
        at = dict(zip(np.round(vt, 6).tolist(), v.tolist()))
        v = np.array([at.get(t, np.nan) for t in np.round(np.asarray(times, dtype=float), 6).tolist()])
    v = np.where(np.isfinite(v) & (v > 0), v, np.nan)
    return v if np.isfinite(v).any() else None


def _need_volume(run, s: dict, volume) -> "np.ndarray | None":
    if s["per"] != "um3":
        return None
    v = run_volume(run, volume)
    if v is None:
        raise NotRecorded("it recorded no cell volume, so no concentration; compare it by count per cell")
    return v


def run_trajectories(run, s: dict, bins: int = TRAJ_BINS, volume: "tuple | None" = None) -> tuple:
    """As lineage_trajectories, for one run (one generation, ticks evenly spread through it)."""
    vol = _need_volume(run, s, volume)

    def per(arr):                                 # ticks × species, as counts or concentrations
        if vol is None:
            return arr
        if len(vol) != len(arr):
            raise NotRecorded("its volume and its counts were not recorded at the same time steps")
        return arr / vol[:, None]
    bulk = getattr(run, "_bulk", None)
    if bulk is not None and getattr(run, "bulk_ids", None):
        arr = np.asarray(bulk, dtype=float).T
        return list(run.bulk_ids), _bin(_frac(np.arange(len(arr), dtype=float)), per(arr), bins)
    ids, cols = [], []
    for sp in list(getattr(run, "column_of", {}) or {}) or list(getattr(run, "bulk_ids", []) or []):
        c = run.bulk_counts(sp)
        if c is not None and len(c):
            ids.append(sp), cols.append(np.asarray(c, dtype=float))
    if not ids:
        raise NotRecorded("it recorded no molecule counts")
    n = min(len(c) for c in cols)
    arr = np.column_stack([c[:n] for c in cols])
    return ids, _bin(_frac(np.arange(n, dtype=float)), per(arr), bins)


def run_values(run, s: dict, volume: "tuple | None" = None) -> dict:
    """species id -> value for one run (one generation of one cell); per µm³, each tick's count by the volume at
    that tick (``run_volume``). Raises NotRecorded when the run did not keep its volume."""
    vol = _need_volume(run, s, volume)
    if vol is not None:
        keep = np.isfinite(vol)
    bulk = getattr(run, "_bulk", None)
    if bulk is not None and getattr(run, "bulk_ids", None):          # a full history: species × ticks
        arr = np.asarray(bulk, dtype=float).T
        if vol is not None:
            if len(vol) != len(arr):
                raise NotRecorded("its volume and its counts were not recorded at the same time steps")
            arr = arr[keep] / vol[keep][:, None]
        row = _pick(arr, s["at"])
        return {sp: float(row[i]) for i, sp in enumerate(run.bulk_ids)}
    out = {}
    ids = list(getattr(run, "column_of", {}) or {}) or list(getattr(run, "bulk_ids", []) or [])
    for sp in ids:
        c = run.bulk_counts(sp)
        if c is not None and len(c):
            x = np.asarray(c, dtype=float)
            if vol is not None:
                if len(vol) != len(x):
                    raise NotRecorded("its volume and its counts were not recorded at the same time steps")
                x = x / vol
            x = x[np.isfinite(x)]
            if x.size:
                out[sp] = float(_pick(x[:, None], s["at"])[0])
    if not out:
        raise NotRecorded("it recorded no molecule counts")
    return out


# -- cell properties: any single-number recorded field, and the generation time ---------------------------------

GEN_TIME = "gen:duration_min"
#: properties every lineage gives without a recorded column: the key, its label and unit
GEN_PROPERTIES = {GEN_TIME: ("generation time", "min")}


def _gen_value(meta: dict, s: dict, key: str) -> float:
    vals = [g.get(key.split(":", 1)[1]) for g in _gens(meta, s)]
    vals = [float(v) for v in vals if v is not None and g_ok(v)]
    if not vals:
        raise NotRecorded(f"its generations record no {key.split(':', 1)[1]}")
    return float(np.mean(vals))


def g_ok(v) -> bool:
    try:
        return np.isfinite(float(v))
    except (TypeError, ValueError):
        return False


REDUCE = {"mean": np.mean}
ARRAY = "not one number per time step (an array field)"


def _ticks(col, reduce: "str | None"):
    """One number per tick from a recorded column, or None when it holds an array per tick and no reduction is
    declared for it (``reduce``: how the model's whole-cell spec says to make one number of it)."""
    try:
        v = np.asarray(col.to_numpy(zero_copy_only=False), dtype=float)
        if v.ndim == 1:
            return v
    except (TypeError, ValueError):
        pass
    if reduce not in REDUCE:
        return None
    rows = col.to_pylist()
    return np.array([REDUCE[reduce](np.asarray(r, dtype=float)) if r is not None and len(r) else np.nan
                     for r in rows], dtype=float)


def _split(key: str) -> tuple:
    """``col:<column>`` or ``col:<column>|<reduce>`` -> (column, reduce)."""
    c = key[4:]
    return (c.split("|", 1)[0], c.split("|", 1)[1]) if "|" in c else (c, None)


def lineage_properties(lineage, s: dict, keys: list) -> dict:
    """key -> value for one lineage: ``gen:duration_min`` (each generation's length, averaged), or
    ``col:<recorded column>`` (a single number per tick: its mean, first or last tick per generation, then
    averaged over generations, as ``s`` says; per µm³ does not apply). A property the lineage did not record is
    absent, with why in ``key + '!'``."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.integrity import check_parquet
    from viva_wholecell_explorer.lineages import history_files, lineage_meta
    meta = lineage_meta(lineage)
    if meta is None:
        raise NotRecorded("not a lineage")
    gens = _gens(meta, s)
    out: dict = {}
    want_keys = [k for k in keys if k.startswith("col:")]
    for k in keys:
        if k.startswith("gen:"):
            try:
                out[k] = _gen_value(meta, s, k)
            except NotRecorded as e:
                out[k + "!"] = str(e)
    if not want_keys:
        return out
    per_gen: dict = {k: [] for k in want_keys}
    why: dict = {}

    def add(k, tt, col):
        v = _ticks(col, _split(k)[1])
        if v is None:
            why[k] = ARRAY
            return None
        return (tt if tt is not None else np.arange(len(v), dtype=float), v)
    if meta["kept"] == "full history":
        for g in gens:
            got: dict = {k: [] for k in want_keys}
            for f in check_parquet(lineage, history_files(lineage, g["gen"], g.get("agent_id"))):
                have = set(pq.read_schema(f).names)
                ks = [k for k in want_keys if _split(k)[0] in have]
                if not ks:
                    continue
                t = pq.read_table(f, columns=(["global_time"] if "global_time" in have else [])
                                  + list(dict.fromkeys(_split(k)[0] for k in ks)))
                tt = np.asarray(t["global_time"].to_numpy(), dtype=float) if "global_time" in have else None
                for k in ks:
                    part = add(k, tt, t[_split(k)[0]].combine_chunks())
                    if part is not None:
                        got[k].append(part)
            for k, parts in got.items():
                if parts:
                    tt = np.concatenate([p[0] for p in parts])
                    v = np.concatenate([p[1] for p in parts])[np.argsort(tt, kind="stable")]
                    v = v[np.isfinite(v)]
                    if v.size:
                        per_gen[k].append(float(_pick(v[:, None], s["at"])[0]))
    elif meta["kept"] == "distilled":
        path = Path(lineage) / "distilled.pq"
        if path.exists():
            check_parquet(lineage, [path])
            have = set(pq.read_schema(path).names)
            ks = [k for k in want_keys if _split(k)[0] in have]
            if ks:
                clock = "global_time" if "global_time" in have else "time" if "time" in have else None
                extra = ["agent_id"] if "agent_id" in have else []
                t = pq.read_table(path, columns=["generation"] + extra + ([clock] if clock else [])
                                  + list(dict.fromkeys(_split(k)[0] for k in ks)))
                for g in gens:
                    sub = t.filter(pc.equal(t["generation"], g["gen"]))
                    if g.get("agent_id") and "agent_id" in t.column_names:
                        mine = sub.filter(pc.equal(sub["agent_id"], g["agent_id"]))
                        sub = mine if mine.num_rows else sub
                    if clock:
                        sub = sub.sort_by(clock)
                    for k in ks:
                        part = add(k, None, sub[_split(k)[0]].combine_chunks())
                        if part is None:
                            continue
                        v = part[1][np.isfinite(part[1])]
                        if v.size:
                            per_gen[k].append(float(_pick(v[:, None], s["at"])[0]))
    for k in want_keys:
        if per_gen[k]:
            out[k] = float(np.mean(per_gen[k]))
        else:
            out[k + "!"] = why.get(k) or ("not recorded" if meta["kept"] in ("full history", "distilled")
                                          else f"it kept {meta['kept'] or 'no history'}")
    return out


def run_properties(run, s: dict, keys: list) -> dict:
    """key -> value for one run (one generation): its recorded fields as ``lineage_properties`` reads them;
    the generation time is its recorded span."""
    from viva_wholecell_explorer import run_view
    out: dict = {}
    cols = list(dict.fromkeys(_split(k)[0] for k in keys if k.startswith("col:")))
    t = None
    try:                                       # the run's own per-tick output, as the whole-cell page reads it
        if run_view.CellSeries.available(run):
            t = run_view.history_table(run, ["global_time"] + cols)
    except Exception:                          # noqa: BLE001 -- no history: said per property
        t = None
    if t is None and getattr(run, "_read_measurements", None) is not None:
        try:
            t = run._read_measurements(cols)
        except Exception:                      # noqa: BLE001 -- no measurements table either
            t = None
    for k in keys:
        if k == GEN_TIME:
            if t is not None and "global_time" in t.column_names and t.num_rows > 1:
                tt = np.asarray(t["global_time"].to_numpy(), dtype=float)
                out[k] = float(tt.max() - tt.min()) / 60.0
            else:
                out[k + "!"] = "its recorded span is not readable here"
        elif k.startswith("col:"):
            c, red = _split(k)
            if t is None or c not in t.column_names:
                out[k + "!"] = "not recorded"
                continue
            v = _ticks(t[c].combine_chunks(), red)
            if v is None:
                out[k + "!"] = ARRAY
                continue
            v = v[np.isfinite(v)]
            if v.size:
                out[k] = float(_pick(v[:, None], s["at"])[0])
            else:
                out[k + "!"] = "not recorded"
    return out
