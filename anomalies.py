"""What is unusual about a run or a generation, from what was recorded.

The Explorer is for examining generations, so nothing here blocks anything:
a flagged run still opens. The flags say what to keep in mind while looking
at it -- the cell never divided (and why, when the log says), an error was
printed during the run, the replay differs from the original, the recorded
changes did not reproduce the counts, a generation is far longer or heavier
than the rest of its lineage. Each flag is built only from a recorded field
or a log line; none is inferred.

A flag is ``{"level": "warn" | "info", "code": str, "text": str}``.
"""
from __future__ import annotations

import re
import statistics
from pathlib import Path

# a generation this far from its lineage's median length or division mass is
# called out. Seed-to-seed spread in generation time is ~5-9 min on ~50 min,
# so 0.67-1.5x of the median is well outside normal variation.
LOW, HIGH = 0.67, 1.5

_TB = "Traceback (most recent call last):"
_EXC = re.compile(r"^[A-Za-z_][\w.]*(Error|Exception)\b")


def _flag(level, code, text):
    return {"level": level, "code": code, "text": text}


def log_errors(text: str) -> list[dict]:
    """One entry per distinct exception printed in a log, with whether it came
    through the division step (whose failure lets the cell grow on)."""
    seen, out = set(), []
    for block in text.split(_TB)[1:]:
        exc = next((ln.strip() for ln in block.splitlines() if _EXC.match(ln.strip())), None)
        exc = exc or "an error (no exception line)"
        exc = exc if len(exc) <= 300 else exc[:297] + "..."
        division = "steps/division.py" in block
        if (exc, division) in seen:
            continue
        seen.add((exc, division))
        out.append({"exception": exc, "division": division, "count": text.count(exc)})
    return out


def division_error(text: str) -> "str | None":
    return next((e["exception"] for e in log_errors(text) if e["division"]), None)


def rebuilt_flag(meta: dict, now_sha: str, name: str) -> dict:
    """The cache a run points to was rebuilt after the run was recorded (its simData hash differs):
    the run's own model build is gone. Its counts are still its own; what the Explorer reads from
    the model (half-lives, parameters, regulation) is the new build's, and records stored by
    position in the build's lists (per gene, per transcription unit) cannot be matched."""
    cache = meta.get("cache_dir") or "its cache"
    try:
        shown = str(Path(cache).resolve().relative_to(Path.cwd().resolve()))
    except (ValueError, OSError):
        shown = cache
    rp = meta.get("replay") or {}
    if rp.get("generation") is not None:
        fix = (f"Replay generation {rp['generation']} of {rp.get('experiment_id') or 'its lineage'} again "
               "to see everything from one build.")
    else:
        fix = ("Record it again to see everything from one build: python -m v2ecoli.browser.ledger "
               f"--cache {shown} --seed {meta.get('seed', 0)} --out out/browser/runs/{name}_rerecorded")
    return _flag("warn", "rebuilt",
                 f"{shown} was rebuilt after this run was recorded (simData {str(meta.get('sim_data_sha256'))[:8]}… "
                 f"then, {now_sha[:8]}… now). Its counts are its own, but model values shown beside them "
                 "(half-lives, parameters, regulation) are the current build's, and its per-gene records are "
                 f"hidden: they are stored by position in the old build's lists. {fix}")


def run_flags(meta: dict, log_text: "str | None" = None, cache_check: "dict | None" = None) -> list[dict]:
    """Flags for one recorded run (an Explorer recording or a replay)."""
    flags = []
    rp = meta.get("replay") or {}
    errors = log_errors(log_text) if log_text else []
    div_err = rp.get("division_error") or next((e["exception"] for e in errors if e["division"]), None)
    if meta.get("divided") is False:
        mins = (meta.get("simulated_s") or 0) / 60
        limit = (meta.get("requested_duration_s") or 0) / 60
        why = f" Building the daughter cells failed: {div_err.rstrip('.')}." if div_err else ""
        flags.append(_flag("warn", "no_division",
                           f"The cell did not divide: it ran {mins:.0f} min"
                           + (f", to the {limit:.0f}-min limit" if limit and mins >= limit - 1 else "")
                           + f".{why} Counts late in the run come from a cell past its normal size."))
    elif div_err:
        flags.append(_flag("warn", "division_error", f"An error was printed at division: {div_err}"))
    for e in errors:
        if e["division"] and e["exception"] == div_err:
            continue
        flags.append(_flag("warn", "log_error", "An error was printed during the run"
                           + (f" ({e['count']}×)" if e["count"] > 1 else "") + f": {e['exception']}"))
    c = rp.get("check") or {}
    if c.get("compared") and not c.get("identical"):
        t = c.get("first_difference_time")
        flags.append(_flag("warn", "replay_differs",
                           "The replay differs from the original"
                           + (f" from t = {t:g} s" if isinstance(t, (int, float)) else "")
                           + f" (compared with {c.get('against', 'the original')})."))
    if meta.get("recorded"):               # opened from the lineage's own output
        k = meta["recorded"].get("kept")
        flags.append(_flag("info", "recorded", f"Opened from the run's own output ({k}) without a replay."))
    closure = meta.get("closure") or {}
    if closure and closure.get("verified") is False:
        flags.append(_flag("warn", "closure", "The recorded changes did not reproduce the counts at every checkpoint, "
                                              "so the per-process breakdown may not add up."))
    uc = meta.get("unique_closure") or {}
    if uc and uc.get("verified") is False:
        flags.append(_flag("warn", "unique_closure", "Unique-molecule records did not reproduce the checkpoints."))
    b = meta.get("batches") or {}
    if b.get("n") and b.get("verified") is not None and b["verified"] < b["n"]:
        flags.append(_flag("warn", "batches", f"{b['n'] - b['verified']:,} of {b['n']:,} update batches did not match "
                                              "the changes recorded for them."))
    for key, what in (("non_integral_deltas", "changes that were not whole molecules"),
                      ("unparsed_update_items", "updates the recorder could not read")):
        if meta.get(key):
            flags.append(_flag("warn", key, f"The recorder saw {meta[key]:,} {what}."))
    if cache_check and cache_check.get("missing"):
        flags.append(_flag("warn", "cache_missing",
                           f"This run's cache is no longer on disk ({cache_check.get('cache')}). Molecule names and "
                           "model details come from the Explorer's own cache and may not match this run, and it "
                           "cannot be replayed."))
    elif cache_check and cache_check.get("fresh") is False:
        flags.append(_flag("info", "older_model", "Built from older code than this checkout (an older model)."))
    return flags


def generation_flags(gens: list[dict], max_min: "float | None") -> dict:
    """Flags per generation of a lineage, from its summary (``gens`` rows:
    gen, duration_min, divided, final_dry_mass_fg)."""
    out = {g.get("gen"): [] for g in gens}
    durations = [g["duration_min"] for g in gens if g.get("divided") and g.get("duration_min")]
    masses = [g["final_dry_mass_fg"] for g in gens if g.get("divided") and g.get("final_dry_mass_fg")]
    med_t = statistics.median(durations) if len(durations) >= 3 else None
    med_m = statistics.median(masses) if len(masses) >= 3 else None
    for g in gens:
        f = out[g.get("gen")]
        d = g.get("duration_min")
        if g.get("divided") is None:          # the output does not say (the last generation of a sweep)
            continue
        if not g.get("divided"):
            hit = max_min and d is not None and d >= max_min - 0.5
            f.append(_flag("warn", "no_division", f"Did not divide: ran {d:g} min"
                           + (f", to the {max_min:g}-min limit" if hit else "") + "."))
            continue
        if med_t and d and not LOW <= d / med_t <= HIGH:
            f.append(_flag("warn", "long" if d > med_t else "short",
                           f"{'Long' if d > med_t else 'Short'} generation: {d:g} min, against a lineage median "
                           f"of {med_t:g} min."))
        m = g.get("final_dry_mass_fg")
        if med_m and m and not LOW <= m / med_m <= HIGH:
            f.append(_flag("warn", "mass", f"Unusual dry mass at division: {m:.0f} fg, against a lineage median "
                                           f"of {med_m:.0f} fg."))
    return out


_LOGS: dict = {}


def replay_log(runs_dir, name: str) -> "str | None":
    """The log of a replay started from the Explorer (memoized by mtime)."""
    p = Path(runs_dir) / ".replay_logs" / f"{name}.log"
    try:
        st = p.stat().st_mtime
    except OSError:
        return None
    key = (str(p), st)
    if key not in _LOGS:
        _LOGS[key] = p.read_text(errors="replace")
    return _LOGS[key]
