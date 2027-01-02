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


def rebuilt_flag(meta: dict, now_sha: str, name: str, same_layout: bool = False) -> dict:
    """The cache a run points to was rebuilt after the run was recorded (its simData hash differs):
    the run's own model build is gone. Its counts are still its own; what the Explorer reads from
    the model (half-lives, parameters, regulation) is the new build's. Records stored by position in
    the build's lists (per gene, per transcription unit) are read when the new build has the run's
    layout (``same_layout``: the same ids in the same places), and hidden otherwise."""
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
        fix = ("Record it again to see everything from one build: python -m viva_wholecell_explorer.ledger "
               f"--cache {shown} --seed {meta.get('seed', 0)} --out out/browser/runs/{name}_rerecorded")
    return _flag("warn", "rebuilt",
                 f"{shown} was rebuilt after this run was recorded (simData {str(meta.get('sim_data_sha256'))[:8]}… → "
                 f"{now_sha[:8]}…). Counts are the run's own; model values shown beside them "
                 "(half-lives, parameters, regulation) are from the current build. "
                 + ("Its per-gene records are read: the new build lists genes, units and proteins in the same "
                    "places as the run's. " if same_layout else
                    "Its per-gene records are hidden: they are stored by position in the old build's lists, and the "
                    "new build is not known to list them in the same places. ")
                 + fix)


def _first_mismatch(closure: dict, key: str, what: str) -> str:
    """Where a ledger check first failed, from what the recorder stored at each checkpoint:
    " First at t = 120 s: 3 molecules (A[c], B[c], C[p]); 5 of 42 checkpoints." -- usually
    enough to find the process that changed them unseen. "" when it stored nothing."""
    cps = closure.get("checkpoints") or []
    bad = [c for c in cps if c.get(key)]
    if not bad:
        return ""
    c, n = bad[0], bad[0][key]
    ex = c.get("examples") or []
    names = list(ex) if isinstance(ex, (list, dict)) else []
    if isinstance(ex, dict):                    # unique molecules: {type: {expected, actual}}
        names = [f"{k} {v.get('actual')} vs {v.get('expected')} expected" for k, v in ex.items()]
    shown = ", ".join(str(x) for x in names[:5]) + (", …" if n > len(names[:5]) else "")
    t = c.get("time")
    return (f" First at t = {t:g} s: {n:,} {what}{'' if n == 1 else 's'}" + (f" ({shown})" if shown else "")
            + f"; {len(bad)} of {len(cps)} checkpoints.")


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
                           + f".{why}"))
    elif div_err:
        flags.append(_flag("warn", "division_error", f"Exception logged at division: {div_err}"))
    for e in errors:
        if e["division"] and e["exception"] == div_err:
            continue
        flags.append(_flag("warn", "log_error", "Exception logged during the run"
                           + (f" ({e['count']}×)" if e["count"] > 1 else "") + f": {e['exception']}"))
    c = rp.get("check") or {}
    oe, re_ = c.get("original_end"), c.get("replay_end")
    if c.get("compared") and not c.get("identical") and not c.get("differences") \
            and isinstance(oe, (int, float)) and isinstance(re_, (int, float)) and oe != re_:
        # every tick both kept agrees; only how far each record goes differs
        flags.append(_flag("warn", "replay_length",
                           f"Replay identical to the original at all shared time points; the original's output for "
                           f"this generation ends at t = {oe:g} s, the replay's at "
                           f"t = {re_:g} s." + (" The original's output is truncated: rows it never wrote."
                                                if oe < re_ else "")))
    elif c.get("compared") and not c.get("identical"):
        t = c.get("first_difference_time")
        # plain words, and why it matters; the file it was compared with is in the run bar's hover
        when = "" if not isinstance(t, (int, float)) else f" from t = {t:g} s"
        # one example: the column that differs first (the largest, if several start together),
        # with its largest relative difference over the generation
        diffs = [d for d in (c.get("differences") or []) if isinstance(d.get("max_rel"), (int, float))]
        eg = ""
        if diffs:
            d = min(diffs, key=lambda x: (x.get("first_time", float("inf")), -x["max_rel"]))
            eg = (f" (first divergent column: {d['column'].split('__')[-1].replace('_', ' ')}; "
                  f"max. relative difference {d['max_rel']:.0%})")
        # name the code it ran with: a replay always uses the code the Explorer runs from
        code = rp.get("code") or {}
        sha = (code.get("commit") or meta.get("git_commit") or "")[:9]
        used = (f"{code['branch']} @ {sha}" if code.get("branch") and sha else sha) + \
            (" with uncommitted changes" if code.get("dirty") else "")
        # an exact replay (the run's own commit) rules out the code: then the usual reason is random
        # draws the run's seed doesn't fix (a stream seeded per process), which no replay can repeat
        own = bool(sha) and bool(meta.get("git_commit") or (rp.get("source_commit") or "")) and \
            str(rp.get("source_commit") or meta.get("git_commit") or "").startswith(sha)
        why = (f"Same code ({used}), settings and initial state as the run; likely cause: random streams the run's "
               "seed does not control (seeded per process), which no replay can repeat, or an option the run did "
               "not record."
               if own else
               f"Its detail shows the code it was replayed with ({used}), not what the original run did."
               if used else "Its detail shows the code it was replayed with, not what the original run did.")
        flags.append(_flag("warn", "replay_differs",
                           f"This replay diverges from the original run{when}{eg}. " + why))
    cf = rp.get("config") or {}
    if cf.get("media_matches_saved_state") is False:
        flags.append(_flag("warn", "replay_medium",
                           f"The runner started this replay on {cf.get('media')}, but the saved state it continues "
                           f"had {cf.get('saved_state_media')}: the run set its medium by a mechanism it did not record."))
    if meta.get("recorded"):               # opened from the lineage's own output
        k = meta["recorded"].get("kept")
        flags.append(_flag("info", "recorded", f"Opened from the run's own output ({k}) without a replay."))
    closure = meta.get("closure") or {}
    if closure and closure.get("verified") is False:
        flags.append(_flag("warn", "closure", "State closure failed: the recorded changes did not reproduce the counts "
                                              "at every checkpoint, so the per-process breakdown may not add up."
                           + _first_mismatch(closure, "mismatched_species", "molecule")))
    uc = meta.get("unique_closure") or {}
    if uc and uc.get("verified") is False:
        flags.append(_flag("warn", "unique_closure", "Unique-molecule closure failed: the records did not reproduce the checkpoints."
                           + _first_mismatch(uc, "mismatched_types", "kind")))
    b = meta.get("batches") or {}
    if b.get("n") and b.get("verified") is not None and b["verified"] < b["n"]:
        flags.append(_flag("warn", "batches", f"{b['n'] - b['verified']:,} of {b['n']:,} update batches did not match "
                                              "the changes recorded for them."))
    for key, what in (("non_integral_deltas", "non-integer count changes"),
                      ("unparsed_update_items", "unparsed process updates")):
        if meta.get(key):
            flags.append(_flag("warn", key, f"The recorder saw {meta[key]:,} {what}."))
    if cache_check and cache_check.get("missing"):
        flags.append(_flag("warn", "cache_missing",
                           f"This run's cache is no longer on disk ({cache_check.get('cache')}). Molecule names and "
                           "model details come from the Explorer's own cache and may not match this run, and it "
                           "cannot be replayed."))
    elif cache_check and cache_check.get("fresh") is False:
        flags.append(_flag("info", "older_model", "Stale cache: code it depends on changed in this checkout after the build."))
    return flags


def medium_flag(run_media, conditions: dict, model: str) -> "dict | None":
    """A run on a medium its model fitted no condition for. ParCa fits each condition for one
    medium (its ``nutrients``) and a run's gene expression comes from its condition, so on a medium
    no condition was fitted for (set by ``fixed_media`` or a media timeline) the cell runs with
    expression fitted for another medium. ``run_media``: the media the run recorded
    (``listeners.fba_results.media_id``); ``conditions``: the model's own (regulation.media_table).
    None when the run recorded no medium, the model lists no conditions, or every medium has one."""
    fitted = {}
    for name, c in (conditions or {}).items():
        if c.get("nutrients"):
            fitted.setdefault(c["nutrients"], []).append(name)
    missing = [m for m in (run_media or []) if m not in fitted]
    if not missing or not fitted:
        return None
    many = len(missing) > 1
    return _flag("warn", "unfitted_medium",
                 f"No condition in this run's model ({model}) was fitted for {'its media' if many else 'its medium'}, "
                 f"{', '.join(missing)}, so the cell's gene expression comes from a condition fitted for another "
                 f"medium. The model has conditions fitted for: {', '.join(sorted(fitted))}.")


def ends_flag(ends: "dict | None", divided=True) -> "dict | None":
    """The output stops before the end its run recorded (endings.py)."""
    if not ends or ends.get("state") != "cut":
        return None
    from viva_wholecell_explorer.endings import clock
    return _flag("warn", "output_cut", f"The output ends at {clock(ends['end_s'])}, before the recorded "
                 f"{'division' if divided else 'end of the run'}: {ends['why']}.")


def _mins(x: float) -> str:
    """Minutes, to a tenth."""
    return f"{round(x, 1):g}"


def generation_flags(gens: list[dict], max_min: "float | None") -> dict:
    """Flags per generation of a lineage, from its summary (``gens`` rows:
    gen, duration_min, divided, final_dry_mass_fg)."""
    out = {g.get("gen"): [] for g in gens}
    whole = [g for g in gens if g.get("divided") and not ends_flag(g.get("ends"))]
    durations = [g["duration_min"] for g in whole if g.get("duration_min")]
    masses = [g["final_dry_mass_fg"] for g in whole if g.get("final_dry_mass_fg")]
    med_t = statistics.median(durations) if len(durations) >= 3 else None
    med_m = statistics.median(masses) if len(masses) >= 3 else None
    for g in gens:
        f = out[g.get("gen")]
        d = g.get("duration_min")
        if g.get("divided") is None:          # the output does not say (the last generation of a sweep)
            continue
        if not g.get("divided"):
            hit = max_min and d is not None and d >= max_min - 0.5
            f.append(_flag("warn", "no_division", f"Did not divide: ran {_mins(d)} min"
                           + (f", to the {max_min:g}-min limit" if hit else "") + "."))
            continue
        cut = ends_flag(g.get("ends"))
        if cut:                               # its length and last mass may be the cut output's, not the cell's
            f.append(cut)
            continue
        if med_t and d and not LOW <= d / med_t <= HIGH:
            f.append(_flag("warn", "long" if d > med_t else "short",
                           f"{'Long' if d > med_t else 'Short'} generation: {_mins(d)} min (lineage median "
                           f"{_mins(med_t)} min; flagged outside {LOW:g}–{HIGH:g}× the median)."))
        m = g.get("final_dry_mass_fg")
        if med_m and m and not LOW <= m / med_m <= HIGH:
            f.append(_flag("warn", "mass", f"Atypical dry mass at division: {m:.0f} fg (lineage median "
                                           f"{med_m:.0f} fg; flagged outside {LOW:g}–{HIGH:g}× the median)."))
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
        _LOGS[key] = p.read_text(errors="replace", encoding="utf-8")
    return _LOGS[key]
