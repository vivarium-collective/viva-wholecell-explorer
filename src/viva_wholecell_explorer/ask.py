"""Small, cited answers about a run, for a chat (or anyone) asking the Explorer questions.

The Explorer's pages draw whole series; a chat model must not get them. These functions answer one
question each and return a few numbers, every one with where it came from:

* :func:`signals`   -- what a run recorded (or the model declares but the run did not keep);
* :func:`summarize` -- one recorded column over a time window: first, last, min, max, mean, change;
* :func:`compare`   -- the same column and window in two runs, and whether both used the same model;
* :func:`source`    -- where a column comes from: its listener, field, the processes that write it;
* :func:`checks`    -- which of the run's data checks failed, so an answer carries the caveat.

They follow the Explorer's rule (AGENTS.md here): only what a run recorded or the model defines. So they
refuse rather than guess -- a field name that is not exact gets the candidates back and no data, a
column the run did not keep is "not recorded" (never a similar column, never 0), a window with no
recorded tick is said to be empty -- and every value says what it means (its unit, or that none is
recorded; what a molecule count counts; which clock the times are on).

Every answer carries ``cite``: the run, the field path, the generation, the window and the model build,
and a short ``ref`` (``[ref:r1a2b3c4]``) that :func:`check_answer` resolves later to recompute what was
cited. No list in an answer is longer than :data:`MAX_ITEMS`.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import threading
from pathlib import Path

import numpy as np

from viva_wholecell_explorer import molecule_ids

MAX_ITEMS = 50

# The rules every answer built on these tools must follow, and what each tool does: said once here and read by
# the workbench plugin (v2ecoli/workbench_plugin.py) and the Explorer's MCP endpoint (viva_wholecell_explorer/mcp.py), so
# a chat in the workbench and an assistant connected on its own are told the same thing.
RULES = (
    "RULES: (1) quote only numbers a tool returned, each followed by its cite.ref exactly (e.g. [ref:r1a2b3c4]); "
    "(2) give meaning.unit, none when null; (3) on 'refused', say what it says and stop: never estimate, interpolate, "
    "fill in a value or use a similar field; (4) on 'candidates', ask which one; (5) repeat any 'warning', "
    "'caveats' or 'generation_flags'; (6) times are seconds on the generation's own clock; (7) say what the run "
    "recorded; asked why, call causes: give its cited facts, then if you link them, a last paragraph starting "
    "'Interpretation:' using only those facts and refs, never more; (8) cite a number read off the page "
    "with focus's screen.cite.ref; use summarize's change_percent and fold change, do not compute them; (9) pass "
    "a draft with numbers to check_answer and fix or drop every number it does not mark as matching; (10) round "
    "to about 4 significant figures (the check accepts rounding); (11) asked where to see something, cite the "
    "source: the chat shows an 'Open in Explorer' link for each one, so point to it, never to a route from the "
    "home page; (12) with no run, ask which run (runs); never pick one."
)
PARAMS = {
    "run": "A run name exactly as the runs tool lists it, e.g. recorded:<lineage>:<generation>.",
    "field": "A field_path exactly as the signals tool lists it (listeners__<listener>__<field>), or "
             "bulk:<species id> for a molecule count. Not a name: names are refused.",
    "t0": "Window start, seconds on the generation's clock. Omit for the first recorded time point.",
    "t1": "Window end, seconds on the generation's clock. Omit for the last recorded time point.",
    "query": "Words to filter by.",
    "limit": "At most this many items (1-50).",
    "text": "The answer to check, with its [ref:...] exactly as written.",
    "panels": "What to plot: panels separated by ';', items overlaid on one panel by ','. Each item an exact "
              "field_path, bulk:<species> (a molecule's count), unique:<type> or reaction:<id> (its rate).",
    "comparison": "A saved comparison's name, exactly as groups lists it.",
    "compare_with": "A second run's name, with run in place of a comparison: the reference the run is compared with.",
    "parameter": "A parameter's name or words from it (e.g. gtp_per_translation, or 'cell density'), or its exact id "
                 "as a candidate lists it (scalars:<id> or growth_rate:<id>).",
    "contrast": "A contrast's name exactly as groups lists it. Needed with a process when there are several.",
    "process": "A part's process_key exactly as contributions returned it: the steps behind that part.",
    "molecule": "A molecule's exact id, compartment included (e.g. MONOMER0-160[c], as signals lists it, with or "
                "without bulk:); for regulated_by also a gene's protein id or a transcription unit id.",
}
TOOLS = {   # name: (summary, description, parameters in order, required)
    "runs": ("list runs and lineages the Explorer can open",
             "Start here to find a run name. A lineage's generation N is the run named recorded:<lineage>:N.",
             ["query", "limit"], []),
    "focus": ("what the user is looking at in the Explorer now",
              "The run, the run it is compared with, generation, fields and time window the Explorer page last "
              "showed, and what is on screen "
              "(visible text, and what each highlight or colour means). Use it when the user says 'this', 'here', "
              "'what I'm looking at' or asks about something on the page. If it is empty or old, ask. A number "
              "read off the page is cited with screen.cite.ref.",
              [], []),
    "signals": ("list a run's recorded fields (searchable)",
                "The fields a run recorded, and the ones the model declares that it did not keep (recorded=false: "
                "say 'not recorded'). With a query, also the molecules it names whose counts the run kept, as "
                "bulk:<species id>; several can share a name, so ask which.",
                ["run", "query", "limit"], ["run"]),
    "summarize": ("summarize one recorded field over a time window",
                  "First, last, min and max (each with its time), mean and change, over the recorded time steps in the "
                  "window; time steps with no value are counted, never filled. A replay's molecule count before its first "
                  "time step, where it differs, is given apart as before_first_step. Never returns the series.",
                  ["run", "field", "t0", "t1"], ["run", "field"]),
    "compare": ("compare one field over a window in two runs",
                "Both summaries, and their differences only when both runs used the same model data; otherwise a "
                "warning comes first and nothing is subtracted.",
                ["run_a", "run_b", "field", "t0", "t1"], ["run_a", "run_b", "field"]),
    "source": ("where a field's values come from",
               "The listener and field that record it, the processes that write that listener, its unit (or that "
               "none is recorded) and the molecules it is about.",
               ["run", "field"], ["run", "field"]),
    "check_answer": ("check an answer's numbers before giving it",
                     "Every number in the text is re-read from what its [ref:...] cites (the data, or the page "
                     "as it was shown). Each comes back 'matches', 'does not match the cited data' or "
                     "'uncited'; fix or remove every number that does not match. Names with digits in them "
                     "(K-12, PD03831) are skipped.",
                     ["text"], ["text"]),
    "changed_by": ("which processes made and used a molecule over a window (a replay's record)",
                   "From a replayed generation's time-step-by-time-step record: each process's made, used and net amount of "
                   "the molecule in the window, and its count at the window's start and end (the nets add up to "
                   "the change). The evidence for 'what changed it'. A run's own output does not have this: it "
                   "refuses and names any replay of that generation.",
                   ["run", "molecule", "t0", "t1"], ["run", "molecule"]),
    "regulated_by": ("what the model says controls a gene or protein",
                     "From the run's model, or with no run the Explorer's own (no run needed): the transcription "
                     "units the gene is on, the transcription factors acting on each (fold change when bound; above "
                     "1 activates, below represses), the ppGpp response and the basal initiation probability. The "
                     "model's regulation, not what a run did.",
                     ["run", "molecule"], ["molecule"]),
    "causes": ("the cited facts that bear on why a molecule changed in a run",
               "Its count over the run, which processes made and used it (a replay only), what regulates its gene, "
               "and how each regulator's count changed: each fact cited as its own tool cites it, and what could "
               "not be found in notes. The facts for an 'Interpretation:' paragraph; nothing more.",
               ["run", "molecule"], ["run", "molecule"]),
    "parameter": ("one of the model's own parameters: its value, source and where it is used",
                  "No run needed. Its value and units, where the value comes from (file and line, how it was set), and "
                  "the processes and settings it reaches in this cell. A name that matches several gives the "
                  "candidates: ask which. The model's value, not what a run did with it.",
                  ["parameter"], ["parameter"]),
    "plot": ("put fields and molecules on the Explorer's Plots page",
             "Checks each item against this run (a recorded field, a molecule's count, a unique molecule or a "
             "metabolic reaction's rate) and returns panels for the Plots page; the user adds them with a button "
             "on the answer. Overlays only within one unit; refuses what the run does not have.",
             ["run", "panels"], ["run", "panels"]),
    "groups": ("a saved comparison of variants, tested molecule by molecule",
               "No run needed. With no comparison: the saved ones. With one: its methods line, each contrast's "
               "counts up and down, and the molecules with the smallest q; with a molecule too: its fold change, "
               "95% CI and q per contrast, and each sample's value. 'not tested' has no q: say so.",
               ["comparison", "molecule", "limit"], []),
    "contributions": ("which processes a molecule's difference between variants arose in",
                      "The molecule's mean in each variant of a saved comparison (or in run and compare_with, with "
                      "no comparison), their difference, and that difference split into the initial count's part and "
                      "each process's (they add up). With a process: the steps behind its part. Where the difference "
                      "arose, not its cause. Needs runs that recorded changes by process.",
                      ["comparison", "run", "compare_with", "molecule", "contrast", "process"], ["molecule"]),
    "checks": ("the run's failed data checks",
               "Checks that the run's data still means what the Explorer assumes. A failed check means numbers on "
               "the pages it affects may be wrong for this run: say so beside them.",
               ["run"], ["run"]),
}

CLOCK = ("seconds on this generation's own clock (global_time as the run recorded it; in a lineage "
         "each generation's clock starts again at 0)")
NO_UNIT = "no unit recorded for this field: give the number without one"
COUNT_MEANING = ("molecules of this species id in the run's bulk counts, one value per time step: copies "
                 "bound into a complex are counted under the complex's own id, not here")
LEDGER_MEANING = ("which process changed a count is accounting (who wrote the change), not why: "
                  "it does not say what caused it")

SPLIT_MEANING = ("the difference between two variants' means, split into the initial count's part and each process's "
                 "net change, weighted as the value compared is; the parts add up to the difference. A part says "
                 "where the difference arose, not what made that process act differently")


# --------------------------------------------------------------------------- #
# citations
# --------------------------------------------------------------------------- #

class Refs:
    """Short ids for cited (run, field, window) triples, kept in a JSON file so an answer written
    today can be checked tomorrow. The id is a hash of what it names: the same citation always
    gets the same id."""

    def __init__(self, path: "Path | None"):
        self.path = Path(path) if path else None
        self._lock = threading.Lock()
        self._mem: dict = {}

    def _load(self) -> dict:
        if self.path is None or not self.path.exists():
            return dict(self._mem)
        try:
            return json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return dict(self._mem)

    def make(self, run: str, column: "str | None", t0: "float | None", t1: "float | None",
             kind: str = "summary", data: "dict | None" = None) -> str:
        """``kind``: what the cited answer was -- "summary" (a field over a window), "checks" (the run's data
        checks), "run" (a listing that states no number) or "screen" (what the Explorer page showed, kept as
        ``data`` since a page cannot be re-read later) -- so a check re-reads it the same way."""
        key = {"run": run, "column": column, "t0": t0, "t1": t1}
        if kind != "summary":                 # (a summary's key is unchanged: its refs stay the same)
            key["kind"] = kind
        if data is not None:
            key["digest"] = hashlib.sha1(json.dumps(data, sort_keys=True, default=str).encode()).hexdigest()[:12]
        rid = "r" + hashlib.sha1(json.dumps(key, sort_keys=True).encode()).hexdigest()[:8]
        if data is not None:
            key = dict(key, data=data)
        with self._lock:
            have = self._load()
            if rid not in have:
                have[rid] = key
                self._mem[rid] = key
                if self.path is not None:
                    self.path.parent.mkdir(parents=True, exist_ok=True)
                    tmp = self.path.with_suffix(".tmp")
                    tmp.write_text(json.dumps(have, indent=1), encoding="utf-8")
                    tmp.replace(self.path)
        return rid

    def get(self, rid: str) -> "dict | None":
        with self._lock:
            return self._load().get(rid) or self._mem.get(rid)


def _run_record(run) -> dict:
    """What a run says about itself, for a citation: never filled in."""
    m = getattr(run, "meta", {}) or {}
    rec = m.get("recorded") or {}
    lineage = rec.get("lineage") or (str(run.lineage) if hasattr(run, "lineage") else None)
    emitter = None
    if lineage:
        try:
            from viva_wholecell_explorer.lineages import lineage_meta
            lm = lineage_meta(Path(lineage)) or {}
        except Exception:                      # noqa: BLE001 -- unknown stays unknown
            lm = {}
        src = str(lm.get("converted_from") or "")
        emitter = ("xarray (zarr store, converted to parquet once)" if ".zarr" in src
                   else "sqlite (database, converted to parquet once)" if re.search(r"\.(db|sqlite3?)$", src)
                   else "parquet" if lm else None)
    elif getattr(run, "dir", None) is not None:
        emitter = "Explorer recording (parquet + ledger)"
    return {
        "run": getattr(run, "name", None),
        "study_label": rec.get("label"),
        "experiment": rec.get("experiment_id"),
        "generation": m.get("generation"),
        "seed": m.get("seed"),
        "kept": rec.get("kept") or getattr(run, "kept", None),
        "emitter": emitter,
        "location": lineage or (str(run.dir) if getattr(run, "dir", None) else None),
        "sim_data_sha256": m.get("sim_data_sha256"),
    }


def cite(run, refs: Refs, column: "str | None" = None, window: "tuple | None" = None,
         kind: "str | None" = None, data: "dict | None" = None) -> dict:
    """``data``: kept with the citation for the page (what its buttons open), never a number to check against."""
    rec = _run_record(run)
    t0, t1 = (window or (None, None))
    rid = refs.make(rec["run"], column, t0, t1, kind or ("summary" if column else "run"), data=data)
    return dict(rec, field_path=column, window_s=[t0, t1] if window else None, ref=f"[ref:{rid}]")


#: a citation of a saved comparison of variants: its "run" is this prefix and the comparison's name
COMPARISON_REF = "comparison:"

#: a citation of two runs compared (Compare with): its "run" is this prefix and "<run>|<the reference run>"
PAIR_REF = "pair:"

#: a citation of a model, not a run: its "run" is this prefix and the model's key (``model_key``)
MODEL_REF = "model:"


def model_key(model) -> str:
    """What a citation of a model with no run names it by: its build, as a resolved path (one build, one model)."""
    return str(Path(model.cache).resolve())


def cite_model(model: str, refs: Refs, column: str, kind: str) -> dict:
    """A citation of the model itself (asked with no run): the model's key in place of a run, so a check
    re-reads the same model."""
    rid = refs.make(MODEL_REF + model, column, None, None, kind)
    return {"run": None, "model": model, "field_path": column, "window_s": None, "ref": f"[ref:{rid}]"}


# --------------------------------------------------------------------------- #
# what a field is
# --------------------------------------------------------------------------- #

def _fields(meas: "dict | None") -> list:
    """Every field from measurements.measurements(), flat, with its listener and area."""
    out, seen = [], set()
    for a in (meas or {}).get("areas") or []:
        for L in a.get("listeners") or []:
            for f in L.get("fields") or []:
                if f["column"] in seen:
                    continue
                seen.add(f["column"])
                out.append(dict(f, listener=L.get("name"), listener_label=L.get("label"), area=a.get("area"),
                                writers=[w.get("label") or w.get("path") for w in L.get("writers") or []]))
    return out


def _meaning(f: dict) -> dict:
    """What a field's numbers mean, from what the model and run say -- nothing added."""
    out = {"unit": f.get("unit") or None, "time": CLOCK}
    if not f.get("unit"):
        out["unit_note"] = NO_UNIT
    if f.get("why_zero"):
        out["why_zero"] = f["why_zero"]
    if f.get("derived"):
        out["derived"] = f"the run computed this column itself ({f['derived']}); no listener wrote it"
    return out


def _tokens(s: str) -> list:
    return [w for w in re.split(r"[^a-z0-9]+", str(s).lower()) if w]


def _brief(f: dict) -> dict:
    return {"field_path": f["column"], "label": f.get("label"), "listener": f.get("listener"),
            "area": f.get("area"), "unit": f.get("unit") or None, "recorded": bool(f.get("recorded")),
            "list_per_tick": bool(f.get("array"))}


def signals(run, refs: Refs, meas: dict, query: "str | None" = None, limit: int = 25,
            molecules: "list | None" = None) -> dict:
    """The fields a run recorded (and the ones the model declares that it did not keep), searchable.
    ``molecules``: model species the query names whose counts this run kept, as ``bulk:<id>``."""
    limit = max(1, min(int(limit or 25), MAX_ITEMS))
    fields = _fields(meas)
    words = _tokens(query or "")
    hits = [f for f in fields
            if all(w in " ".join(_tokens(f"{f['column']} {f.get('label')} {f.get('listener')} {f.get('area')}"))
                   for w in words)]
    hits.sort(key=lambda f: (not f.get("recorded"), bool(f.get("array")), f["column"]))
    out = {"query": query or None, "total": len(hits), "truncated": len(hits) > limit,
           "fields": [_brief(f) for f in hits[:limit]],
           "recorded_total": sum(1 for f in fields if f.get("recorded")),
           "cite": cite(run, refs),
           "how_to_use": ("pass a field_path exactly as listed to summarize/source. "
                          "recorded=false: the model declares it but this run did not keep it -- say "
                          "'not recorded', do not substitute another field. list_per_tick=true: one list "
                          "per time step, which summarize does not reduce.")}
    if molecules is not None:
        out["molecules"] = molecules[:MAX_ITEMS]
        out["molecules_note"] = ("bulk:<species id> = this run's count of that exact species; several ids "
                                 "can share a name (forms, compartments, complexes): ask which one is meant")
    return out


def resolve(meas: dict, name: str) -> "tuple[dict | None, list]":
    """(the field ``name`` is exactly, []) or (None, candidates): never a best guess."""
    fields = _fields(meas)
    for f in fields:
        if f["column"] == name:
            return f, []
    words = _tokens(name)
    cand = [f for f in fields if words and all(w in _tokens(f"{f['column']} {f.get('label')}") for w in words)]
    return None, [_brief(f) for f in cand[:MAX_ITEMS]]


# --------------------------------------------------------------------------- #
# one column over a window
# --------------------------------------------------------------------------- #

def _num(x) -> "float | None":
    return None if x is None or not math.isfinite(float(x)) else float(x)


def _read(run, column: str):
    """(time, values) as recorded, NaN where a tick has no value; or a reason string."""
    from viva_wholecell_explorer.run_view import history_table
    if column.startswith("bulk:"):
        sp = column[5:]
        # the recorded steps only: a replay's species() puts the state before the first step in front of them
        counts = run.bulk_counts(sp) if hasattr(run, "bulk_counts") else None
        if counts is None:
            return "this run kept no count for that species"
        return (np.asarray(run.times, dtype=float), np.asarray(counts, dtype=float))
    t = history_table(run, ["global_time", column])
    if column not in t.column_names:
        return "this run did not keep that field"
    v = t[column].to_numpy(zero_copy_only=False)
    if v.dtype == object:
        if any(isinstance(x, (list, tuple, np.ndarray)) for x in v if x is not None):
            return "that field holds a list per time step; summarize reads one number per time step"
        texts = list(dict.fromkeys(x for x in v if isinstance(x, str)))
        if texts:
            return ("that field holds text, not a number: " + ", ".join(f'"{x}"' for x in texts[:MAX_ITEMS])
                    + (", …" if len(texts) > MAX_ITEMS else ""))
        v = np.array([np.nan if x is None else x for x in v], dtype=float)
    return (np.asarray(t["global_time"].to_numpy(), dtype=float), np.asarray(v, dtype=float))


BEFORE_MEANING = ("the count in the state the run started from, before its first time step: not a recorded time step, so "
                  "it is not in first, min, max, mean or the change")


def _before_first_step(run, species: str) -> "float | None":
    """A molecule's count in the state a replay started from; None for a run that does not keep that state."""
    i = (getattr(run, "species_index", None) or {}).get(species)
    initial = getattr(run, "initial", None)
    return None if i is None or initial is None else _num(initial[i])


def _window(time: np.ndarray, t0, t1) -> "tuple[np.ndarray, str | None]":
    if not len(time):
        return np.zeros(0, bool), "the run recorded no time steps"
    lo, hi = float(time.min()), float(time.max())
    a = lo if t0 is None else float(t0)
    b = hi if t1 is None else float(t1)
    if a > b:
        return np.zeros(len(time), bool), f"the window starts after it ends ({a} > {b})"
    sel = (time >= a) & (time <= b)
    if not sel.any():
        return sel, f"no recorded time point in [{a}, {b}] s; this generation recorded [{lo}, {hi}] s"
    return sel, None


def summarize(run, refs: Refs, meas: "dict | None", column: str, t0=None, t1=None,
              failed_checks: "list | None" = None) -> dict:
    """One recorded column (or ``bulk:<species>``) over [t0, t1] s, as a few numbers."""
    f = None
    if column.startswith("bulk:"):
        meaning = {"unit": "count", "meaning": COUNT_MEANING, "time": CLOCK}
    else:
        f, cand = resolve(meas or {}, column)
        if f is None:
            return {"refused": "not an exact field_path",
                    "field_path": column, "candidates": cand,
                    "what_to_do": "ask the user which one they mean, or pick one exactly as listed; never guess"
                    if cand else "no field matches; list this run's fields with signals"}
        if not f.get("recorded"):
            return {"refused": "not recorded", "field_path": column, "cite": cite(run, refs, column),
                    "what_to_say": "this run did not record that field; it can be recorded by running again "
                                   "with it kept, or by replaying the generation in the Explorer"}
        meaning = _meaning(f)
    got = _read(run, column)
    if isinstance(got, str):
        return {"refused": got, "field_path": column, "cite": cite(run, refs, column)}
    time, v = got
    sel, why = _window(time, t0, t1)
    if why:
        return {"refused": why, "field_path": column, "cite": cite(run, refs, column, (t0, t1))}
    tt, vv = time[sel], v[sel]
    ok = np.isfinite(vv)
    a, b = float(tt[0]), float(tt[-1])
    out = {"field_path": column, "label": (f or {}).get("label") or column,
           "window_s": [a, b], "ticks_in_window": int(sel.sum()), "ticks_without_value": int((~ok).sum()),
           "meaning": meaning}
    if not ok.any():
        out["refused"] = "no value recorded in this window (every time step is empty), so there is nothing to summarize"
    else:
        tk, vk = tt[ok], vv[ok]
        i_min, i_max = int(np.argmin(vk)), int(np.argmax(vk))
        out["values"] = {
            "first": {"t_s": float(tk[0]), "value": float(vk[0])},
            "last": {"t_s": float(tk[-1]), "value": float(vk[-1])},
            "min": {"t_s": float(tk[i_min]), "value": float(vk[i_min])},
            "max": {"t_s": float(tk[i_max]), "value": float(vk[i_max])},
            "mean": float(vk.mean()),
            "change_last_minus_first": float(vk[-1] - vk[0]),
            # the arithmetic an answer would otherwise do itself: cited here, so it can be checked
            "change_percent": float((vk[-1] - vk[0]) / vk[0] * 100) if vk[0] != 0 else None,
            "fold_change_last_over_first": float(vk[-1] / vk[0]) if vk[0] != 0 else None,
            "constant": bool(vk.min() == vk.max()),
        }
        if vk[0] == 0:
            out["derived_note"] = "the first value is 0, so there is no percent or fold change"
        before = _before_first_step(run, column[5:]) if column.startswith("bulk:") and sel[0] else None
        if before is not None and before != float(vk[0]):
            out["before_first_step"] = {"value": before, "meaning": BEFORE_MEANING}
        if (~ok).any():
            out["values_note"] = "computed over the time steps that recorded a value only; empty time steps were not filled"
    flags = list(getattr(run, "gen_flags", None) or [])
    from viva_wholecell_explorer.anomalies import ends_flag
    cut = ends_flag(getattr(run, "ends", None), (getattr(run, "meta", None) or {}).get("divided"))
    if cut and cut["code"] not in {f["code"] for f in flags}:
        flags.append(cut)
    if flags:
        out["generation_flags"] = flags[:MAX_ITEMS]
    if failed_checks:
        out["caveats"] = failed_checks[:MAX_ITEMS]
    out["cite"] = cite(run, refs, column, (a, b))
    return out


def compare(run_a, run_b, refs: Refs, meas_a, meas_b, column: str, t0=None, t1=None,
            failed_a=None, failed_b=None) -> dict:
    """The same column and window in two runs. When the runs were built from different model data
    (simulation data hashes differ, or either is unknown) that is said first, and no differences
    are given: the same field can mean something else in another build."""
    ha = (getattr(run_a, "meta", {}) or {}).get("sim_data_sha256")
    hb = (getattr(run_b, "meta", {}) or {}).get("sim_data_sha256")
    same = None if not (ha and hb) else ha == hb
    sa = summarize(run_a, refs, meas_a, column, t0, t1, failed_a)
    sb = summarize(run_b, refs, meas_b, column, t0, t1, failed_b)
    out = {"same_model": same}
    if same is not True:
        out["warning"] = ("these runs were built from DIFFERENT model data (simulation data hashes differ): "
                          "values are shown side by side but not subtracted" if same is False else
                          "whether these runs used the same model data is unknown (a run does not record "
                          "its simulation data hash): values are shown side by side but not subtracted")
    out["a"], out["b"] = sa, sb
    if same is True and "values" in sa and "values" in sb:
        va, vb = sa["values"], sb["values"]
        out["differences_b_minus_a"] = {k: vb[k]["value"] - va[k]["value"] for k in ("first", "last", "min", "max")}
        out["differences_b_minus_a"]["mean"] = vb["mean"] - va["mean"]
        if sa["window_s"] != sb["window_s"]:
            out["window_note"] = "the two runs recorded different time steps in this window; see each window_s"
    return out


# --------------------------------------------------------------------------- #
# where a field comes from; what the checks say
# --------------------------------------------------------------------------- #

def source(run, refs: Refs, meas: dict, column: str) -> dict:
    if column.startswith("bulk:"):
        return {"field_path": column, "from": "the run's bulk molecule counts (bulk__count, by bulk__id)",
                "meaning": {"unit": "count", "meaning": COUNT_MEANING},
                "writers_note": "every process that changes this species writes to it; which one changed it "
                                "when is the ledger's to say (a replay), and is accounting, not cause",
                "cite": cite(run, refs, column)}
    f, cand = resolve(meas, column)
    if f is None:
        return {"refused": "not an exact field_path", "field_path": column, "candidates": cand}
    parts = column.split("__")
    # without the model's process catalog nobody knows the writers: say so, never an empty list
    known = bool((meas or {}).get("declared"))
    writers = (f.get("writers") or [])[:MAX_ITEMS] if known else None
    return {"field_path": column, "label": f.get("label"), "listener": f.get("listener"),
            "listener_field": parts[-1] if column.startswith("listeners__") else None,
            "area": f.get("area"), "written_by": writers,
            **({} if known else {"written_by_note": "unknown: the model's process catalog is not available "
                                                    "here, so which processes write this cannot be said"}),
            "recorded_in_this_run": bool(f.get("recorded")),
            "list_per_tick": bool(f.get("array")),
            "about_molecules": [x.get("name") or x.get("id") for x in (f.get("links") or [])][:MAX_ITEMS],
            "meaning": _meaning(f),
            "cite": cite(run, refs, column)}


# --------------------------------------------------------------------------- #
# what caused a change: only what the run's record or the model says
# --------------------------------------------------------------------------- #

def _species_id(molecule: str) -> str:
    return str(molecule or "").strip().removeprefix("bulk:")


def changed_by(run, refs: Refs, molecule: str, t0: "float | None" = None, t1: "float | None" = None,
               replays: "list | None" = None) -> dict:
    """Which processes made and used one molecule over a window, from a replay's record: each process's
    gross made and used and its net, and the count at the window's start and end. The nets add up to
    the change (checked here and said). A run's own output does not record this: refused, naming any
    replays of that generation."""
    sp = _species_id(molecule)
    if not all(hasattr(run, a) for a in ("species_index", "offsets", "tick", "writer", "delta", "times", "writers")) \
            or not getattr(run, "writers", None):
        return {"refused": "this run's own output does not record which process changed a molecule; a replay of "
                           "the generation with the Explorer's recorder does",
                "replays_of_this_generation": (replays or [])[:MAX_ITEMS],
                "what_to_do": "ask on a replay listed here (runs tool); if none, say a replay is needed "
                              "(the lineage page's Replay button) and do not guess the cause"}
    i = run.species_index.get(sp)
    if i is None and sp in (getattr(run, "repeated_ids", None) or {}):
        return {"refused": f"{sp} is {molecule_ids.why_missing(run, sp)}", "what_to_do": "say so; do not guess which row is right"}
    if i is None:
        return {"refused": f"{sp} is not a molecule this replay records (an exact id is needed, compartment "
                           "included, e.g. MONOMER0-160[c])",
                "what_to_do": "find the id with the signals tool (its molecules are bulk:<id>)"}
    times = np.asarray(run.times, dtype=float)
    n = len(times)
    if n == 0:
        return {"refused": "this replay has no verified time steps"}
    if t0 is not None and t1 is not None and t0 > t1:
        return {"refused": f"the window starts ({t0} s) after it ends ({t1} s)"}
    k0 = 0 if t0 is None else int(np.searchsorted(times, t0, side="left"))
    k1 = n - 1 if t1 is None else int(np.searchsorted(times, t1, side="right")) - 1
    if k1 < k0:
        return {"refused": f"no verified time step in this window; this replay covers {times[0]:g} to {times[-1]:g} s"}
    lo, hi = int(run.offsets[i]), int(run.offsets[i + 1])
    tick, writer, delta = np.asarray(run.tick[lo:hi]), np.asarray(run.writer[lo:hi]), np.asarray(run.delta[lo:hi])
    keep = tick < n
    tick, writer, delta = tick[keep], writer[keep], delta[keep]
    counts = int(run.initial[i]) + np.cumsum(np.bincount(tick, weights=delta, minlength=n)).astype(np.int64)
    start = int(run.initial[i]) if k0 == 0 else int(counts[k0 - 1])
    end = int(counts[k1])
    sel = (tick >= k0) & (tick <= k1)
    rows = []
    for w in np.unique(writer[sel]):
        d = delta[sel & (writer == w)]
        made, used = int(d[d > 0].sum()), int(-d[d < 0].sum())
        rows.append({"process": run.writers[int(w)].get("label") or run.writers[int(w)]["path"],
                     "path": run.writers[int(w)]["path"],
                     "made": made, "used": used, "net": made - used,
                     "active_ticks": int(np.unique(tick[sel & (writer == w)]).size)})
    rows.sort(key=lambda r: -(r["made"] + r["used"]))
    shown, rest = rows[:MAX_ITEMS], rows[MAX_ITEMS:]
    out = {"molecule": sp, "window_s": [float(times[k0 - 1]) if k0 > 0 else 0.0, float(times[k1])],
           "ticks_in_window": int(k1 - k0 + 1), "count_at_start": start, "count_at_end": end,
           "change": end - start, "processes": shown,
           "accounts_for_change": sum(r["net"] for r in rows) == end - start,
           "how_to_read": "made and used are what each process added and removed in this window (gross); net = "
                          "made - used. The nets add up to the change. This is what the simulation did, time step by "
                          "time step; say it as that, not as a claim about the cell outside the model.",
           "where_in_explorer": "the molecule's page, panel 'Production and consumption by process' (opened by this cite's link)",
           "cite": cite(run, refs, f"bulk:{sp}", (t0, t1), kind="writers",
                        # the processes the chat's buttons open: the three that changed it most, net
                        data={"places": [{"label": r["process"], "path": r["path"]}
                                         for r in sorted(rows, key=lambda r: -abs(r["net"]))[:3] if r["net"]]})}
    if k0 == 0 and start != int(counts[0]):
        out["first_recorded"] = {"t_s": float(times[0]), "value": int(counts[0])}
        out["count_at_start_note"] = ("count_at_start is the state before the first time step, so that the nets add up from "
                                      "it; it is not a recorded time step. The first recorded count is first_recorded")
    if rest:
        out["other_processes"] = {"n": len(rest), "made": sum(r["made"] for r in rest),
                                  "used": sum(r["used"] for r in rest), "net": sum(r["net"] for r in rest)}
    if not rows:
        out["note"] = "no process changed it in this window"
    return out


TF_EFFECT = {"0CS": "always active", "1CS": "active when bound to its ligand", "2CS": "active when phosphorylated"}


def regulated_by(run, refs: Refs, reg: "dict | None", molecule: str, resolve, search=None,
                 model: "str | None" = None) -> dict:
    """What a model says controls a gene, its protein or its transcription unit: each transcription unit it
    is on, the transcription factors acting on each (fold change in the unit's initiation when bound; above 1
    activates, below represses), the ppGpp response and the basal initiation probability. Model data, not
    what a run did. ``run``: the run whose model it is; or None, with ``model`` naming the model (``model_key``),
    for a question asked with no run."""
    if not reg:
        return {"refused": "the model's regulation is not available here (its cache could not be read)"}
    eid = _species_id(molecule)
    eid = re.sub(r"\[[a-z]{1,3}\]$", "", eid)
    r = resolve(reg, eid)
    if not r["tus"]:
        cand = [{"id": h.get("id"), "name": h.get("name")} for h in (search(eid) if search else [])][:10]
        return {"refused": f"{eid} is not a gene, protein or transcription unit the model's regulation covers",
                **({"candidates": cand} if cand else {}),
                "what_to_do": "ask which of these they mean, or find the id with the signals tool"}
    tfs, units = reg["tfs"], []
    for u in r["tus"][:MAX_ITEMS]:
        t = reg["tus"][u]
        acting = sorted(t.get("tfs") or [], key=lambda x: -abs(math.log(max(x["fold_bound"], 1e-3))))
        units.append({
            "unit": t["id"],
            "genes": [reg["cistrons"][c]["gene_id"] for c in t["cistrons"]],
            "basal_initiation_probability": t["basal_prob"],
            "ppgpp_fold": t.get("ppgpp_fold"),
            "transcription_factors": [{
                "tf": tfs[x["tf"]]["id"], "gene": tfs[x["tf"]].get("gene"),
                "fold_when_bound": x["fold_bound"],
                "effect": "activates" if x["fold_bound"] > 1 else "represses" if x["fold_bound"] < 1 else "no change",
                "tf_active": tfs[x["tf"]].get("type_label") or TF_EFFECT.get(tfs[x["tf"]].get("type"), tfs[x["tf"]].get("type"))}
                for x in acting[:MAX_ITEMS]],
            **({"autoregulation": t["autoreg"]["label"]} if t.get("autoreg") else {})})
    return {"molecule": eid, "units": units,
            "how_to_read": "this is the model's regulation (what it was built with), not what a run did: fold_when_bound"
                           " multiplies the unit's initiation probability while that factor is bound to it; ppgpp_fold "
                           "is the unit's expression with ppGpp relative to without. Say it as what the model says.",
            "where_in_explorer": "the molecule's page, its regulation section (opened by this cite's link)",
            "cite": cite(run, refs, f"regulation:{eid}", None, kind="regulation") if run is not None
            else cite_model(model, refs, f"regulation:{eid}", kind="regulation")}


# --------------------------------------------------------------------------- #
# panels for the Explorer's Plots page: checked, never filled in
# --------------------------------------------------------------------------- #

MAX_PLOT_ITEMS = 12
_KIND = {"molecules": "count", "copies": "count"}


def _plot_item(run, meas, item: str, reaction=None, name_of=None) -> dict:
    """One thing to plot, as this run has it: {id, label, unit, kind, peak} or {refused, candidates?}."""
    item = str(item).strip()
    if item.startswith("reaction:"):
        got = reaction(item[9:]) if reaction else None
        if not isinstance(got, dict):
            return {"refused": got or "no rate series for this reaction in this run (only metabolic reactions have one)"}
        v = np.asarray(got["rate"], dtype=float)
        return {"id": item, "label": item[9:], "unit": "reactions/s", "values": v}
    if item.startswith("unique:"):
        u = run.unique(item[7:]) if hasattr(run, "unique") else None
        if not u or not u.get("count"):
            return {"refused": "this run did not record it: unique molecules are recorded only in replays"}
        return {"id": item, "label": item[7:].replace("_", " "), "unit": "count", "values": np.asarray(u["count"], dtype=float)}
    if item.startswith("bulk:"):
        got = _read(run, item)
        if isinstance(got, str):
            return {"refused": got}
        return {"id": item, "label": (name_of(item[5:]) if name_of else None) or item[5:], "unit": "count", "values": got[1]}
    f, cand = resolve(meas, item)
    if f is None:
        return {"refused": "not a field of this run (an exact field_path, bulk:<species>, unique:<type> or "
                           "reaction:<id> is needed)", **({"candidates": cand} if cand else {})}
    if not f.get("recorded"):
        return {"refused": "the model declares this field but this run did not record it"}
    if f.get("array"):
        return {"refused": "this field holds a list per time step, not one series"}
    got = _read(run, f["column"])
    if isinstance(got, str):
        return {"refused": got}
    return {"id": f["column"], "label": f.get("label") or f["column"], "unit": f.get("unit") or "", "values": got[1]}


def plot(run, refs: Refs, meas: "dict | None", panels: str, reaction=None, name_of=None) -> dict:
    """Check what to put on the Explorer's Plots page, for this run: each item a recorded field, a molecule's
    count (bulk:<species>), a unique molecule's count (unique:<type>) or a metabolic reaction's rate
    (reaction:<id>). Panels are separated by ';', items overlaid on one panel by ','. Two items share a panel
    only in the same unit; ranges far apart are said. Nothing is added to the page: the user adds them."""
    groups = [[x.strip() for x in g.split(",") if x.strip()] for g in str(panels or "").split(";")]
    groups = [g for g in groups if g]
    n = sum(len(g) for g in groups)
    if not n:
        return {"refused": "nothing to plot: give panels, e.g. bulk:MONOMER0-160[c];listeners__mass__cell_mass"}
    if n > MAX_PLOT_ITEMS:
        return {"refused": f"{n} items: at most {MAX_PLOT_ITEMS} at a time"}
    refused, notes, out_panels, labels = [], [], [], {}
    for g in groups:
        ok = []
        for item in g:
            x = _plot_item(run, meas, item, reaction, name_of)
            if "refused" in x:
                refused.append(dict(x, item=item))
                continue
            v = x.pop("values")
            v = v[np.isfinite(v)]
            x["kind"] = _KIND.get(x["unit"], x["unit"]) or ("count" if v.size and np.all(v == np.round(v)) else "")
            x["peak"] = float(np.abs(v).max()) if v.size else 0.0
            ok.append(x)
        if not ok:
            continue
        panel, own = [ok[0]], []
        for x in ok[1:]:                     # overlaid only on one kind of quantity; anything else gets its own panel, after
            first = panel[0]
            if not x["kind"] or x["kind"] != first["kind"]:
                notes.append(f"{x['label']} is not overlaid on {first['label']}: different units "
                             f"({x['kind'] or 'no unit'} and {first['kind'] or 'no unit'}); it gets its own panel")
                own.append([x])
                continue
            lo, hi = sorted([x["peak"], first["peak"]])
            if lo > 0 and hi / lo > 10:
                notes.append(f"{x['label']} and {first['label']} share a unit but their ranges are about "
                             f"{round(hi / lo)}x apart: the smaller will look flat")
            panel.append(x)
        out_panels += [panel] + own
    if not out_panels:
        return {"refused": "none of these can be plotted for this run", "items": refused}
    for p in out_panels:
        for x in p:
            labels[x["id"]] = {"label": x["label"], "unit": x["unit"]}
    data = {"plot_panels": [[x["id"] for x in p] for p in out_panels], "labels": labels}
    rid = refs.make(getattr(run, "name", None), None, None, None, kind="plot", data=data)
    return {"panels": [{"items": [{k: x[k] for k in ("id", "label", "unit")} for x in p], "overlaid": len(p) > 1}
                       for p in out_panels],
            **({"not_plotted": refused} if refused else {}), **({"notes": notes} if notes else {}),
            "how_to_use": ("cite cite.ref in the answer: the chat then shows an 'Add to Plots' button that adds these "
                           "panels to the user's Plots page (nothing is added until they click it). Name what was not "
                           "plotted and why, and repeat the notes."),
            "cite": dict(_run_record(run), ref=f"[ref:{rid}]", what="panels for the Plots page")}


def _numbers(o) -> list:
    """Every number in an answer (not its citation), for checking one cited as a whole."""
    if isinstance(o, bool) or o is None:
        return []
    if isinstance(o, (int, float)):
        return [float(o)]
    if isinstance(o, dict):
        return [x for k, v in o.items() if k != "cite" for x in _numbers(v)]
    if isinstance(o, (list, tuple)):
        return [x for v in o for x in _numbers(v)]
    return []


def failed(checks_list: "list | None") -> list:
    """The checks that failed, short: each says which pages (and so which numbers) it affects."""
    return [{"check": c.get("id"), "what": c.get("what"), "affects": c.get("affects"), "detail": c.get("detail")}
            for c in (checks_list or []) if c.get("ok") is False]


def checks(run, refs: Refs, checks_list: "list | None") -> dict:
    cl = checks_list or []
    return {"failed": failed(cl)[:MAX_ITEMS],
            "not_testable": sum(1 for c in cl if c.get("ok") is None),
            "passed": sum(1 for c in cl if c.get("ok") is True),
            "note": "a failed check means the numbers on the pages it affects may be wrong for this run; "
                    "say so beside any such number",
            "cite": cite(run, refs, kind="checks")}


# --------------------------------------------------------------------------- #
# checking an answer against what it cites
# --------------------------------------------------------------------------- #

_REF = re.compile(r"\[ref:(r[0-9a-f]{8})\]")
_NUMBER = re.compile(r"(?<![\w.])[-+−]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?:[eE][-+]?\d+)?")
# a name with digits in it, not a measurement: starts with a letter (MONOMER0-160[c], RXN0-7444, PD03831,
# b3702, EG10235_RNA), or is letters, a hyphen and digits (the strain K-12, a plasmid named like it); removed
# before numbers are read. A bare or signed number (600, 0-600, -12, 3.2e3) is kept: it starts with a digit
# or a sign, never a letter. A run's name (recorded:<lineage>:<generation>) is a name too, its generation included.
_IDENT = re.compile(r"\brecorded:[A-Za-z0-9_.\-]+(?::\d+)?"
                    r"|\b(?:[A-Za-z][A-Za-z0-9_]*\d[A-Za-z0-9_]*|[A-Za-z]+-\d[A-Za-z0-9_]*)(?:-[A-Za-z0-9_]+)*"
                    r"(?:\[[A-Za-z]{1,3}\])?")
_CODE = re.compile(r"`[^`]*`")      # `MONOMER0-160[c]`, `listeners__mass__dry_mass`: names, not measurements
_COUNTING = re.compile(r"(generation|gen|seed|seeds|step|steps|tick|ticks|run|runs)\s*$", re.I)
_LIST_MARKER = re.compile(r"(?m)^[ \t]*\d{1,3}[.)](?=[ \t])")     # "1. " starting a line: a list's numbering, not a claim
_SENTENCE = re.compile(r"(?<=[.!?])\s+(?=[A-Z(\[`*_-])|\n+")


def _parse(s: str) -> "tuple[float, int]":
    s = s.replace(",", "").replace("−", "-")
    d = len(s.split(".", 1)[1].split("e")[0].split("E")[0]) if "." in s else 0
    return float(s), d


def _rounded(written: str) -> bool:
    """A number written as rounded to significant figures: in e-notation (2.1e3) or a whole number ending in
    zero (1,310; 600). Any other number states every digit it means (674.47, 4,321)."""
    w = written.replace(",", "").lstrip("-+−")
    return "e" in w.lower() or ("." not in w and len(w) > 1 and w.endswith("0"))


def _matches(x: float, decimals: int, allowed: list, written: str = "") -> bool:
    """``x`` (written with ``decimals`` places) equals a cited value rounded the same way. Only a number
    written as rounded may also be within 0.5% of it: 4,322 is not 4,321, nor 674.00 674.47."""
    loose = _rounded(written)
    for v in allowed:
        if v is None:
            continue
        if round(v, decimals) == x or round(abs(v), decimals) == abs(x):
            return True
        if loose and v != 0 and abs(abs(x) - abs(v)) / abs(v) <= 0.005:   # significant-figure rounding
            return True
    return False


def screen_numbers(screen: dict) -> list:
    """The numbers a page showed (its visible text, headings and marked items), read the way an answer's are:
    names with digits in them (K-12, MG1655, PD03831) are not numbers."""
    parts = [screen.get("title") or "", *(screen.get("headings") or []), screen.get("text") or ""]
    for m in screen.get("marked") or []:
        parts += m.get("items") or []
    bare = _IDENT.sub(" ", _CODE.sub(" ", " ".join(str(p) for p in parts)))
    return [_parse(m.group(0))[0] for m in _NUMBER.finditer(bare)]


def _allowed(summary: dict) -> list:
    if "plot_panels" in summary:                         # a plot result states no number of its own
        return []
    if "comparison" in summary:                          # a saved comparison of variants: every number it states
        return _numbers(summary)
    if "used_by" in summary:                             # a parameter: every number it states
        return _numbers(summary)
    if "processes" in summary or "units" in summary:     # changed_by / regulated_by: every number they state
        v = _numbers(summary)
        return v + [x / 60.0 for x in (summary.get("window_s") or []) if x is not None]
    if "screen" in summary:                   # what the page showed when it was cited
        return screen_numbers(summary["screen"] or {})
    if "not_testable" in summary:             # the run's data checks: how many failed, could not run, passed
        return [len(summary.get("failed") or []), summary.get("not_testable"), summary.get("passed")]
    vals = list((summary.get("window_s") or []))
    v = summary.get("values") or {}
    for k in ("first", "last", "min", "max"):
        if k in v:
            vals += [v[k]["value"], v[k]["t_s"], v[k]["t_s"] / 60.0]
    for k in ("mean", "change_last_minus_first", "change_percent", "fold_change_last_over_first"):
        if k in v:
            vals.append(v[k])
    vals += _numbers(summary.get("before_first_step"))
    vals += [summary.get("ticks_in_window"), (summary.get("cite") or {}).get("generation")]
    for w in summary.get("window_s") or []:
        vals.append(w / 60.0)
    return vals


def check_answer(text: str, refs: Refs, recompute) -> dict:
    """Every number in ``text`` is either matched by a value it cites or flagged.

    ``recompute(ref_record) -> summary dict`` re-reads the run (so a number is checked against the data
    now, not against what a tool said earlier). A sentence's numbers are checked against the refs in that
    sentence; a sentence with numbers and no ref has them flagged as uncited. Small integers after
    "generation", "seed", "tick" and the like are counting words, not measurements, and are skipped."""
    sentences = [s for s in _SENTENCE.split(_LIST_MARKER.sub(" ", text or "")) if s.strip()]
    cache: dict = {}
    out = {"sentences": [], "unknown_refs": [], "mismatches": 0, "uncited": 0, "matched": 0}
    # a number whose own sentence cites nothing (or something else) may repeat a value the answer cites
    # elsewhere ("the highest was the end value, at t = 600 s"): that is checked against every ref in it
    for rid in dict.fromkeys(_REF.findall(text or "")):
        if rid not in cache:
            rec = refs.get(rid)
            cache[rid] = recompute(rec) if rec else None
            if rec is None:
                out["unknown_refs"].append(rid)
    anywhere = [x for sm in cache.values() if sm is not None for x in _allowed(sm)]
    for s in sentences:
        rids = _REF.findall(s)
        summaries = []
        for rid in rids:
            if cache.get(rid) is not None:
                summaries.append((rid, cache[rid]))
        allowed = [x for _, sm in summaries for x in _allowed(sm)]
        bare = _IDENT.sub(" ", _CODE.sub(" ", _REF.sub(" ", s)))
        items = []
        for m in _NUMBER.finditer(bare):
            if _COUNTING.search(bare[:m.start()]):
                continue
            x, d = _parse(m.group(0))
            if summaries and _matches(x, d, allowed, m.group(0)):
                status = "matches"
            elif _matches(x, d, anywhere, m.group(0)):
                status = "matches data cited elsewhere in the answer"
            elif not rids:
                status = "uncited"
            elif not summaries:
                status = "ref not found"
            else:
                status = "does not match the cited data"
            out["matched" if status.startswith("matches") else "uncited" if status == "uncited" else "mismatches"] += 1
            items.append({"number": m.group(0), "status": status})
        if items or rids:
            out["sentences"].append({"text": s.strip()[:400], "refs": rids, "numbers": items[:MAX_ITEMS],
                                     "refused": [rid for rid, sm in summaries if sm.get("refused")]})
    out["sentences"] = out["sentences"][:200]
    out["ok"] = out["mismatches"] == 0 and out["uncited"] == 0 and not out["unknown_refs"]
    return out
