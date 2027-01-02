"""The Explorer's ``/api/ask/*`` routes: :mod:`viva_wholecell_explorer.ask` served over HTTP.

Read-only except two POSTs that only the Explorer's own page sends: ``focus`` (what the page is
showing now, so a chat can ask "about this") and ``check`` (check a pasted answer against what it
cites). The workbench plugin (``v2ecoli.workbench_plugin``) forwards its GET routes here.

GET  /api/ask/runs?query=&limit=              runs and lineages this Explorer can open
GET  /api/ask/signals?run=&query=&limit=      the run's fields (and molecules the query names)
GET  /api/ask/summarize?run=&field=&t0=&t1=   one field over a window, as a few cited numbers
GET  /api/ask/compare?run_a=&run_b=&field=&t0=&t1=
GET  /api/ask/source?run=&field=              where a field comes from
GET  /api/ask/checks?run=                     the run's failed data checks
GET  /api/ask/groups?comparison=&molecule=    a saved comparison of variants, or one molecule in it
GET  /api/ask/contributions?comparison=&molecule=&contrast=&process=   that molecule's difference, split by process
     (or ?run=&compare_with=&molecule=: between two runs, as Compare with compares them)
GET  /api/ask/parameter?parameter=            one of the model's own parameters, and where it is used
GET  /api/ask/focus                           what the Explorer page is showing (set by the page)
GET  /api/ask/ref?id=                         what a [ref:…] cites
POST /api/ask/focus  {run, compare_with, showing, fields, window_s, page, screen}
POST /api/ask/check  {text}
"""
from __future__ import annotations

import math
import re
import threading
import time
from pathlib import Path

from viva_wholecell_explorer import ask
from viva_wholecell_explorer import lineages as lineages_mod
from viva_wholecell_explorer import measurements as measurements_mod
from viva_wholecell_explorer import regulation as regulation_mod

REFS = ask.Refs(None)          # main() points it at <index-dir>/ask/refs.json
_FOCUS: dict = {}
_FOCUS_LOCK = threading.Lock()
FOCUS_STALE_S = 30 * 60
SHOWING = ("run", "compare_with", "difference")
SCREEN_TEXT_MAX = 4000         # characters of the page's visible text kept with the focus


def _str(v, n: int) -> "str | None":
    return str(v)[:n] if isinstance(v, str) and v.strip() else None


def _screen(v) -> "dict | None":
    """What the page drew when the question was sent: its visible text and headings, and the visible items
    each highlight marks, with what that highlight means (written by the page from its own code). Only
    strings are kept, each capped: it is a description to quote from, never data to compute with."""
    if not isinstance(v, dict):
        return None
    marked = []
    for m in (v.get("marked") or [])[:10]:
        if isinstance(m, dict) and _str(m.get("meaning"), 400):
            items = [x[:120] for x in (m.get("items") or [])[:30] if isinstance(x, str) and x.strip()]
            if items:
                marked.append({"look": _str(m.get("look"), 80), "meaning": m["meaning"][:400], "items": items})
    return {"title": _str(v.get("title"), 200),
            "headings": [x[:200] for x in (v.get("headings") or [])[:20] if isinstance(x, str) and x.strip()],
            "marked": marked,
            "text": _str(v.get("text"), SCREEN_TEXT_MAX)}


def _float(qs, key):
    v = qs.get(key)
    if v in (None, ""):
        return None
    try:
        return float(v)
    except ValueError:
        raise ValueError(f"{key} must be a number of seconds")


def _open(h, name: str):
    """(run, None) or (None, a refusal). Uses the run's own model, as every Explorer page does."""
    qs = {"run": name}
    if name and name not in h.runs and hasattr(h.runs, "refresh"):
        h.runs.refresh()
    run = h._run(qs) if name else None
    if run is None:
        err, _ = h._no_run(qs)
        return None, {"refused": err.get("error") or "no such run",
                      "what_to_do": "list the runs this Explorer can open with the runs tool; never guess a name"}
    h._use(h.models.for_run(run))
    return run, None


def _meas(h, run) -> dict:
    try:
        cat = h.catalog() if h.catalog else None
    except Exception:                      # noqa: BLE001 -- without the catalog: what the run recorded
        cat = None
    v, code = h._recorded({"run": run.name})
    return measurements_mod.measurements(cat, v if code == 200 else None)


def _failed(h, run) -> list:
    try:
        v, code = h._checks({"run": run.name})
    except Exception:                      # noqa: BLE001 -- checks that cannot run are not failures
        return []
    return ask.failed(v.get("checks")) if code == 200 else []


def _molecules(h, run, query: "str | None") -> "list | None":
    """Model species the query names whose count this run kept, as bulk:<id>; None when the
    run kept no counts at all."""
    has = bool(getattr(run, "species_index", None)) or bool(getattr(run, "column_of", None))
    if not has:
        return None
    if not query or len(query.strip()) < 2:
        return []
    out = []
    for hit in h.index.search(query, 12):
        e = h.index.entries.get(hit.get("id"), {})
        for c in e.get("compartments") or []:
            sp = c.get("species")
            if sp and run.bulk_counts(sp) is not None:
                out.append({"field_path": f"bulk:{sp}", "name": e.get("short") or e.get("name") or hit.get("id"),
                            "kind": e.get("kind")})
    return out[:ask.MAX_ITEMS]


def _species_name(h, sp: str) -> "str | None":
    """A species' name as the Explorer shows it (its compartment added unless cytosol), or None."""
    import re as _re
    m = _re.match(r"^(.*?)(?:\[([a-z]{1,3})\])?$", sp)
    e = (getattr(getattr(h, "index", None), "entries", None) or {}).get(m.group(1))
    name = e and (e.get("short") or e.get("name"))
    return f"{name}{f' [{m.group(2)}]' if m.group(2) and m.group(2) != 'c' else ''}" if name else None


def _rate(h, run, rid):
    """A metabolic reaction's per-tick rate in this run ({rate}), or why there is none."""
    idx = getattr(h, "index", None)
    r = idx.reaction(rid) if idx is not None and hasattr(idx, "reaction") else None
    if r is None:
        return "not a reaction of this model"
    if r.get("type") != "metabolic":
        return "only metabolic reactions have a rate series (this one is not)"
    rates, _ = h._rates_for({"run": run.name}, {}) if hasattr(h, "_rates_for") else (None, None)
    sr = rates.series(rid) if rates is not None else None
    if sr:
        return {"rate": sr["rate"]}
    own = h._own_rates(h._run({"run": run.name}), {}) if rates is None and hasattr(h, "_own_rates") else None
    return (f"this run recorded its flux in {own.unit or 'an unstated unit'}, not as reactions per second: it is drawn on the reaction's own page"
            if own is not None and own.series(rid) else "this run has no rate series for it")


def _regulation(h):
    try:
        return h.regulation() if getattr(h, "regulation", None) else None
    except Exception:                      # noqa: BLE001 -- a model whose regulation cannot be built: none
        return None


def _replays_of(h, run) -> list:
    """Replays (runs with the Explorer's record) of this run's generation, by name."""
    m = getattr(run, "meta", {}) or {}
    rec = m.get("recorded") or {}
    lin = str(rec.get("lineage") or "")
    exp = rec.get("experiment_id") or (Path(lin).name if lin else None)
    gen = rec.get("generation", m.get("generation"))
    out = []
    for r in getattr(h.runs, "values", lambda: [])():
        rp = (getattr(r, "meta", {}) or {}).get("replay") or {}
        if rp and rp.get("experiment_id") == exp and rp.get("generation") == gen:
            out.append(r.name)
    return out


def _runs(h, qs) -> dict:
    from viva_wholecell_explorer.server import LINEAGE_ROOTS, discover_lineages
    if hasattr(h.runs, "refresh"):
        h.runs.refresh()
    words = ask._tokens(qs.get("query", ""))
    try:
        limit = max(1, min(int(qs.get("limit", 25)), ask.MAX_ITEMS))
    except ValueError:
        limit = 25
    rows = []
    for L in discover_lineages(LINEAGE_ROOTS, h.runs):
        meta = lineages_mod.lineage_meta(Path(L["path"])) or {}
        kept = meta.get("kept")
        rows.append({"lineage": L["name"], "label": L["label"], "variant": L.get("variant"), "seed": L.get("seed"),
                     "generations": L.get("generations"), "kept": kept,
                     "openable": kept not in (None, "saved states only"),
                     "run_name": f"recorded:{L['name']}:<generation>",
                     "flagged_generations": (L.get("flagged") or [])[:ask.MAX_ITEMS]})
    for r in h.runs.values():
        rows.append({"lineage": None, "label": r.name, "generations": 1, "kept": "Explorer recording",
                     "openable": True, "run_name": r.name, "generation": r.meta.get("generation")})
    hits = [r for r in rows if all(w in " ".join(ask._tokens(f"{r['label']} {r['lineage']} {r['run_name']}"))
                                   for w in words)]
    return {"total": len(hits), "truncated": len(hits) > limit, "runs": hits[:limit],
            "how_to_use": "a lineage's generation N is the run named recorded:<lineage>:N; open only "
                          "generations that exist (1..generations) and runs marked openable"}


def get(h, path: str, qs: dict):
    """Answer one GET under /api/ask/. Every answer is 200 with either data or ``refused``: a refusal is
    an answer the chat must relay, not an error."""
    return h._json(*answer(h, path[len("/api/ask/"):], qs))


def answer(h, name: str, qs: dict) -> "tuple[dict, int]":
    """One read-only tool's answer and its HTTP status: what /api/ask/<name> and the MCP endpoint return."""
    try:
        if name == "runs":
            return _runs(h, qs), 200
        if name == "check_answer":
            return check(h, qs.get("text", "")), 200
        if name == "focus":
            with _FOCUS_LOCK:
                f = dict(_FOCUS)
            if not f:
                return {"focus": None, "note": "the Explorer page has not said what it shows; ask the user"}, 200
            at = f.pop("_at")
            age = time.time() - at
            if f.get("screen"):                    # what the page showed, cited: a number read off it can be checked
                shown = dict(f["screen"], page=f.get("page"), at=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(at)))
                rid = REFS.make(f.get("run") or "page", None, None, None, kind="screen", data=shown)
                f["screen"] = dict(f["screen"], cite={"ref": f"[ref:{rid}]", "what": f"the Explorer page as shown at {shown['at']}"})
            if f.get("screen"):
                f["screen_note"] = ("screen is what the page drew when the question was sent: its visible text, and "
                                    "which visible items each highlight marks with what it means (from the Explorer's "
                                    "own code). Explain what is on screen only from it; if it does not say, say so")
            if f.get("compare_with"):
                f["compare_note"] = ("the page compares run with compare_with: name both. showing says which it draws "
                                     "(run, compare_with, or their difference); null when it shows them together")
            return {"focus": f, "age_s": round(age),
                            **({"note": "this was set over 30 minutes ago; check with the user that it is still "
                                        "what they mean"} if age > FOCUS_STALE_S else {})}, 200
        if name == "ref":
            rec = REFS.get(qs.get("id", "").removeprefix("[ref:").rstrip("]"))
            return {"ref": rec} if rec else {"refused": "unknown ref"}, 200
        if name == "compare":
            a, ra = _open(h, qs.get("run_a", ""))
            if a is None:
                return dict(ra, which="run_a"), 200
            ma, fa = _meas(h, a), _failed(h, a)
            b, rb = _open(h, qs.get("run_b", ""))
            if b is None:
                return dict(rb, which="run_b"), 200
            mb, fb = _meas(h, b), _failed(h, b)
            return ask.compare(a, b, REFS, ma, mb, qs.get("field", ""),
                               _float(qs, "t0"), _float(qs, "t1"), fa, fb), 200
        if name == "groups":                                    # a saved comparison of variants: no run needed
            return groups(h, qs), 200
        if name == "contributions":                             # one molecule's difference in it, split by process
            return contributions(h, qs), 200
        if name == "parameter":                                  # one of the model's own numbers: no run needed
            return parameter(h, h.models.default, qs.get("parameter", "")), 200
        if name == "regulated_by" and not qs.get("run"):         # about the model: no run needed
            return _regulated_by_model(h, h.models.default, qs.get("molecule", "")), 200
        run, refusal = _open(h, qs.get("run", ""))
        if run is None:
            return refusal, 200
        if name == "signals":
            try:
                limit = int(qs.get("limit", 25))
            except ValueError:
                limit = 25
            return ask.signals(run, REFS, _meas(h, run), qs.get("query"), limit,
                               molecules=_molecules(h, run, qs.get("query"))), 200
        if name == "summarize":
            return ask.summarize(run, REFS, _meas(h, run), qs.get("field", ""),
                                 _float(qs, "t0"), _float(qs, "t1"), _failed(h, run)), 200
        if name == "source":
            return ask.source(run, REFS, _meas(h, run), qs.get("field", "")), 200
        if name == "changed_by":
            return ask.changed_by(run, REFS, qs.get("molecule", ""), _float(qs, "t0"), _float(qs, "t1"),
                                  replays=_replays_of(h, run)), 200
        if name == "regulated_by":
            return ask.regulated_by(run, REFS, _regulation(h), qs.get("molecule", ""), regulation_mod._resolve,
                                    search=lambda q: h.index.search(q, 10) if getattr(h, "index", None) else []), 200
        if name == "causes":
            return causes(h, run, qs.get("molecule", "")), 200
        if name == "plot":
            return ask.plot(run, REFS, _meas(h, run), qs.get("panels", ""), reaction=lambda rid: _rate(h, run, rid),
                            name_of=lambda sp: _species_name(h, sp)), 200
        if name == "checks":
            v, code = h._checks({"run": run.name})
            return ask.checks(run, REFS, v.get("checks") if code == 200 else []), 200
        return {"error": "not found"}, 404
    except ValueError as e:
        return {"refused": str(e)}, 200


def _species_of(h, run, molecule: str) -> list:
    """The run's species for a molecule: the one named when it names a compartment, else each of the molecule's
    compartments whose count the run kept."""
    if not (getattr(run, "species_index", None) or getattr(run, "column_of", None)):
        return []
    sp = ask._species_id(molecule)
    if re.search(r"\[[a-z]{1,3}\]$", sp):
        return [sp] if run.bulk_counts(sp) is not None else []
    e = (getattr(h.index, "entries", None) or {}).get(sp) or {}
    return [c["species"] for c in e.get("compartments") or []
            if c.get("species") and run.bulk_counts(c["species"]) is not None]


def causes(h, run, molecule: str) -> dict:
    """What bears on why a molecule changed in a run, one step out, each fact from the tool that answers it and
    cited as that tool cites it: its count over the run (summarize), which processes made and used it (changed_by,
    a replay's record), what regulates its gene (regulated_by) and how each regulator's count changed (summarize).
    Nothing is computed here beyond those tools; what could not be found is said in ``notes``."""
    base = re.sub(r"\[[a-z]{1,3}\]$", "", ask._species_id(molecule))
    if not base:
        return {"refused": "no molecule given", "what_to_do": "give its id, as signals lists it"}
    meas, failed, facts, notes = _meas(h, run), _failed(h, run), [], []
    sps = _species_of(h, run, molecule)
    if not sps:
        notes.append(f"this run kept no count of {base}")
    for sp in sps[:3]:
        s = ask.summarize(run, REFS, meas, f"bulk:{sp}", failed_checks=failed)
        if "refused" in s:
            notes.append(f"{sp}: {s['refused']}")
        else:
            facts.append({"fact": "count", "species": sp, **s})
        w = ask.changed_by(run, REFS, sp, replays=_replays_of(h, run))
        if "refused" in w:
            notes.append(f"which processes made and used {sp} is not known: {w['refused']}")
        else:
            facts.append({"fact": "processes", "species": sp, **w})
    reg = _regulation(h)
    r = ask.regulated_by(run, REFS, reg, base, regulation_mod._resolve)
    if "refused" in r:
        notes.append(f"regulation: {r['refused']}")
    else:
        facts.append({"fact": "regulation", **r})
        forms = {t["id"]: t.get("bound_id") for t in (reg or {}).get("tfs") or []}
        tfs = list(dict.fromkeys(t["tf"] for u in r["units"] for t in u["transcription_factors"]))[:ask.MAX_ITEMS]
        if not tfs:
            notes.append("no transcription factor acts on its gene in the model")
        for tf in tfs:
            seen = False
            for form, sid in (("free", tf), ("bound (active)", forms.get(tf))):
                for sp in (_species_of(h, run, sid) if sid else [])[:2]:
                    s = ask.summarize(run, REFS, meas, f"bulk:{sp}", failed_checks=failed)
                    if "refused" not in s:
                        seen = True
                        facts.append({"fact": "regulator count", "regulator": tf, "form": form, "species": sp, **s})
            if not seen:
                notes.append(f"this run kept no count of the regulator {tf}")
    return {"molecule": base, "facts": facts, "notes": notes,
            "how_to_use": "give these facts with their refs first; to explain why, you may then add one paragraph "
                          "starting 'Interpretation:' that links them, using only these facts and their refs: no "
                          "number, cause or mechanism they do not state, and say what the notes leave unknown. "
                          "A regulator's count changing at the same time is not shown to be the cause: say so."}


def _regulated_by_model(h, model, molecule: str) -> dict:
    """``regulated_by`` asked with no run: from ``model``, cited by it."""
    h._use(model)
    return ask.regulated_by(None, REFS, _regulation(h), molecule, regulation_mod._resolve,
                            search=lambda q: h.index.search(q, 10) if getattr(h, "index", None) else [],
                            model=ask.model_key(model))


def _model_by_key(h, key: str):
    """The open model a model citation names (``ask.model_key``), or None when this Explorer no longer has it."""
    ms = [h.models.default] + list(getattr(h.models, "compared", {}).values())
    return next((m for m in ms if ask.model_key(m) == key), None)


def post(h, path: str, body: dict):
    name = path[len("/api/ask/"):]
    if name == "focus":
        f = {"run": str(body.get("run") or "") or None,
             "lineage": str(body.get("lineage") or "") or None,
             "generation": body.get("generation") if isinstance(body.get("generation"), int) else None,
             "fields": [str(x) for x in (body.get("fields") or []) if isinstance(x, str)][:ask.MAX_ITEMS],
             "window_s": [float(x) for x in (body.get("window_s") or [])[:2]
                          if isinstance(x, (int, float))] or None,
             "page": str(body.get("page") or "")[:200] or None,
             "compare_with": None, "showing": None,
             "screen": _screen(body.get("screen"))}
        other = str(body.get("compare_with") or "") or None
        if f["run"] and other and other != f["run"]:       # two runs compared, and which of them the page draws
            f["compare_with"] = other
            f["showing"] = body.get("showing") if body.get("showing") in SHOWING else None
        with _FOCUS_LOCK:
            _FOCUS.clear()
            _FOCUS.update(f, _at=time.time())
        return h._json({"ok": True})
    if name == "check":
        return h._json(check(h, str(body.get("text") or "")))
    return h._json({"error": "not found"}, 404)


def check(h, text: str) -> dict:
    """Check an answer's numbers against the data its [ref:...] cite, each re-read now."""
    text = text[:20_000]
    opened: dict = {}

    def recompute(rec):
        if rec.get("kind") == "plot":              # panels to add: no number of their own
            return {"plot_panels": (rec.get("data") or {}).get("plot_panels", [])}
        if rec.get("kind") == "screen":            # a page cannot be re-read: check against what it showed
            return {"screen": rec.get("data") or {}}
        key = rec["run"]
        if str(key).startswith(ask.COMPARISON_REF):  # a saved comparison: read its samples again, as cited
            q = {"comparison": key[len(ask.COMPARISON_REF):]}
            if rec.get("kind") == "contributions":   # the split, read again for the same contrast and process
                d = rec.get("data") or {}
                return contributions(h, dict(q, molecule=rec["column"], **{k: d[k] for k in ("contrast", "process") if d.get(k)}))
            if rec.get("column") and rec["column"] != "summary":
                q["molecule"] = rec["column"]
            if rec.get("t0") is not None:
                q["limit"] = str(int(rec["t0"]))
            return groups(h, q)
        if str(key).startswith(ask.PAIR_REF):      # two runs as Compare with compares them: the split, read again
            a, _, b = key[len(ask.PAIR_REF):].partition("|")
            d = rec.get("data") or {}
            return contributions(h, {"run": a, "compare_with": b, "molecule": rec["column"],
                                     **{k: d[k] for k in ("contrast", "process") if d.get(k)}})
        if str(key).startswith(ask.MODEL_REF):     # a model's own data, cited with no run: re-read that model
            m = _model_by_key(h, key[len(ask.MODEL_REF):])
            if m is None:
                return {"refused": "the model this cites is not open in this Explorer now"}
            if rec.get("kind") == "regulation":
                return _regulated_by_model(h, m, rec["column"].removeprefix("regulation:"))
            if rec.get("kind") == "parameter":
                return parameter(h, m, rec["column"].removeprefix("param:"))
            return {"refused": "this citation is a listing, not a value"}
        if key not in opened:
            run, refusal = _open(h, key)
            opened[key] = (run, _meas(h, run) if run is not None else None, refusal)
        run, meas, refusal = opened[key]
        if run is None:
            return refusal
        kind = rec.get("kind") or ("summary" if rec.get("column") else "run")
        if kind == "checks":                       # re-run the run's data checks, as the cited answer did
            v, code = h._checks({"run": run.name})
            return ask.checks(run, REFS, v.get("checks") if code == 200 else [])
        if kind == "writers":                      # re-read the replay's record over the same window
            return ask.changed_by(run, REFS, rec["column"], rec["t0"], rec["t1"])
        if kind == "regulation":                   # re-read the run's model
            return ask.regulated_by(run, REFS, _regulation(h), rec["column"].removeprefix("regulation:"),
                                    regulation_mod._resolve)
        if kind != "summary":                      # a listing states no number to check against
            return {"refused": "this citation is a listing, not a value"}
        return ask.summarize(run, REFS, meas, rec["column"], rec["t0"], rec["t1"])
    return ask.check_answer(text, REFS, recompute)


def groups(h, qs: dict) -> dict:
    """The ``groups`` tool: a saved comparison of variants (comparisons.py), cited as a whole."""
    from viva_wholecell_explorer import comparison_routes
    from viva_wholecell_explorer import comparisons as cmp_mod
    store = comparison_routes.store()
    name = (qs.get("comparison") or "").strip()
    if not name:
        saved = [{"comparison": x.get("slug") or x["name"], "groups": x.get("groups"), "samples": x.get("samples")}
                 for x in store.list() if not x.get("broken")]
        return {"comparisons": saved, "note": "ask which one" if len(saved) > 1 else None} if saved else \
            {"refused": "no saved comparison: one is made on the Explorer's Compare variants page"}
    try:
        res = comparison_routes.results(h, store.get(name))
    except FileNotFoundError:
        return {"refused": f"no saved comparison {name!r}", "candidates": [x.get("slug") or x["name"] for x in store.list()]}
    slug = cmp_mod.slug(name)
    mol = (qs.get("molecule") or "").strip().removeprefix("bulk:")

    def figures(k, i):
        lfc, st = res["lfc"][k][i], res["status"][k][i]
        out = {"contrast": res["contrasts"][k]["name"], "status": st, "log2_fold_change": lfc,
               "fold_change": None if lfc is None else float(f"{2 ** lfc:.4g}")}
        if st == "tested":
            lo, hi = res["ci"][k][i]
            out.update(q=res["q"][k][i], ci95_log2=[lo, hi], called={1: "up", -1: "down", 0: "no"}[res["call"][k][i]])
        return out
    base = {"comparison": slug, "methods": res["methods"],
            "groups": [{"name": g["name"], "n": g["n"],
                        "not_read": [f"{x['label']}: {x['problem']}" for x in g["samples"] if not x["ok"]] or None}
                       for g in res["groups"]],
            "note": "fold changes are of (value + 1); q is Benjamini-Hochberg over every molecule and contrast"}
    if mol:
        if mol not in res["molecules"]:
            hits = [m for m in res["molecules"] if m.split("[")[0] == mol.split("[")[0]]
            return {"refused": f"{mol!r} is not in this comparison", "candidates": hits[:10] or None}
        i = res["molecules"].index(mol)
        rid = REFS.make(ask.COMPARISON_REF + slug, mol, None, None, kind="comparison", data=_shown_as(h, res, mol))
        values = {}
        read = comparison_routes._reader(h, res["spec"]["value"])
        for g in res["spec"]["groups"]:
            for x in g["samples"]:
                try:
                    values[cmp_mod.sample_key(x)] = read(x)
                except Exception:                    # noqa: BLE001 -- listed as not read already
                    pass
        one = cmp_mod.molecule(res, values, mol)
        return dict(base, molecule=mol, contrasts=[figures(k, i) for k in range(len(res["contrasts"]))],
                    group_values=[{"group": g["name"], "mean": g["mean"],
                                   "samples": [{"sample": s["label"], "value": s["value"]} for s in g["samples"]]}
                                  for g in one["groups"]], cite={"ref": f"[ref:{rid}]"})
    try:
        limit = max(1, min(ask.MAX_ITEMS, int(qs.get("limit", 10))))
    except ValueError:
        limit = 10
    rid = REFS.make(ask.COMPARISON_REF + slug, "summary", float(limit), None, kind="comparison")
    top = []
    for k, c in enumerate(res["contrasts"]):
        idx = [i for i in range(len(res["molecules"])) if res["call"][k][i] != 0]
        idx.sort(key=lambda i: res["q"][k][i])
        top.append({"contrast": c["name"], "tested": c["tested"], "up": c["up"], "down": c["down"],
                    "on_off": c["on_off"], "not_tested": c["not_tested"], "too_rare": c["too_rare"],
                    "smallest_q": [dict(figures(k, i), molecule=res["molecules"][i]) for i in idx[:limit]]})
    return dict(base, contrasts=top, cite={"ref": f"[ref:{rid}]"})



def _shown_as(h, res: dict, species: str) -> "dict | None":
    """{"name": a molecule's name as Compare variants shows it}, kept with a citation for its button; None without one."""
    from viva_wholecell_explorer import comparison_routes
    try:
        n = comparison_routes._names(h, res).get(species) or {}
    except Exception:                          # noqa: BLE001 -- no index: the button shows the id
        return None
    name = n.get("name") or n.get("gene")
    return {"name": name + (" (free)" if n.get("form") == "free" else "")} if name else None


def _sig(o, n: int = 6):
    """Every number in an answer to ``n`` significant figures (a number that is not finite: None)."""
    if isinstance(o, bool) or not isinstance(o, (float, dict, list, tuple)):
        return o
    if isinstance(o, float):
        return float(f"{o:.{n}g}") if math.isfinite(o) else None
    if isinstance(o, dict):
        return {k: _sig(v, n) for k, v in o.items()}
    return [_sig(v, n) for v in o]


#: the most rows of a level below given (Compare variants shows as many)
MAX_BELOW = 8


def _below(steps: dict) -> dict:
    """The level below one process's part (comparison_routes._steps), as the panel shows it: its first rows, and how
    many more there are."""
    if steps.get("none"):
        return {"refused": "no steps are recorded below this part"}
    if steps.get("why"):
        return {"not_split_further": steps["why"]}
    out = {k: steps[k] for k in ("kind", "steps", "ratio", "few", "counts", "lacks", "most", "itself", "rna", "target") if steps.get(k) is not None}
    if steps.get("rows") is not None:
        out["rows"], more = steps["rows"][:MAX_BELOW], len(steps["rows"]) - MAX_BELOW
        if more > 0:
            out["rows_not_listed"] = more
    if steps.get("upstream"):
        out["upstream"] = {k: v[:MAX_BELOW] for k, v in steps["upstream"].items() if v}
    out["reading"] = {
        "expression": "steps multiply to the part's change (ratio); 'weight of each copy' (key dilution) is how much one copy "
                      "made counts in the value compared: how long it was there and, for a concentration, the cell's volume; "
                      "higher means LESS dilution, so say it that way round. 'few' (or 'most', where there "
                      "are no rates): the initiations counted, given only when so few that the steps are mostly chance. upstream: what each step depends on, as recorded",
        "subunits": "how many complexes each protein subunit's copies are enough for; limits_from / limits_to mark one "
                    "that is used up, so it limits the complex",
        "reactions": "net made (+) or used (-) by each reaction in each variant, weighted as the process is; target: the "
                     "concentration the model holds, when it has one"}.get(steps.get("kind"))
    return out


def contributions(h, qs: dict) -> dict:
    """The ``contributions`` tool: one molecule's difference between the variants of a saved comparison, or between two
    runs as Compare with compares them, split by process (contributions.py) as the Explorer shows it; with a process,
    the level below it (contribution_steps.py)."""
    from viva_wholecell_explorer import comparison_routes
    from viva_wholecell_explorer import comparisons as cmp_mod
    store = comparison_routes.store()
    name = (qs.get("comparison") or "").strip()
    mol = (qs.get("molecule") or "").strip().removeprefix("bulk:")
    if not mol or not (name or qs.get("run")):
        return {"refused": "a molecule is needed, and either a saved comparison or two runs (run and compare_with)",
                "what_to_do": "list the saved comparisons with the groups tool, or the runs with the runs tool"}
    if name:
        try:
            res = comparison_routes.results(h, store.get(name))
        except FileNotFoundError:
            return {"refused": f"no saved comparison {name!r}", "candidates": [x.get("slug") or x["name"] for x in store.list()]}
        slug = cmp_mod.slug(name)
        key, where, of = ask.COMPARISON_REF + slug, "Compare variants", {"comparison": slug}
    else:                                        # two runs, as Compare with compares them: the second is the reference
        run, refusal = _open(h, qs.get("run", ""))
        if run is None:
            return dict(refusal, which="run")
        other = (qs.get("compare_with") or "").strip()
        if not other or other == run.name:
            return {"refused": "a second, different run is needed in compare_with", "what_to_do": "list the runs with the runs tool"}
        if _open(h, other)[0] is None:
            return dict(_open(h, other)[1], which="compare_with")
        h._use(h.models.for_run(run))
        sides = h._compare_sides({"run": run.name, "cmp": other})
        if sides is None:
            return {"refused": "these two runs cannot be compared"}
        res = comparison_routes.results(h, comparison_routes.side_spec(h, sides))
        key, where, of = f"{ask.PAIR_REF}{run.name}|{other}", "the molecule's page, with Compare with", \
            {"comparison": None, "run": run.name, "compare_with": other}
    if mol not in res["molecules"]:
        hits = [m for m in res["molecules"] if m.split("[")[0] == mol.split("[")[0]]
        return {"refused": f"{mol!r} is not in this comparison", "candidates": hits[:10] or None}
    names = [c["name"] for c in res["contrasts"]]
    contrast, process = (qs.get("contrast") or "").strip() or None, (qs.get("process") or "").strip() or None
    if contrast and contrast not in names:
        return {"refused": f"no contrast {contrast!r} in this comparison", "candidates": names}
    split = comparison_routes._contributions(h, res, mol)
    unit = "counts/µm³" if split["per"] == "um3" else "counts per cell"
    shown = _shown_as(h, res, mol)
    ver = res.get("versions") or {}
    base = {**of, "molecule": mol, **(shown or {}), "methods": res["methods"],
            **({"warning": ver["warning"]} if ver.get("warning") else {})}

    def part(t):
        out = {"part": t["label"], "contribution": t["value"]}
        if t.get("process"):
            out["process_key"] = t["key"]
        if t.get("below"):
            out["steps_below"] = t["below"]
        if t.get("dilution"):
            more = t["dilution"]["ratio"] > 1
            out["mostly_dilution"] = {"per_copy_ratio": t["dilution"]["ratio"], "copies_made_ratio": t["dilution"]["made"],
                                      "says": "mostly less dilution" if more else "mostly more dilution",
                                      "note": "this part changed more by how much each copy made counts toward the concentration "
                                              "(the cell's volume, how long the copy was there) than by how many were made: each copy "
                                              + ("counts more, so there was LESS dilution" if more else "counts less, so there was MORE dilution")}
        if t.get("parts"):
            out["made_of"] = [part(x) for x in t["parts"]]
        return out

    def one(c):
        if "missing" in c:
            return {"contrast": c["name"], "not_split": [f"{m['label']} {m['why']}" for m in c["missing"]][:ask.MAX_ITEMS]
                    or ["needs runs that recorded changes by process"]}
        ends = {"reference": {"variant": c["from"]["name"], "mean": c["from"]["value"]},
                "other": {"variant": c["to"]["name"], "mean": c["to"]["value"]}} if c.get("from") else \
            {"note": "a slope over the variants' order, not a difference between two"}
        st = res["status"][names.index(c["name"])][res["molecules"].index(mol)]
        return {"contrast": c["name"], "test": st, **({"called_different": c["differs"]} if st == "tested" else {}),
                **ends, "difference": c["difference"],
                "parts": [part(t) for t in c["terms"][:ask.MAX_ITEMS]], "parts_not_listed": max(0, len(c["terms"]) - ask.MAX_ITEMS) or None}

    if process:
        if contrast is None and len(names) > 1:
            return {"refused": "this comparison has several contrasts: give the contrast with the process", "candidates": names}
        c = next(x for x in split["contrasts"] if contrast in (None, x["name"]))
        every = [x for t in c.get("terms") or [] for x in [t, *(t.get("parts") or [])]]
        t = next((x for x in every if x["key"] == process), None)
        if t is None or not t.get("below"):
            return {"refused": f"{process!r} has no steps below it for this molecule and contrast" if t else
                    f"no part {process!r} in this split", "candidates": [x["key"] for x in every if x.get("below")] or None}
        got = _below(comparison_routes._steps(h, res, mol, c["name"], process))
        if "refused" in got:
            return got
        rid = REFS.make(key, mol, None, None, kind="contributions",
                        data=dict(shown or {}, contrast=c["name"], process=process, part=t["label"]))
        return _sig(dict(base, contrast=c["name"], reference=c["from"]["name"], other=c["to"]["name"], unit=unit,
                         process=t["label"], process_key=process, contribution=t["value"], below=got,
                         meaning=ask.SPLIT_MEANING, cite={"ref": f"[ref:{rid}]", "what": f"the steps behind {t['label']}, on {where}"}))
    rows = [one(c) for c in split["contrasts"] if contrast in (None, c["name"])]
    rid = REFS.make(key, mol, None, None, kind="contributions",
                    data=dict(shown or {}, **({"contrast": contrast} if contrast else {})) or None)
    return _sig(dict(base, unit=unit, value_at=split["at"], contrasts=rows, meaning=ask.SPLIT_MEANING,
                     how_to_use="give the two means, the difference and its largest parts with this ref (the chat then shows a "
                                "button that opens this split in the Explorer). Say a part is where the difference arose, "
                                "not its cause. For a part with steps_below, ask again with its process_key. Showing a cause "
                                "takes a new run with one thing changed: the Explorer only reads runs. Repeat any warning.",
                     cite={"ref": f"[ref:{rid}]", "what": f"contributions to the difference, on {where}"}))


#: the parameter lists the tool reads: one number each, with a page of its own
PARAM_LISTS = ("scalars", "growth_rate")


def parameter(h, model, asked: str) -> dict:
    """The ``parameter`` tool: one of ``model``'s own numbers (the Parameters lists), cited by the model: its value,
    where it comes from, and the processes and settings of this cell it reaches (server._parameter)."""
    asked = (asked or "").strip()
    if not asked:
        return {"refused": "no parameter given", "what_to_do": "give its name, or words from it"}
    h._use(model)
    rows = {sub: h._catalog_rows("parameters", {"sub": sub})[0][1] for sub in PARAM_LISTS}
    sub, _, rid = asked.partition(":")
    hit = next(((sub, r) for r in rows.get(sub) or [] if r["id"] == rid), None) if rid else None
    if hit is None:
        words = ask._tokens(asked)
        exact = [(s, r) for s, rs in rows.items() for r in rs if r["name"].lower() == asked.lower() or r["id"].lower() == asked.lower()]
        found = exact or [(s, r) for s, rs in rows.items() for r in rs if words and all(w in " ".join(ask._tokens(f"{r['name']} {r['id']}")) for w in words)]
        names = {(s, r["name"]) for s, r in found}
        if not found:
            return {"refused": f"no parameter named {asked!r} in the model's scalar parameters or growth-rate table",
                    "what_to_do": "try other words; the Parameters page lists every one, with the per-molecule lists"}
        if len(names) > 1:
            return {"candidates": [{"parameter": f"{s}:{r['id']}", "name": r["name"], "value": r.get("value"), "units": r.get("units") or None}
                                   for s, r in found][:ask.MAX_ITEMS], "note": "several match: ask which"}
        hit = found[0]
    sub, r = hit
    got, code = h._parameter({"id": f"{sub}:{r['id']}"})
    if code != 200:
        return {"refused": got.get("error") or "unknown parameter"}
    flow = got.get("flow") or {}
    used = [{"process": x["label"], "path": x["path"], "settings": x.get("settings") or [],
             **({"through_parca": True} if x.get("via") else {}), **({"only_when": x["when"]} if x.get("when") else {})}
            for x in flow.get("processes") or []][:ask.MAX_ITEMS]
    places = [{"label": u["process"], "path": u["path"], "setting": (u["settings"] or [None])[0]} for u in used[:3]]
    key = f"param:{sub}:{r['id']}"
    rid = REFS.make(ask.MODEL_REF + ask.model_key(model), key, None, None, kind="parameter",
                    data={"name": got["name"], "sub": sub, "id": r["id"], "places": places})
    out = {"parameter": f"{sub}:{r['id']}", "name": got["name"], "list": got.get("list"), "value": got.get("value"),
           "units": got.get("units") or None, "how_set": got.get("status"), "source": got.get("note"),
           "file": got.get("src"),
           **({"at_doubling_times": [{"doubling_time_min": c["doubling"], "value": c["value"]} for c in got["course"]]} if got.get("course") else {}),
           "used_by": used,
           **({"also_read_by": flow["read_by"][:10]} if flow.get("read_by") else {}),
           **({"in_processes_this_cell_does_not_run": flow["elsewhere"][:10]} if flow.get("elsewhere") else {}),
           **({"note": {"ParCa only": "read only while the model is built (ParCa), by no process of the cell",
                        "not traced": "named in the model's code, but not traced to a process",
                        "nothing": "not read anywhere in the model's code"}[flow["says"]]}
              if flow.get("says") in ("ParCa only", "not traced", "nothing") and not used else {}),
           "how_to_use": "give the value with its units and this ref, then where it comes from and the processes that use "
                         "it (the chat then shows buttons that open the parameter's page and each process at the setting). "
                         "It is the model's value: what a run did with it needs a run's tools.",
           "cite": {"ref": f"[ref:{rid}]", "what": f"the parameter {got['name']} on the Parameters page"}}
    return {k: v for k, v in out.items() if v is not None}
