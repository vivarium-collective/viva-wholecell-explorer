"""Browse the model by category: rows for the Explorer's catalog pages.

Each builder returns ``(columns, rows, filters, summary)`` for one model (name
index + regulation table) and, optionally, one recorded run. Rows are plain
dicts; the server filters, sorts and pages them. Run columns are only added
when a run is given, and every run figure comes from the same verified sources
the molecule and reaction pages use (the ledger, FBA fluxes, the expression
listeners checked against sim_data).
"""
from __future__ import annotations

import numpy as np

from viva_wholecell_explorer.name_index import base_of

KINDS = {
    "metabolites": "Metabolites",
    "proteins": "Proteins & genes",
    "complexes": "Complexes",
    "tus": "Transcription units",
    "reactions": "Reactions",
    "tfs": "Transcription factors",
    "processes": "Processes",
    "unique": "Unique molecules",
    "parameters": "Parameters",
}
METABOLITE_KINDS = {"metabolite"}
PROTEIN_KINDS = {"protein", "modified protein"}
RNA_KINDS = {"RNA", "mRNA", "tRNA", "rRNA", "charged tRNA"}
#: entries that are not molecules in a compartment (a transcription unit is a stretch of the chromosome)
NOT_MOLECULES = {"transcription unit"}
HL_SHORT = {"measured (pulsed SILAC)": "SILAC", "measured": "measured",
            "default (N-end rule)": "N-end rule (default)", "set by hand": "set by hand"}
RAN = 1e-6      # reactions/s; FBA fluxes below this are solver noise, not a reaction


def col(key, label, kind="text", run=False, help=None):
    return {"key": key, "label": label, "kind": kind, "run": run, "help": help}


# --------------------------------------------------------------------------- #
# run figures shared by the builders
# --------------------------------------------------------------------------- #

def bulk_change(run) -> "dict | None":
    """species id -> (count at start, count at the end of the verified run).

    A generation opened from its lineage (no replay) answers from its own output
    -- or None when that output kept no molecule counts (distilled), so the run
    columns are left out rather than shown as zeros."""
    if hasattr(run, "start_end"):
        return run.start_end()
    n = len(run.times)
    keep = run.tick < n
    # rows are grouped by species: offsets[i]:offsets[i+1]
    sums = np.zeros(len(run.bulk_ids))
    seg = np.repeat(np.arange(len(run.bulk_ids)), np.diff(run.offsets))
    np.add.at(sums, seg[keep], run.delta[keep])
    return {sid: (float(run.initial[i]), float(run.initial[i] + sums[i]))
            for sid, i in run.species_index.items()}


#: what a list's start column holds: a replay knows the counts its run began with, a run's own output begins at its
#: first recorded step
BEFORE_FIRST = "the count before the first time step, so that it and every recorded change add up to the end"
FIRST_STEP = "the count at the first recorded time step"


def start_help(run) -> str:
    """Which count ``bulk_change`` starts from, in words."""
    return FIRST_STEP if hasattr(run, "start_end") else BEFORE_FIRST


def run_counts(change: dict, e: dict) -> "dict | None":
    """An entry's start / end / net in a run, summed over the compartments it is in; None when the run
    has no count for one of them (the list shows a blank: neither a 0 nor the sum of the rest)."""
    have = [c["species"] for c in e.get("compartments", [])]
    if not have or any(s not in change for s in have):
        return None
    s0, s1 = sum(change[s][0] for s in have), sum(change[s][1] for s in have)
    return {"start": s0, "end": s1, "net": s1 - s0}


def mark_not_recorded(index, rows, run, change=None) -> dict:
    """Marks the rows without a count, and how many they are: ``no_count`` when the run did not record the molecule at
    all, ``no_total`` (which places are missing) when it counted some of its copies and not others, so that only the
    total cannot be given. An id the run lists twice is neither (the list says those on their own), nor is an amount
    kept under a name that is no gene's own. ``run`` None: the counts are not from its molecule list."""
    twice = getattr(run, "repeated_ids", None) or {}
    n = {"not_recorded": 0, "no_total": 0}
    for r in rows:
        if r.get("start") is not None or r.get("kept_as"):
            continue
        if any(c["species"] in twice for c in (index.entries.get(r["id"]) or {}).get("compartments", [])):
            continue
        if change is not None and not r.get("no_total"):
            have = [c["species"] for c in (index.entries.get(r["id"]) or {}).get("compartments", [])]
            lost = [s for s in have if s not in change]
            if len(lost) < len(have):
                r["no_total"] = ", ".join(lost)
        if not r.get("no_total"):
            r["no_count"] = True
        n["no_total" if r.get("no_total") else "not_recorded"] += 1
    return n


#: the columns a list has from a run, when the run recorded what they are read from
RUN_COLUMNS = {
    "metabolites": {"start": "start of run", "end": "end of run", "made": "FBA production", "used": "FBA consumption"},
    "proteins": {"start": "count at start", "end": "count at end", "initiations": "initiations"},
    "complexes": {"start": "start of run", "end": "end of run"},
    "tus": {"initiations": "initiations", "share": "mean synthesis probability"},
    "tfs": {"bound_mean": "promoter-bound copies"},
    "reactions": {"rate": "mean net flux"},
    "processes": {"made": "molecules produced", "used": "molecules consumed", "touched": "species modified"},
    "unique": {"start": "counts at start and end", "created": "molecules created and removed"},
}
#: the lists whose run columns are worked out from the changes each process made: without those a run can still hold the
#: same quantity in another form (a listener's own count), so it is the changes that are said to be missing
FROM_CHANGES = ("processes", "tfs", "unique")


def lacking(kind, rows, has_fluxes: bool) -> list:
    """The run columns a list cannot give for this run, for any row: left out, or without one value. ``has_fluxes``:
    the model has reactions whose flux a run can record (a model without them lacks nothing)."""
    if not rows:
        return []
    fluxes = {("metabolites", "made"), ("metabolites", "used"), ("reactions", "rate")}
    return [label for k, label in RUN_COLUMNS.get(kind, {}).items()
            if (has_fluxes or (kind, k) not in fluxes) and all(r.get(k) is None for r in rows)]


def _compartments(index) -> dict:
    """The model's compartments, tag -> name, in its own order (its name index's meta)."""
    return dict((getattr(index, "meta", None) or {}).get("compartments") or {})


def _tags(e) -> list:
    """The compartments a molecule is in (its species' tags), in order, each once."""
    return list(dict.fromkeys(c["tag"] for c in e.get("compartments", [])))


def compartment_filters(index, rows, what="") -> list:
    """A filter for each of the model's compartments some row is in (``c:<tag>``, any of): the lists'
    "where it is", by the compartment's name; ``what`` says how a row is in it, where it is not simply in it."""
    have = {t for r in rows for t in r.get("ctags") or ()}
    comps = _compartments(index)
    if len(comps) < 2:
        return []
    return [{"key": "c:" + t, "label": f"{what} {lab}".strip()} for t, lab in comps.items() if t in have]


def compartments(index) -> list:
    """Each of the model's compartments: how many of each kind of molecule are in it, the copies of its proteins and
    complexes at the start (the cache's counts, the model's initial state), the names of its other molecules (those
    of no kind above) and the reactions that move a molecule into or out of it."""
    groups = {"metabolites": METABOLITE_KINDS, "proteins": PROTEIN_KINDS, "complexes": {"complex"},
              "rnas": RNA_KINDS}
    out = {t: {"tag": t, "label": lab, **{g: 0 for g in groups}, "other": 0, "other_names": [], "protein_copies0": 0,
               "reactions": 0}
           for t, lab in _compartments(index).items()}
    for e in index.entries.values():
        if not e.get("in_model", True):
            continue
        k = e.get("kind")
        g = next((g for g, ks in groups.items() if k in ks), None)
        if g is None and k in NOT_MOLECULES:
            continue
        for c in e.get("compartments", []):
            row = out.get(c["tag"])
            if row is None:
                continue
            row[g or "other"] += 1
            if g is None:
                row["other_names"].append(e.get("short") or e.get("name") or c["species"])
            if g in ("proteins", "complexes"):
                row["protein_copies0"] += c.get("count") or 0
    for rid in index.reactions:
        for t in _moved(index, rid):
            if t in out:
                out[t]["reactions"] += 1
    return list(out.values())


def _moved(index, rid) -> set:
    """The compartments a reaction moves a molecule into or out of (the same molecule, or one converted as it
    crosses)."""
    mv = index.moves(rid)
    if mv:
        return {t for m in mv for t in (m["from"], m["to"])}
    x = index.crossing(rid)
    return {x["from"], x["to"]} if x else set()


def steps_note(n: int, of: int) -> str:
    """What a mean leaves out, in words."""
    return f"mean over {n:,} of {of:,} time steps: {of - n:,} not recorded" if n else "not recorded in this run"


def fba_turnover(mf, rates) -> dict:
    """species id -> (made/s, used/s) by metabolism's FBA reactions, mean over
    the run. Each reaction id (forward and '(reverse)' separately) has a
    non-negative flux, so splitting by the sign of its coefficient is exact.
    Where one of its reactions was not recorded at every step: (made/s, used/s,
    steps), over the steps with all of them (ReactionRates.turnover)."""
    of = getattr(rates, "of_steps", None)
    gap = np.array([of is not None and rates.steps.get(r, 0) < of for r in mf.rxn_ids], dtype=bool)
    rate = np.array([0.0 if g else rates.rate.get(r, 0.0) for r, g in zip(mf.rxn_ids, gap)])
    contrib = mf.s_coeff * rate[mf.s_rxn]
    n = int(mf.s_species.max()) + 1 if len(mf.s_species) else 0
    made = np.bincount(mf.s_species, weights=np.where(contrib > 0, contrib, 0.0), minlength=n)
    used = np.bincount(mf.s_species, weights=np.where(contrib < 0, -contrib, 0.0), minlength=n)
    out = {i: (float(made[i]), float(used[i])) for i in range(n)}
    for i in np.unique(mf.s_species[gap[mf.s_rxn]]).tolist() if gap.any() else ():
        at = mf.s_species == i
        out[i] = rates.turnover(mf.s_rxn[at], mf.s_coeff[at])
    return out


def reactions_by_species(stoich: dict, rxn_ids: list) -> dict:
    """species id -> (the places in ``rxn_ids`` of the reactions it takes part in, its coefficient in each)."""
    out: dict = {}
    for j, rid in enumerate(rxn_ids):
        for sp, c in (stoich.get(rid) or {}).items():
            js, co = out.setdefault(sp, ([], []))
            js.append(j)
            co.append(float(c))
    return out


# --------------------------------------------------------------------------- #
# builders
# --------------------------------------------------------------------------- #

def metabolites(index, run=None, mf=None, rates=None, own=None, stoich=None):
    """``own``: the run's reaction fluxes in its recorder's own unit (run_view.RecordedRates), where there are no ``rates``.
    ``stoich``: () -> {reaction: {species: coefficient}} of the fluxes, for a molecule the run's own list does not name."""
    cols = [col("name", "Metabolite", "link"), col("compartments", "Compartments"),
            col("count0", "Initial count (model build)", "num"), col("in_medium", "In medium", "bool"),
            col("n_reactions", "Reactions", "num")]
    change = turnover = None
    if run is not None:
        change = bulk_change(run)
    if change is not None:
        cols += [col("start", "Start of run", "num", True, start_help(run)), col("end", "End of run", "num", True),
                 col("net", "Net change", "signed", True)]
    if mf is not None and rates is not None:
        turnover = fba_turnover(mf, rates)
        cols += [col("made", "FBA production (molecules/s)", "num", True, "production by FBA reactions, mean over the run"),
                 col("used", "FBA consumption (molecules/s)", "num", True, "consumption by FBA reactions, mean over the run")]
    elif own is not None:
        by_species = own.turnover({rid: r["stoich"] for rid, r in index.reactions.items() if r["type"] == "metabolic"})
        cols += [dict(col(k, f"{label} ({own.unit or 'no unit recorded'})", "num", True, f"{how} by FBA reactions, mean over the run"),
                      unit=own.unit, scales=False) for k, label, how in (("made", "FBA production", "production"), ("used", "FBA consumption", "consumption"))]
    by_name = None
    rows = []
    for eid, e in index.entries.items():
        if e.get("kind") not in METABOLITE_KINDS or not e.get("in_model"):
            continue
        r = {"id": eid, "name": e.get("short") or e.get("name") or eid, "full": e.get("name"),
             "compartments": ", ".join(c["tag"] for c in e.get("compartments", [])), "ctags": _tags(e),
             "count0": e.get("total_count", 0), "in_medium": bool(e.get("in_medium")),
             "n_reactions": e.get("n_reactions", 0)}
        if change is not None:
            r.update(run_counts(change, e) or {"start": None, "end": None, "net": None})
        if turnover is not None:
            sps = [c["species"] for c in e.get("compartments", [])]
            at = [run.species_index.get(s) if run is not None else None for s in sps]
            m = u = None
            if None in at and stoich is not None:       # not in the run's list of molecules: its reactions' fluxes still are
                by_name = reactions_by_species(stoich(), mf.rxn_ids) if by_name is None else by_name
            if None in at and not by_name:
                r["notes"] = dict.fromkeys(("made", "used"), "not worked out: this run's list of molecules does not name it")
            else:
                got = [turnover[i] for i in at if i is not None and i in turnover]
                for s in (s for s, i in zip(sps, at) if i is None):
                    js, co = by_name.get(s, ((), ()))
                    if len(js):
                        x = rates.turnover(np.asarray(js), np.asarray(co))
                        got.append(x if x[2] < rates.of_steps else x[:2])
                m, u = (None if any(x[k] is None for x in got) else float(sum(x[k] for x in got)) for k in (0, 1))
                steps = [x[2] for x in got if len(x) > 2]                # means that leave steps out
                if steps:
                    r["notes"] = dict.fromkeys(("made", "used"), steps_note(min(steps), rates.of_steps))
            r.update(made=m, used=u)
        elif own is not None:
            got = [by_species[c["species"]] for c in e.get("compartments", []) if c["species"] in by_species]
            lost = any(x[0] is None for x in got)
            r.update(made=None if lost else float(sum(x[0] for x in got)), used=None if lost else float(sum(x[1] for x in got)))
            if lost:
                r["notes"] = dict.fromkeys(("made", "used"), "not recorded at every time step for each of its reactions")
        rows.append(r)
    filters = [{"key": "in_medium", "label": "in the medium"}] + compartment_filters(index, rows)
    if turnover is not None:
        filters += [{"key": "fba_active", "label": "produced or consumed by FBA"},
                    {"key": "made_not_used", "label": "produced only (FBA)"},
                    {"key": "used_not_made", "label": "consumed only (FBA)"}]
    if change is not None:
        filters += [{"key": "changed", "label": "count changed in the run"}]
    summary = {"total": len(rows)}
    if turnover is not None:
        summary["fba_active"] = sum(1 for r in rows if (r.get("made") or 0) > 0 or (r.get("used") or 0) > 0)
    if change is not None:
        summary.update(mark_not_recorded(index, rows, run, change))
    return cols, rows, filters, summary


def proteins(index, reg, run=None, series=None):
    comps = _compartments(index)
    cols = [col("name", "Protein", "link"), col("gene", "Gene", "gene")]
    if len(comps) > 1:
        cols.append(col("compartments", "Compartment"))
    if series is not None:
        cols += [col("start", "Count at start", "num", True, FIRST_STEP), col("end", "at end", "num", True),
                 col("net", "Net change", "signed", True),
                 col("initiations", "Initiations", "num", True,
                     "total transcription initiations of all transcription units containing the gene (whole run)")]
    # without the E. coli models' expression listeners (series), a recorder's ledger still has each
    # protein's amount at the start and end of the run
    change = bulk_change(run) if series is None and run is not None and hasattr(run, "offsets") else None
    if change is not None:
        cols += [col("start", "At start of run", "num", True, start_help(run)), col("end", "at end", "num", True),
                 col("net", "Net", "signed", True)]
    cols += [col("tu", "Transcription unit", "clip"), col("regulators", "Regulators", "clip"),
             col("half_life", "Half-life (min)", "num"), col("hl_kind", "from", "text",
                                                            help="where the half-life comes from"),
             col("te_pct", "Translation efficiency (percentile)", "num",
                 help="the % of proteins with a measured translation efficiency that have a lower one; empty where the "
                      "protein's own was not measured")]
    tus, cis = reg["tus"], reg["cistrons"]
    tfs = reg["tfs"]
    src = (reg.get("sources") or {}).get("monomers") or {}
    init_tot = None
    started = series is not None and "init" in series.a              # the run recorded initiations
    if started:
        init = series.a["init"]
        have = series.rows >= 0
        rows_idx = series.rows[have]
        init_tot = np.asarray(init[:, rows_idx].sum(axis=1)).ravel()
    rows = []
    for mon, m in reg["monomers"].items():
        e = index.entries.get(mon, {})
        c = cis[m["cistron"]]
        tu_ids = c["tus"]
        regs = sorted({tfs[x["tf"]]["gene"] for u in tu_ids for x in tus[u]["tfs"]
                       if abs(x["fold_bound"] - 1) > 1e-6})
        hl = (src.get(mon) or {}).get("half_life") or {}
        r = {"id": mon, "name": e.get("short") or e.get("name") or mon, "full": e.get("name"),
             "gene": (e.get("gene") or {}).get("symbol") or c["gene_id"],
             "tu": ", ".join(index.entries.get(base_of(tus[u]["id"]), {}).get("name", tus[u]["id"])
                             for u in tu_ids[:3]) + ("…" if len(tu_ids) > 3 else ""),
             "n_tu": len(tu_ids), "regulators": ", ".join(regs), "n_regulators": len(regs),
             "half_life": round(m["half_life_min"], 1) if m.get("half_life_min") else None,
             "hl_kind": HL_SHORT.get(hl.get("kind", ""), hl.get("kind", "")),
             "te_pct": int(100 * m["te_percentile"] + 1e-9) if m.get("te_percentile") is not None else None,
             "ctags": _tags(e), "compartments": ", ".join(comps.get(t, t) for t in _tags(e))}
        if change is not None:
            r.update(run_counts(change, e) or {"start": None, "end": None, "net": None})
        if series is not None:
            total, parts = series.protein_total(mon)
            have = total is not None and len(total) > 0
            if total is None and parts:                      # some of its copies were counted, others not
                r["no_total"] = ", ".join(x["where"] for x in series.not_counted(mon)) or "some of its copies"
            r.update(start=float(total[0]) if have else None, end=float(total[-1]) if have else None)
            r["net"] = (r["end"] - r["start"]) if r["start"] is not None else None
            r["initiations"] = int(sum(init_tot[u] for u in tu_ids)) if started else None
        rows.append(r)
    # amounts the model keeps under a name that is no single gene's own protein: listed under that name, with why
    for eid, e in index.entries.items():
        if e.get("kind") != "protein" or not e.get("kept_as") or eid in reg["monomers"]:
            continue
        r = {"id": eid, "name": e.get("name") or eid, "full": e["kept_as"]["why"], "gene": None, "tu": None, "n_tu": 0,
             "regulators": None, "n_regulators": 0, "half_life": None, "hl_kind": None, "te_pct": None,
             "ctags": _tags(e), "compartments": ", ".join(comps.get(t, t) for t in _tags(e)), "kept_as": True}
        if change is not None:
            r.update(run_counts(change, e) or {"start": None, "end": None, "net": None})
        if series is not None:
            r.update(start=None, end=None, net=None, initiations=None)
        rows.append(r)
    filters = [{"key": "regulated", "label": "regulated by a TF"},
               {"key": "default_hl", "label": "default (unmeasured) half-life"}] + compartment_filters(index, rows)
    if any(r.get("kept_as") for r in rows):
        filters.append({"key": "kept_as", "label": "not one gene's own protein"})
    if series is not None:
        filters = [*([{"key": "never_transcribed", "label": "no transcription initiations in the run"}] if started else []),
                   {"key": "low_copies", "label": "< 10 copies at end of run"}] + filters
    summary = {"total": len(rows)}
    if series is not None:
        summary["never_transcribed"] = sum(1 for r in rows if r["initiations"] == 0) if started else None
    if series is not None or change is not None:
        summary.update(mark_not_recorded(index, rows, None if series is not None else run, change))
    return cols, rows, filters, summary


def reactions(index, reg, rates=None, own=None):
    from viva_wholecell_explorer.name_index import REACTION_TYPES
    cols = [col("name", "Reaction", "link"), col("type", "Type"), col("enzymes", "Enzymes"),
            col("moves", "Transport", "text", help="same species consumed in one compartment and produced in another, as written"),
            col("kinetics", "Kinetics", "bool", help="kcat/Km rows in metabolism_kinetics.tsv"),
            col("fba_target", "FBA kinetic target", "bool")]
    if rates is not None:
        cols += [col("rate", "Mean net flux (reactions/s)", "signed", True, "forward − reverse, mean over the run")]
    elif own is not None:                                # as the run's recorder kept it, in its own unit
        cols += [dict(col("rate", f"Mean net flux ({own.unit or 'no unit recorded'})", "signed", True, "mean over the run; negative: the net flux runs the equation backwards"),
                      unit=own.unit, scales=False)]
    kin = (reg.get("sources") or {}).get("kinetics") or {}
    rows = []
    for rid, r in index.reactions.items():
        k = kin.get(rid) or kin.get(rid + " (reverse)") or {}
        enz = [index.entries.get(base_of(c), {}).get("short", base_of(c)) for c in r["catalysts"]]
        row = {"id": rid, "name": rid, "equation": index.reaction_text(rid),
               "type": REACTION_TYPES.get(r["type"], r["type"]), "type_key": r["type"],
               "enzymes": ", ".join(enz[:3]) + ("…" if len(enz) > 3 else ""),
               "kinetics": bool(k.get("rows")), "fba_target": bool(k.get("used_in_fba"))}
        mv = index.moves(rid)
        arrow = " ⇄ " if r["reversible"] else " → "
        if mv:
            row["moves"] = "; ".join(f"{m['name']} {m['from_label']}{arrow}{m['to_label']}" for m in mv)
            row["membranes"] = sorted({m["membrane"] for m in mv})
        else:
            x = index.crossing(rid)
            if x:
                row["moves"] = (", ".join(m["name"] for m in x["taken"]) + f" ({x['from_label']}){arrow}"
                                + ", ".join(m["name"] for m in x["given"]) + f" ({x['to_label']}) · converted")
                row["membranes"] = [x["membrane"]]
                row["crosses"] = True
        row["ctags"] = sorted(_moved(index, rid))
        chk = index.compartment_checks(rid)
        if chk:
            row["check"] = "warn" if any(c["level"] == "warn" for c in chk) else "note"
            row["label"] = "⚠ compartment check" if row["check"] == "warn" else "compartment note"
        if rates is not None and r["type"] == "metabolic":
            o = rates.of(rid)
            ran = bool(o and max(o["forward"] or 0, o["reverse"] or 0) > RAN)
            row["rate"] = (o["net"] if ran or o["net"] is None else 0.0) if o else None
            # not recorded at every step, and none seen: whether it ran is not known
            row["ran"] = None if o and not ran and "steps" in o else ran
            if o and "steps" in o:
                row["notes"] = {"rate": steps_note(o["steps"], o["of_steps"])}
        elif own is not None and rid in own.mean:
            n = own.steps[rid]
            row["rate"], row["ran"] = own.mean[rid], own.ran[rid] or (None if n < own.of_steps else False)
            if n < own.of_steps:
                row["notes"] = {"rate": steps_note(n, own.of_steps)}
        rows.append(row)
    filters = [{"key": "t:" + t, "label": lab} for t, lab in REACTION_TYPES.items()
               if any(r["type_key"] == t for r in rows)]
    filters += [{"key": "kinetics", "label": "kinetic parameters (kcat/Km) available"},
                {"key": "fba_target", "label": "kinetically constrained (FBA)"},
                {"key": "transport", "label": "transport (the model's list)"},
                {"key": "crosses", "label": "group translocation (Explorer's classification)"},
                {"key": "compartment_check", "label": "compartment assignment inconsistent"}]
    MEMBRANES = {"e-p": "outer membrane (outside ↔ periplasm)", "c-p": "inner membrane (periplasm ↔ cytosol)",
                 "c-e": "both membranes (outside ↔ cytosol)"}
    if "p" not in ((getattr(index, "meta", None) or {}).get("compartments") or {}):
        MEMBRANES["c-e"] = "membrane (outside ↔ cytoplasm)"       # one membrane, no periplasm
    have = {m for r in rows for m in r.get("membranes", ())}
    filters += [{"key": "mv:" + k, "label": "  across the " + lab} for k, lab in MEMBRANES.items() if k in have]
    filters += compartment_filters(index, rows, "transports into / out of:")
    if rates is not None or own is not None:
        filters += [{"key": "ran", "label": "non-zero flux in the run"},
                    {"key": "never_ran", "label": "metabolic, zero flux throughout the run"}]
    summary = {"total": len(rows), "transport": sum(1 for r in rows if r.get("moves") and not r.get("crosses")),
               "crosses": sum(1 for r in rows if r.get("crosses"))}
    if rates is not None or own is not None:
        met = [r for r in rows if r["type_key"] == "metabolic"]
        summary["metabolic"] = len(met)
        summary["ran"] = sum(1 for r in met if r.get("ran"))
    return cols, rows, filters, summary


def complexes(index, reg, run=None, free_subunits=True):
    """Complexes in the model: their protein subunits (from reactions that form
    one product), how they form, and -- with a run -- their counts and the
    subunit with the fewest free copies per complex at the end."""
    from viva_wholecell_explorer.name_index import REACTION_TYPES
    comps = _compartments(index)
    cols = [col("name", "Complex", "link"), col("subunits", "Protein subunits", "clip"),
            col("n_subunits", "Subunit types", "num"), col("formed_by", "Formed by"),
            col("count0", "Initial count (model build)", "num")]
    if len(comps) > 1:
        cols.insert(1, col("compartments", "Compartment"))
    change = bulk_change(run) if run is not None else None
    if change is not None:
        cols += [col("start", "Start of run", "num", True, start_help(run)), col("end", "End of run", "num", True),
                 col("net", "Net change", "signed", True)]
        # a subunit's free copies: the E. coli models keep a protein's free copies apart from those in
        # complexes; a model that keeps one amount per protein (viva-mgen) has no "free" to show
        if free_subunits:
            cols.append(col("limiting", "Limiting subunit (free copies at end)", "text", True,
                            "the subunit with the fewest free copies per complex at the end of the run"))
    formed: dict = {}
    for rid, r in index.reactions.items():
        if r["type"] in ("complexation", "equilibrium", "two_component"):
            for sp, c in r["stoich"].items():
                if c > 0:
                    formed.setdefault(base_of(sp), set()).add(REACTION_TYPES.get(r["type"], r["type"]))
    sub_of = reg.get("complexes") or {}
    membership = reg.get("membership") or {}
    rows = []
    for eid, e in index.entries.items():
        if e.get("kind") != "complex" or not e.get("in_model"):
            continue
        subs = sub_of.get(eid, [])
        if not subs and eid not in formed:
            continue                      # named like a complex (…CPLX) but nothing forms it
        names = [index.entries.get(x["monomer"], {}).get("short", x["monomer"]) for x in subs]
        r = {"id": eid, "name": e.get("short") or e.get("name") or eid, "full": e.get("name"),
             "subunits": ", ".join((f"{x['n']:g}× " if x["n"] != 1 else "") + n for x, n in zip(subs, names)),
             "n_subunits": len(subs), "formed_by": ", ".join(sorted(formed.get(eid, []))),
             "count0": e.get("total_count", 0),
             "ctags": _tags(e), "compartments": ", ".join(comps.get(t, t) for t in _tags(e))}
        if change is not None:
            r.update(run_counts(change, e) or {"start": None, "end": None, "net": None})
        if change is not None and free_subunits:
            best = None
            for x, n in zip(subs, names):
                own = (membership.get(x["monomer"]) or [[None]])[0][0]
                if own is not None and own not in change:
                    best = None                         # a subunit without a count could be the fewest
                    break
                free = change[own][1] if own in change else None
                if free is not None:
                    per = free / max(x["n"], 1)
                    if best is None or per < best[0]:
                        best = (per, n, free)
            r["limiting"] = f"{best[1]} ({best[2]:,.0f} free)" if best else ""
        rows.append(r)
    filters = compartment_filters(index, rows)
    if change is not None:
        filters = [{"key": "never_present", "label": "count 0 throughout the run"},
                   {"key": "formed", "label": "net increase over the run"}] + filters
    summary = {"total": len(rows)}
    if change is not None:
        summary["never_present"] = sum(1 for r in rows if r.get("start") == 0 and r.get("end") == 0)
        summary.update(mark_not_recorded(index, rows, run, change))
    return cols, rows, filters, summary


def tfs(index, reg, series=None, binds=True):
    """``binds`` False: nothing in this run binds factors to promoters, so there are no bound copies (said, not a 0)."""
    series = series if binds else None
    cols = [col("name", "Transcription factor", "link"), col("gene", "Gene", "gene"),
            col("type", "Type"), col("activates", "Activates", "num"), col("represses", "Represses", "num"),
            col("no_effect", "No fitted effect", "num")]
    if series is not None:
        cols += [col("bound_mean", "Promoter-bound copies (mean)", "num", True),
                 col("bound_max", "Promoter-bound copies (max)", "num", True)]
    rows = []
    for tf in reg["tfs"]:
        e = index.entries.get(tf["id"], {})
        folds = [t["fold_bound"] for t in tf["targets"]]
        g = tf.get("gene") or ""
        r = {"id": tf["id"], "name": (g[:1].upper() + g[1:]) if g else (e.get("short") or tf["id"]),
             "full": e.get("name") or tf["id"], "gene": g, "type": tf.get("type_label"),
             "activates": sum(1 for f in folds if f > 1 + 1e-6),
             "represses": sum(1 for f in folds if f < 1 - 1e-6),
             "no_effect": sum(1 for f in folds if abs(f - 1) <= 1e-6)}
        if series is not None:
            b = series.bound_per_tick(tf["index"])
            have = b is not None and len(b) > 0
            r.update(bound_mean=float(b.mean()) if have else None, bound_max=float(b.max()) if have else None)
        rows.append(r)
    filters = [{"key": "activator", "label": "activator (≥ 1 target)"},
               {"key": "repressor", "label": "repressor (≥ 1 target)"}]
    if series is not None:
        filters.append({"key": "bound", "label": "bound to promoters in the run"})
    return cols, rows, filters, {"total": len(rows), **({} if binds else {"no_binding": True})}


# the order the process list opens in: the biology first, the plumbing after
PROCESS_GROUPS = [("Biological processes", ("process", "evolver")), ("Listeners", ("listener",)),
                  ("Partitioning", ("requester", "allocator")), ("Unique-molecule update steps", ("unique update",)),
                  ("Infrastructure", ("infrastructure",))]
# a kind filter's label, where the kind's own key does not say it
KIND_FILTERS = {"requester": "request step (partitioned)", "evolver": "evolve step (partitioned)",
                "unique_update": "unique-molecule update"}


def processes(cat, run=None):
    """Every process node: its kind and class; with a run, how many molecules it
    made and used (from the ledger) and how many species it touched."""
    from viva_wholecell_explorer.matching import ROLES
    has_roles = any(pr.get("roles") for pr in cat["processes"].values())
    cols = [col("name", "Process", "link")] + ([col("role", "Role", "text", help="Biological role declared by the model (hover a row for the rationale)")] if has_roles else []) \
        + [col("kind", "Kind"), col("class", "Class")]
    per = {}
    if run is not None and not hasattr(run, "tick"):
        run = None                        # opened without a replay: per-process counts need the recorder
    if run is not None:
        cols += [col("made", "Molecules produced (run total)", "num", True), col("used", "Molecules consumed (run total)", "num", True),
                 # distinct species: two processes' counts do not add up (one touched by both counts once)
                 # how many species, not an amount of them: not summed, nor divided by the cell's volume
                 dict(col("touched", "Species modified", "num", True), sums=False, scales=False)]
        n = len(run.times)
        keep = run.tick < n
        w, d = run.writer[keep], run.delta[keep]
        seg = np.repeat(np.arange(len(run.bulk_ids)), np.diff(run.offsets))[keep]
        made = np.bincount(w, weights=np.where(d > 0, d, 0), minlength=len(run.writers))
        used = np.bincount(w, weights=np.where(d < 0, -d, 0), minlength=len(run.writers))
        pairs = np.unique(w.astype(np.int64) * len(run.bulk_ids) + seg)
        touched = np.bincount(pairs // len(run.bulk_ids), minlength=len(run.writers))
        for i, x in enumerate(run.writers):
            per[x["path"]] = (float(made[i]), float(used[i]), int(touched[i]))
    rows = []
    for path, pr in cat["processes"].items():
        r = {"id": "process:" + path, "name": pr["label"], "full": path,
             "kind": pr["kind"], "kind_key": pr["kind"].replace(" ", "_"),
             "class": pr["process_class"].rsplit(".", 1)[-1]}
        if has_roles:
            r.update(role=", ".join(ROLES.get(x, x) for x in pr.get("roles") or []) or None,
                     role_basis=pr.get("role_basis"))
        if run is not None:
            m, u, t = per.get(path, (0.0, 0.0, 0))
            r.update(made=m, used=u, touched=t)
        rows.append(r)
    # opens grouped (no sort): biological processes (incl. the partitioned ones'
    # evolvers) first, then listeners, partitioning, unique updates, infrastructure
    rank = {k: i for i, (_, ks) in enumerate(PROCESS_GROUPS) for k in ks}
    for r in rows:
        g = rank.get(r["kind"], len(PROCESS_GROUPS))
        r["group"] = PROCESS_GROUPS[g][0] if g < len(PROCESS_GROUPS) else "Other"
        r["_rank"] = g
    rows.sort(key=lambda r: r["_rank"])                  # stable: model order within a group
    kinds = sorted({r["kind_key"] for r in rows})
    filters = [{"key": "biological", "label": "biological processes"}] + \
        [{"key": "k:" + k, "label": KIND_FILTERS.get(k, k.replace("_", " "))} for k in kinds]
    if run is not None:
        filters.append({"key": "changed_molecules", "label": "modified molecule counts in the run"})
    return cols, rows, filters, {"total": len(rows)}


UNIQUE_ABOUT = {
    "full_chromosome": "complete chromosome; copy number increases at replication termination",
    "oriC": "replication origins; doubles at each initiation",
    "chromosome_domain": "chromosome domains (replicated regions), tracked as a tree",
    "active_replisome": "active replisomes (replication forks)",
    "promoter": "promoter copies on every chromosome, with the TFs bound to them",
    "gene": "gene copies on every chromosome",
    "DnaA_box": "DnaA-binding sites, with whether DnaA is bound",
    "active_RNAP": "RNA polymerases transcribing",
    "RNA": "transcripts, nascent and full-length, each with its position",
    "chromosomal_segment": "chromosomal segments between bound RNAPs (supercoiling)",
    "active_ribosome": "ribosomes translating",
}


def unique(index, cat, run=None):
    """The individually tracked molecules (replisomes, RNAPs, ribosomes, oriC,
    promoters, ...): how many the cache starts with and, with a run, how many
    there were over it and which processes created and removed them."""
    cols = [col("name", "Unique molecule", "link"), col("about", "Description", "clip"),
            col("t0", "Initial count", "num")]
    by_type = {}
    if run is not None and getattr(run, "has_unique", False):
        cols += [col("start", "Start", "num", True, FIRST_STEP), col("end", "End", "num", True), col("lo", "Min", "num", True),
                 col("hi", "Max", "num", True), col("created", "Created", "num", True),
                 col("removed", "Removed", "num", True), col("by", "Created / removed by", "clip", True)]
        label = {p: pr["label"] for p, pr in (cat or {}).get("processes", {}).items()}
        wu = run.writer_unique()
        for t in run.unique_types:
            c = run.unique_counts(t)
            who = []
            for w, d in wu.items():
                a, r_ = d.get(t, (0, 0))
                if a or r_:
                    path = run.writers[w]["path"]
                    nm_ = label.get(path) or path.rsplit("/", 1)[-1]
                    who.append((a + r_, f"{nm_} +{a:,}/−{r_:,}"))
            by_type[t] = {"start": int(c[0]) if c is not None and len(c) else None,
                          "end": int(c[-1]) if c is not None and len(c) else None,
                          "lo": int(c.min()) if c is not None and len(c) else None,
                          "hi": int(c.max()) if c is not None and len(c) else None,
                          "created": sum(d.get(t, (0, 0))[0] for d in wu.values()),
                          "removed": sum(d.get(t, (0, 0))[1] for d in wu.values()),
                          "by": "; ".join(x for _, x in sorted(who, reverse=True))}
    rows = []
    for k, e in index.entries.items():
        if not k.startswith("unique:"):
            continue
        t = k.split(":", 1)[1]
        r = {"id": k, "name": e.get("short") or e["name"], "full": t, "about": UNIQUE_ABOUT.get(t, ""),
             "t0": e.get("total_count")}
        r.update(by_type.get(t, {}))
        rows.append(r)
    filters = [{"key": "changed_molecules_u", "label": "created or removed in the run"}] if by_type else []
    return cols, rows, filters, {"total": len(rows)}


def tus(index, reg, series=None):
    """Transcription units: their genes, what regulates them, and -- with a run
    -- how often they were transcribed (initiations, and their mean share of
    initiation probability)."""
    cols = [col("name", "Transcription unit", "link"), col("genes", "Genes", "clip"),
            col("n_genes", "No. of genes", "num"), col("rna", "RNA")]
    if series is not None:
        cols += [col("initiations", "Initiations", "num", True, "transcription initiations over the run"),
                 # a share (all units sum to 1), not an amount: never divided by the cell's volume
                 dict(col("share", "Mean synthesis probability", "num", True,
                          "mean of its target synthesis probability (all units sum to 1 each time step)"), scales=False)]
    cols += [col("tfs", "Transcription factors", "clip"), col("ppgpp", "ppGpp fold change", "num",
                                                                  help="expression with all RNAP ppGpp-bound vs none"),
             col("attenuated", "Attenuated", "bool"), col("basal", "Basal synthesis probability", "num")]
    sym = {}
    for e in index.entries.values():
        g = e.get("gene") or {}
        if g.get("id") and g.get("symbol"):
            sym.setdefault(g["id"], g["symbol"])
    tfs_ = reg["tfs"]
    init_tot = share = None
    if series is not None:
        have = series.rows >= 0
        r_idx = series.rows[have]
        if "init" in series.a:
            init_tot = np.asarray(series.a["init"][:, r_idx].sum(axis=1)).ravel()
        if "target_synth" in series.a:
            share = np.asarray(series.a["target_synth"][:, r_idx].mean(axis=1)).ravel()
    rows = []
    for u, t in enumerate(reg["tus"]):
        b = base_of(t["id"])
        e = index.entries.get(b, {})
        genes = [sym.get(reg["cistrons"][c]["gene_id"], reg["cistrons"][c]["gene_id"]) for c in t["cistrons"]]
        effects = []
        for x in sorted(t["tfs"], key=lambda x: x["fold_bound"]):
            f = x["fold_bound"]
            if abs(f - 1) <= 1e-6:
                continue
            g = tfs_[x["tf"]].get("gene") or tfs_[x["tf"]]["id"]
            effects.append(f"{g[:1].upper() + g[1:]} {'▲' if f > 1 else '▼'}")
        rna = "rRNA" if t["is_rRNA"] else "tRNA" if t["is_tRNA"] else "mRNA" if t["is_mRNA"] else "other"
        name = e.get("name") or b
        if b.endswith("-tRNA") and genes:      # a unit transcribed straight into its tRNA: tyrT, tyrU and
            name = f"{genes[0]} · {name}"      # tyrV are all "tRNA-Tyr(GUA)", so say which gene
        r = {"id": b, "name": name, "full": b if (e.get("name") and e.get("name") != b) else "",
             "genes": ", ".join(genes), "n_genes": len(genes), "rna": rna, "type_key": rna,
             "tfs": ", ".join(effects), "n_regulators": len(effects),
             "ppgpp": round(t["ppgpp_fold"], 3) if t.get("ppgpp_fold") is not None else None,
             "attenuated": t.get("attenuation_adj") is not None, "basal": t.get("basal_prob")}
        if series is not None:
            r["initiations"] = int(init_tot[u]) if init_tot is not None else None
            r["share"] = float(share[u]) if share is not None else None
        rows.append(r)
    filters = [{"key": "t:" + k, "label": k} for k in ("mRNA", "rRNA", "tRNA", "other")
               if any(r["type_key"] == k for r in rows)]
    filters += [{"key": "operon", "label": "operon (more than one gene)"},
                {"key": "regulated", "label": "regulated by a TF"},
                {"key": "attenuated", "label": "attenuated"}]
    if init_tot is not None:
        filters.insert(0, {"key": "silent", "label": "not transcribed (0 initiations)"})
    summary = {"total": len(rows)}
    if init_tot is not None:
        summary["silent"] = sum(1 for r in rows if r["initiations"] == 0)
    return cols, rows, filters, summary


PARAM_SUBS = [
    ("scalars", "Scalar parameters", "scalar constants from the parameter files"),
    ("growth_rate", "Growth-rate table", "values at five doubling times, interpolated by ParCa"),
    ("settings", "Process settings", "scalar configuration values per process"),
    ("protein_half_life", "Protein half-lives", "one per protein"),
    ("mrna_half_life", "mRNA half-lives", "one per mRNA gene (cistron)"),
    ("translation_efficiency", "Translation efficiencies", "one per protein"),
    ("basal_prob", "Basal synthesis probabilities", "one per transcription unit, fitted by ParCa"),
    ("tf_effects", "TF effects", "Δ synthesis probability per TF–transcription unit pair, fitted by ParCa"),
    ("ppgpp", "ppGpp responses", "two per transcription unit: expression with ppGpp-free and ppGpp-bound RNAP"),
    ("attenuation", "Attenuation adjustments", "one per attenuated unit"),
    ("kinetics", "Kinetic constraints (kcat, Km)", "kcat min/mean/max per FBA-constrained reaction"),
    ("binding", "Binding & two-component rates", "k_fwd and k_rev per reaction"),
    ("complexation", "Complexation rate", "one rate shared by every complexation reaction"),
    ("metabolite_targets", "Metabolite target concentrations", "FBA's homeostatic targets"),
    ("mass_fractions", "Dry-mass fractions", "dry-mass composition (protein, RNA, DNA, lipid, other) at the model's doubling time"),
    ("amino_acids", "Amino-acid supply & tRNA charging",
     "per amino acid: synthesis, import, export, charging and ppGpp constants, mostly fitted by ParCa"),
    ("rna_decay", "RNA decay Km (endoRNase)", "one per RNA, fitted by ParCa to reproduce its half-life"),
]

# amino-acid constants, one row each: (key, group, label, units, note)
AA_PARAMS = [
    ("kcat_fwd", "synthesis", "synthesis kcat (forward)", "1/s", "fitted to balance amino-acid supply and demand (minimal and rich media)"),
    ("kcat_rev", "synthesis", "kcat (reverse / degradation)", "1/s", "fitted"),
    ("ki", "synthesis", "feedback-inhibition KI", "µM", ""),
    ("km_reverse", "synthesis", "Km, reverse", "µM", ""),
    ("km_degradation", "synthesis", "Km, degradation", "µM", ""),
    ("km_upstream", "synthesis", "Km, upstream amino acid", "µM", ""),
    ("import_kcat", "import", "import kcat per transporter", "1/s", "fitted"),
    ("import_ki", "import", "import inhibition KI", "µM", "assumed equal to the rich-medium concentration"),
    ("max_import", "import", "max specific import rate", "molecules/s per fg dry mass", "fitted"),
    ("export_kcat", "export", "export kcat per transporter", "1/s", "fitted"),
    ("export_km", "export", "export Km", "µM", ""),
    ("synthetase_km", "charging", "synthetase Km for the amino acid", "µM", ""),
    ("trna_km", "charging", "synthetase Km for the tRNA", "µM", ""),
    ("kd_rela", "ppgpp", "RelA–ribosome KD (uncharged tRNA)", "µM", "KD_RelA_ribosome × this amino acid's tRNA share over the mean (set_ppgpp_kinetics_parameters)"),
    ("ki_spot", "ppgpp", "SpoT ppGpp-degradation KI", "µM", "KI_SpoT_ppGpp_degradation × this amino acid's tRNA share over the mean (set_ppgpp_kinetics_parameters)"),
]
AA_GROUPS = {"synthesis": "synthesis", "import": "import", "export": "export", "charging": "tRNA charging",
             "ppgpp": "ppGpp (RelA / SpoT)"}


def _aa_rows(aa_list, nm):
    """The amino-acid table in long form: one row per (amino acid, constant)."""
    rows = []
    for a in aa_list:
        for key, grp, label, units, note in AA_PARAMS:
            src_ = a.get("source")
            extra = note
            if key == "km_upstream":
                for up, v in (a.get("km_upstream") or {}).items():
                    rows.append({"id": f"{a['id']}::{key}::{up}", "name": nm(a["id"]), "href_id": a["id"],
                                 "param": f"{label} ({nm(up)})", "value": v, "units": units, "kind_key": grp,
                                 "group": AA_GROUPS[grp], "note": "",
                                 "src": _ref(src_), "href_src": (src_ or {}).get("url")})
                continue
            v = a.get(key)
            if v is None:
                continue            # no such term for this amino acid (e.g. no feedback inhibition)
            if key == "kcat_fwd" and a.get("kcat_file") is not None:
                extra = f"fitted from the file's {a['kcat_file']:g} 1/s"
            elif key == "ki" and a.get("ki_file_mM"):
                lo, hi = min(a["ki_file_mM"]), max(a["ki_file_mM"])
                extra = f"file: {lo * 1e3:g} µM" if lo == hi else f"file range {lo * 1e3:g}–{hi * 1e3:g} µM"
            elif key == "export_km":
                extra = "measured" if a.get("export_km_measured") else "estimated from the measured Km/concentration ratio"
                src_ = a.get("export_source") or a.get("fit")
            elif key == "max_import" and a.get("uptake_measured") is not None:
                extra = f"fitted to a measured uptake of {a['uptake_measured']:g} mmol/g/h"
                src_ = a.get("uptake_source") or src_
            elif key in ("import_kcat", "import_ki", "export_kcat", "kcat_rev"):
                src_ = a.get("fit")
            elif key in ("synthetase_km", "trna_km"):
                default = a.get(f"{key}_default")
                extra = "default (no measurement)" if default else "mean of metabolism_kinetics.tsv rows"
                src_ = (a.get("default_sources") or {}).get(key) if default else a.get("kms_file")
            elif key in ("kd_rela", "ki_spot"):
                src_ = (a.get("default_sources") or {}).get(key)
            rows.append({"id": f"{a['id']}::{key}", "name": nm(a["id"]), "href_id": a["id"], "param": label,
                         "value": v, "units": units, "kind_key": grp, "group": AA_GROUPS[grp], "note": extra,
                         "label": "", "src": _ref(src_) if src_ else "", "href_src": (src_ or {}).get("url")})
    return rows


def param_counts(reg, cat, index=None) -> dict:
    """How many numbers each subcategory holds (every entry of every table)."""
    src = reg.get("sources") or {}
    n_tf = sum(len(t["tfs"]) for t in reg["tus"])
    return {
        "scalars": len(src.get("parameters") or []), "growth_rate": len(src.get("growth_rate") or []),
        "settings": sum(len(p.get("settings") or {}) for p in (cat.get("processes") or {}).values()),
        "protein_half_life": len(reg["monomers"]), "mrna_half_life": len(src.get("cistrons") or {}),
        # a model that gives no value for one leaves it out: counted here as its table shows it
        "translation_efficiency": sum(1 for m in reg["monomers"].values() if m.get("translation_efficiency") is not None),
        "basal_prob": sum(1 for t in reg["tus"] if t.get("basal_prob") is not None), "tf_effects": n_tf,
        "ppgpp": 2 * sum(1 for t in reg["tus"] if t.get("ppgpp_fold") is not None), "attenuation": len(reg.get("attenuated") or []),
        "kinetics": 3 * sum(1 for k in (src.get("kinetics") or {}).values() if k.get("used_in_fba")),
        "binding": 2 * len(src.get("binding") or {}),
        "complexation": (sum(1 for r in index.reactions.values() if r["type"] == "complexation") if index is not None
                         else len((src.get("reactions") or {}).get("definitions", {}).get("complexation") or {})),
        "metabolite_targets": len(src.get("metabolite_targets") or []),
        "mass_fractions": len(src.get("mass_fractions") or []),
        "amino_acids": len(_aa_rows(src.get("amino_acids") or [], lambda b: b)),
        "rna_decay": len(src.get("rna_decay") or []),
    }


def _ref(r):
    return f"{r['file']}:{r['line']}" if r and r.get("line") else (r or {}).get("file", "")


#: parameter lists whose value has a place on the page its name opens, which the link goes to (``at``)
ON_PAGE = ("protein_half_life", "translation_efficiency", "basal_prob", "ppgpp", "attenuation", "kinetics", "binding",
           "metabolite_targets")


#: lists whose values no other part of a molecule's page shows: its Parameters panel does (``own_parameters``)
OWN_LISTS = ("amino_acids",)


def own_parameters(lists: dict, eid: str) -> list:
    """The constants the model keeps for molecule ``eid`` in OWN_LISTS (``lists``: list -> its rows), for the
    Parameters panel of its page: what each is, its value and unit, and where it comes from."""
    out = []
    for r in lists.get("amino_acids") or []:
        if r.get("href_id") == eid:
            out.append({"at": r["at"], "group": r["group"], "label": r["param"], "value": r["value"], "units": r["units"], "no_unit": r.get("no_unit", False),
                        "note": r["note"], "src": r["src"], "href_src": r["href_src"]})
    return out


def _page_of(index, eid: str, cat=None) -> "str | None":
    """The page a parameter's name opens: its molecule's, or its reaction's (a constraint on the reverse
    direction is shown on the reaction's one page). None, so no link, when the Explorer has no page for it."""
    if eid.startswith("reaction:"):
        rid = eid[len("reaction:"):]
        return next(("reaction:" + x for x in (rid, rid.removesuffix(" (reverse)")) if x in index.reactions), None)
    if eid.startswith("process:"):
        return eid if eid[len("process:"):] in ((cat or {}).get("processes") or {}) else None
    return eid if eid in index.entries else None


def parameters(index, reg, cat, sub="scalars"):
    """One subcategory of the model's parameters: its values, where each comes
    from, and what ParCa did to it."""
    src = reg.get("sources") or {}
    nm = lambda b: (index.entries.get(b) or {}).get("short") or b
    gene_sym = {}
    for e in index.entries.values():
        g = e.get("gene") or {}
        if g.get("id") and g.get("symbol"):
            gene_sym.setdefault(g["id"], g["symbol"])
    rows, cols, filters = [], [], []

    def srcrow(r, p_):
        s_ = (p_ or {}).get("source") or {}
        r.update(src=_ref(s_), href_src=s_.get("url"))
        return r

    if sub == "scalars":
        cols = [col("name", "Parameter", "link"), col("value", "Value", "val"), col("units", "Units"),
                col("status", "In the model", "clip"), col("note", "Source / note", "clip"), col("src", "File", "src")]
        for p_ in src.get("parameters") or []:
            rows.append(srcrow({"id": p_["name"], "name": p_["name"], "value": p_["value"], "units": p_["units"],
                                "status": p_["status"] + (f" ({p_['model_at']})" if p_.get("model_at") and p_["status"] != "as in the file" else ""),
                                "note": p_["kind"] + (": " + p_["note"] if p_["note"] else ""), "label": p_["kind"],
                                "table": (p_.get("source") or {}).get("key")}, p_))
        filters = [{"key": "placeholder", "label": "placeholder / estimate"}, {"key": "no_source", "label": "no source given"},
                   {"key": "not_stored", "label": "not found in sim_data by name"}]
    elif sub == "growth_rate":
        cols = [col("name", "Parameter", "link"), col("doubling", "Doubling time (min)", "num"), col("value", "Value", "val"),
                col("units", "Units"), col("src", "File", "src")]
        for g in src.get("growth_rate") or []:
            rows.append(srcrow({"id": g["name"], "name": g["param"], "doubling": g["doubling_min"], "value": g["value"],
                                "units": g["units"], "table": (g.get("source") or {}).get("key")}, g))
    elif sub == "settings":
        cols = [col("name", "Setting", "link"), col("value", "Value", "val"), col("where", "Process", "plink")]
        for path, pr in (cat.get("processes") or {}).items():
            for k, v in (pr.get("settings") or {}).items():
                rows.append({"id": f"{path}::{k}", "name": k, "value": v, "where": pr["label"], "where_href": "#id=process:" + path,
                             "href_id": "process:" + path, "at": f"settings:{k}"})
    elif sub == "protein_half_life":
        cols = [col("name", "Protein", "link"), col("value", "Half-life (min)", "val"), col("kind", "From"),
                col("adjusted", "Adjusted", "clip"), col("src", "File", "src")]
        for mon, m in reg["monomers"].items():
            p_ = ((src.get("monomers") or {}).get(mon) or {}).get("half_life") or {}
            a = p_.get("adjustment") or {}
            rows.append(srcrow({"id": mon, "name": nm(mon), "value": m.get("half_life_min"), "kind": p_.get("kind", ""),
                                "adjusted": (f"×{a['value']:g}" + ("" if a.get("applied", True) else " (not applied)")) if a else ""}, p_))
        filters = [{"key": "default_kind", "label": "default (no measurement)"}, {"key": "has_adjustment", "label": "adjusted"}]
    elif sub == "mrna_half_life":
        cols = [col("name", "Gene", "link"), col("value", "Half-life (min)", "val"), col("kind", "From"), col("src", "File", "src")]
        cis_by_id = {c["id"]: c for c in reg["cistrons"]}
        # a gene's mRNA is made as part of its transcription unit: its row opens the unit, where its half-life is.
        # Of several units, the one ParCa transcribes most (the unit's page names the others)
        tus = reg["tus"]
        unit_of = {c["id"]: base_of(tus[max(c["tus"], key=lambda u: tus[u].get("basal_prob") or 0.0)]["id"])
                   for c in reg["cistrons"] if c.get("tus")}
        for cid, v in (src.get("cistrons") or {}).items():
            p_ = v.get("half_life") or {}
            g = cis_by_id.get(cid, {}).get("gene_id", cid)
            rows.append(srcrow({"id": cid, "name": gene_sym.get(g, g), "href_id": unit_of.get(cid, cid), "at": f"mrna_half_life:{cid}", "value": p_.get("model"),
                                "kind": p_.get("kind", "")}, p_))
        filters = [{"key": "default_kind", "label": "default (no measurement)"}]
    elif sub == "translation_efficiency":
        cols = [col("name", "Protein", "link"), col("value", "Translation efficiency (relative)", "val"), col("kind", "From"),
                col("adjusted", "Adjustment / balancing", "clip"), col("src", "File", "src")]
        for mon, m in reg["monomers"].items():
            if m.get("translation_efficiency") is None:      # the model gives none for it
                continue
            p_ = ((src.get("monomers") or {}).get(mon) or {}).get("te") or {}
            a, bal = p_.get("adjustment") or {}, p_.get("balanced")
            adj = (f"×{a['value']:g}" + ("" if a.get("applied", True) else " (not applied)")) if a else ""
            if bal:
                adj = (adj + "; " if adj else "") + f"averaged over {bal['n']}"
            rows.append(srcrow({"id": mon, "name": nm(mon), "value": m.get("translation_efficiency"),
                                "kind": p_.get("kind", ""), "adjusted": adj}, p_))
        filters = [{"key": "default_kind", "label": "default (no measurement)"}, {"key": "has_adjustment", "label": "adjusted / balanced"}]
    elif sub == "basal_prob":
        fit = (src.get("fits") or {}).get("basal_prob")
        cols = [col("name", "Transcription unit", "link"), col("value", "Basal synthesis probability", "val"), col("rna", "RNA"),
                col("kind", "From"), *([col("src", "Fitted in", "src")] if fit else [])]
        for t in reg["tus"]:
            if t.get("basal_prob") is None:                   # the model gives none for it
                continue
            b = base_of(t["id"])
            rna = "rRNA" if t["is_rRNA"] else "tRNA" if t["is_tRNA"] else "mRNA" if t["is_mRNA"] else "other"
            rows.append({"id": b, "name": nm(b), "value": t["basal_prob"], "rna": rna,
                         "kind": "fitted by ParCa to RNA-seq expression",
                         **({"src": _ref(fit), "href_src": fit.get("url")} if fit else {})})
    elif sub == "tf_effects":
        cols = [col("name", "Transcription unit", "link"), col("tf", "TF"), col("value", "Fold change when bound (fitted)", "val", help="1 + Δ ÷ basal synthesis probability"),
                col("delta", "Δ synthesis probability", "val"), col("measured", "Measured fold change", "clip"), col("src", "File", "src")]
        tus_src = src.get("tus") or {}
        for u, t in enumerate(reg["tus"]):
            b = base_of(t["id"])
            for x in t["tfs"]:
                tf = reg["tfs"][x["tf"]]
                g = tf.get("gene") or tf["id"]
                p_ = ((tus_src.get(str(u)) or {}).get("tfs") or {}).get(tf["id"]) or {}
                ms = p_.get("measured") or []
                r = {"id": f"{b}::{tf['id']}", "name": nm(b), "href_id": b, "at": f"tf_effects:{tf['id']}", "tf": g[:1].upper() + g[1:],
                     "value": x["fold_bound"], "delta": x["delta"],
                     "measured": ", ".join(f"{m_['target']} ×{m_['fold']:.3g}" for m_ in ms)}
                if ms:
                    r.update(src=_ref(ms[0]["source"]), href_src=ms[0]["source"].get("url"))
                rows.append(r)
        filters = [{"key": "no_effect", "label": "no fitted effect"}, {"key": "off_when_bound", "label": "complete repression (fold change 0)"}]
    elif sub == "ppgpp":
        cols = [col("name", "Transcription unit", "link"), col("value", "ppGpp fold change", "val",
                help="expression with all RNAP ppGpp-bound ÷ with none"),
                col("measured", "log₂ fold change used, per gene", "clip"), col("src", "File", "src")]
        tus_src = src.get("tus") or {}
        for u, t in enumerate(reg["tus"]):
            if t.get("ppgpp_fold") is None:                   # the model gives none for it
                continue
            b = base_of(t["id"])
            p_ = (tus_src.get(str(u)) or {}).get("ppgpp") or {}
            genes = p_.get("genes") or []
            r = {"id": b, "name": nm(b), "value": t.get("ppgpp_fold"),
                 "measured": ", ".join(f"{g_['gene']} {g_['used_log2fc']:+.2f}" + ("" if g_.get("used_data") else " (default)")
                                       for g_ in genes if g_.get("used_log2fc") is not None)}
            if genes and genes[0].get("data"):
                r.update(src=_ref(genes[0]["data"]["source"]), href_src=genes[0]["data"]["source"].get("url"))
            elif (src.get("fits") or {}).get("ppgpp"):           # no gene of it measured: the ratio ParCa's fit gives
                f_ = src["fits"]["ppgpp"]
                r.update(src=_ref(f_), href_src=f_.get("url"))
            rows.append(r)
        filters = [{"key": "has_measured", "label": "listed in ppgpp_regulation.tsv"}]
    elif sub == "attenuation":
        fit = (src.get("fits") or {}).get("attenuation")
        cols = [col("name", "Transcription unit", "link"), col("value", "Δ basal synthesis probability", "val"),
                col("kind", "Applied"), *([col("src", "Fitted in", "src")] if fit else [])]
        for t in reg["tus"]:
            if t.get("attenuation_adj") is not None:
                b = base_of(t["id"])
                rows.append({"id": b, "name": nm(b), "value": t["attenuation_adj"],
                             "kind": "applied at initiation (elongation-stage attenuation disabled)",
                             **({"src": _ref(fit), "href_src": fit.get("url")} if fit else {})})
    elif sub == "kinetics":
        cols = [col("name", "Reaction", "link"), col("value", "kcat mean (1/s, 37 °C)", "val"),
                col("range", "kcat range (1/s)"), col("km", "Km (µM)", "clip", help="from the first row for this reaction's enzyme, else the first row"), col("pubmed", "PubMed", "pubmed"),
                col("src", "File", "src")]
        for rid, k in (src.get("kinetics") or {}).items():
            if not k.get("used_in_fba"):
                continue
            kr = k.get("kcat_range") or [None, None, None]
            row0 = next((x for x in k.get("rows") or [] if x.get("same_enzyme")), (k.get("rows") or [None])[0]) or {}
            r = {"id": rid, "name": rid, "href_id": "reaction:" + rid, "value": kr[1],
                 "range": f"{kr[0]:.3g} – {kr[2]:.3g}" if kr[0] is not None else "",
                 "km": ", ".join(f"{v:g}" for v in row0.get("km") or []), "pubmed": row0.get("pubmed")}
            if row0.get("source"):
                r.update(src=_ref(row0["source"]), href_src=row0["source"].get("url"))
            rows.append(r)
    elif sub == "binding":
        cols = [col("name", "Reaction", "link"), col("value", "k_fwd", "val", help="units (M, s) depend on the reaction order: see the reaction's page"),
                col("kr", "k_rev", "val", help="units (M, s) depend on the reaction order: see the reaction's page"),
                col("K", "K = k_rev/k_fwd", "val"), col("how", "In the model"), col("src", "File", "src")]
        for rid, b_ in (src.get("binding") or {}).items():
            rows.append(srcrow({"id": rid, "name": rid, "href_id": "reaction:" + rid, "value": b_["kf"], "kr": b_["kr"],
                                "K": b_.get("K"), "how": b_.get("how", "")}, b_))
    elif sub == "complexation":
        c = ((src.get("reactions") or {}).get("complexation")) or {}
        cols = [col("name", "Parameter", "link"), col("value", "Value", "val"), col("units", "Units"),
                col("note", "Note", "clip"), col("src", "File", "src")]
        n = sum(1 for r_ in index.reactions.values() if r_["type"] == "complexation")
        # one of the scalar parameters: its own page, with where it goes
        rows.append(srcrow({"id": "complexation_rate", "name": f"complexation_rate (shared by {n:,} reactions)",
                            "href_hash": "#param=scalars:complexation_rate",
                            "value": c.get("rate"), "units": c.get("unit", ""), "note": c.get("note") or ""}, c))
    elif sub == "metabolite_targets":
        cols = [col("name", "Metabolite", "link"), col("value", "Target (µM)", "val"), col("route", "From"),
                col("measured", "Measured (µM)", "clip"), col("src", "File", "src")]
        for t in src.get("metabolite_targets") or []:
            route = t.get("label") or ""
            if t.get("medium_steps"):
                route += "; then " + "; ".join(t["medium_steps"])
            r = {"id": t["species"], "name": nm(t["id"]), "href_id": t["id"], "value": t["value"] * 1e6,
                 "route": route, "kind": t.get("route"), "consistent": t.get("consistent"),
                 "measured": ", ".join(f"{k} {v * 1e6:.3g}" for k, v in (t.get("measured") or {}).items())}
            if t.get("source"):
                r.update(src=_ref(t["source"]), href_src=t["source"].get("url"))
            rows.append(r)
        filters = [{"key": f"route:{k}", "label": v} for k, v in (
            ("measured", "measured (single study or mean)"), ("rule", "rule-derived"),
            ("biomass", "biomass component"), ("medium", "set by the medium"))]
        filters.append({"key": "not_reproduced", "label": "inconsistent with the source data"})
    elif sub == "mass_fractions":
        cols = [col("name", "Component", "link"), col("value", "Dry-mass fraction (%)", "val"), col("route", "From"),
                col("src", "File", "src")]
        for f in src.get("mass_fractions") or []:
            # on no molecule's page: the How page follows it from its file to the running cell (follow: the record)
            r = {"id": f["id"], "name": f["label"], "value": 100 * f["model"] if f.get("model") is not None else None,
                 "route": f.get("kind", ""), "consistent": f.get("consistent"), "src_rec": f, "follow": True}
            rows.append(srcrow(r, f))
    elif sub == "amino_acids":
        cols = [col("name", "Amino acid", "link"), col("param", "Constant"), col("value", "Value", "val"),
                col("units", "Units"), col("note", "Note", "clip"), col("src", "File", "src")]
        rows = _aa_rows(src.get("amino_acids") or [], nm)
        filters = [{"key": f"k:{k}", "label": v} for k, v in AA_GROUPS.items()]
    elif sub == "rna_decay":
        cols = [col("name", "RNA", "link"), col("kind", "Type"), col("value", "Km, endoRNase (µM)", "val"),
                col("half_life", "Target half-life (min)", "val"), col("hl_from", "Half-life from", "clip"),
                col("src", "Fitted in", "src")]
        for r in src.get("rna_decay") or []:
            b = r["id"].rsplit("[", 1)[0]
            s_ = r.get("source") or {}
            rows.append({"id": r["id"], "name": nm(b), "href_id": b if b in index.entries else None,
                         "kind": r["kind"], "kind_key": r["kind"].replace(" ", "_"), "value": r["km"],
                         "half_life": r.get("half_life_min"),
                         "hl_from": r.get("half_life_from", ""),
                         "src": _ref(s_), "href_src": s_.get("url")})
        filters = [{"key": f"k:{k}", "label": k.replace("_", " ")}
                   for k in ("mRNA", "rRNA", "tRNA", "misc_RNA", "mature_rRNA", "mature_tRNA")]
    for r in rows:                      # a number whose file gives no unit: said, not left as a number on its own
        if "units" in r and not r["units"] and isinstance(r["value"], (int, float)) and not isinstance(r["value"], bool):
            r["no_unit"] = True
    if cols and cols[0]["kind"] == "link":
        for r in rows:
            r["href_id"] = _page_of(index, r.get("href_id") or r["id"], cat)
            if sub in ON_PAGE:                        # the page shows the value: where (the page's data-at)
                r.setdefault("at", sub)
            elif sub in (*OWN_LISTS, "rna_decay"):
                r["at"] = f"{sub}:{r['id']}"
    counts = param_counts(reg, cat, index)
    summary = {"total": len(rows), "numbers": counts.get(sub, len(rows)), "all_numbers": sum(counts.values())}
    return cols, rows, filters, summary


# --------------------------------------------------------------------------- #
# filtering, sorting, paging
# --------------------------------------------------------------------------- #

def overlay_recorded(built, rec: dict, kind: str):
    """A browse table for a generation opened from what it kept (distilled): the
    rows it recorded something for are marked (and pinned first by ``query``),
    with their start/end where the record is a count; every other row says
    'not recorded'. The table keeps all its rows -- the model's breadth -- and
    shows what this run covers."""
    cols, rows, filters, summary = built
    keys = {c["key"] for c in cols}
    cols = list(cols)
    if "rec" not in keys:
        cols.insert(1, col("rec", "Recorded", "text", True, "quantities recorded for it in this run"))
    if "start" not in keys and kind not in ("reactions", "processes", "parameters"):
        cols += [col("start", "Start of run", "num", True, FIRST_STEP), col("end", "End of run", "num", True)]
    out = []
    for r in rows:
        hit = rec.get(r.get("id")) or rec.get(r.get("href_id") or "")
        if hit is None and r.get("gene"):          # a TF (or other gene-keyed) row: its gene's protein
            hit = rec.get(f"gene:{str(r['gene']).lower()}")
        rr = dict(r)
        if hit:
            rr.update(recorded=True, rec=", ".join(hit["what"]))
            if "start" in hit:
                rr.update(start=hit["start"], end=hit["end"], net=hit["end"] - hit["start"])
        else:
            rr.update(recorded=False, rec="not recorded")
        out.append(rr)
    summary = dict(summary, recorded=sum(1 for r in out if r["recorded"]))
    filters = list(filters) + [{"key": "recorded", "label": "recorded in this run"}]
    return cols, out, filters, summary


def _short(v, other=None) -> str:
    """A number to 3 significant figures, or as many as it takes to tell it from ``other``."""
    try:
        x = float(v)
    except (TypeError, ValueError):
        return str(v)
    try:
        y = float(other) if other is not None else None
    except (TypeError, ValueError):
        y = None
    for p in range(3, 8):
        if y is None or f"{x:.{p}g}" != f"{y:.{p}g}":
            return f"{x:,.0f}" if 1e3 <= abs(x) < 1e9 and p <= len(str(int(abs(x)))) else f"{x:.{p}g}"
    return f"{x:.8g}"


def setup_text(item: dict, ref_label: str) -> str:
    """One line on how a model entity was set up differently from the reference
    (differences.by_entity item): a perturbation, a changed input, a refit value."""
    k = item.get("kind")
    if k == "perturbation":
        head = f"perturbed via transcription unit {item.get('name')}" if item.get("via") else "perturbed"
        if item.get("ref") is not None:
            ref = f"{ref_label}: {_short(item['ref'], item.get('value'))}"
        elif item.get("model_value") is not None:
            # the reference does not perturb it: its own value is the model's (a unit's basal
            # synthesis probability), and how far the perturbation moves it
            mv, v = item["model_value"], item.get("value")
            fold = f"; ratio {v / mv:.3g}" if isinstance(v, (int, float)) and mv else ""
            ref = f"{ref_label}: model default {_short(mv, v)}{fold}"
        else:
            ref = f"not set in {ref_label}"
        return f"{head}: {_short(item.get('value'), item.get('ref'))} ({ref})"
    if k == "new":
        return f"only in this model (absent from {ref_label})"
    if k == "tf_refit":
        n = item.get("n", 0)
        return f"fitted TF effect changed on {n} transcription unit{'s' if n != 1 else ''} ({', '.join(item.get('units') or [])}{', …' if n > 5 else ''})"
    if k == "param_new":
        return f"has a {item.get('label')} in this model ({ref_label} has none)"
    if k == "param_missing":
        return f"no {item.get('label')} in this model ({ref_label} has one)"
    what = f"{item.get('sub_label')}{' ' + str(item['what']) if item.get('what') else ''}"
    if k == "input":
        return f"{what} {_short(item.get('value'), item.get('ref'))} ({ref_label}: {_short(item.get('ref'), item.get('value'))})"
    ratio = (item["value"] / item["ref"]) if item.get("ref") else None
    return f"fitted value changed: {what}, ratio {ratio:.3g} (this ÷ reference)" if ratio else f"fitted value changed: {what}"


def overlay_setup(built, diff: dict, kind: str, sub: "str | None" = None):
    """Marks the rows of a browse table whose setup differs from the reference
    (server ``/api/differences``): ``setup_diff`` and a ``setup`` text saying
    how (shown on hover by the row's name), a filter, a count. It
    is about how the run was set up -- parameters and perturbations, from the
    model build and the run's config -- so it applies whether or not the run
    recorded the row."""
    cols, rows, filters, summary = built
    ref = diff.get("ref_label") or "the reference"
    if kind == "parameters":
        items = {(x["sub"], x["id"]): dict(x, kind="input" if x in diff["model"]["inputs"] else "refit")
                 for x in diff["model"]["inputs"] + diff["model"]["refit"] if x["sub"] == sub}
        # a perturbation sets a unit's basal synthesis probability: marked on that row
        if sub == "basal_prob":
            for p in diff.get("perturbations") or []:
                items[(sub, p.get("entity"))] = dict(p, kind="perturbation")
        look = lambda r: [items[(sub, r.get("id"))]] if (sub, r.get("id")) in items else []  # noqa: E731
    else:
        ents = diff.get("by_entity") or {}
        look = lambda r: ents.get(r.get("id")) or ents.get(r.get("href_id") or "") or []  # noqa: E731
    out, n = [], 0
    for r in rows:
        hits = look(r)
        if hits:
            n += 1
            r = dict(r, setup_diff=True, setup="; ".join(dict.fromkeys(setup_text(h, ref) for h in hits)))
        out.append(r)
    if not n:
        return built
    # no column: the page marks the row (a dot by its name; the text on hover), so the table keeps
    # its own columns
    filters = list(filters) + [{"key": "setup", "label": f"parameter differs from {ref}"}]
    return cols, out, filters, dict(summary, setup=n)


def overlay_behaviour(built, ents: dict, ref_label: str, n_compared: int):
    """Marks the rows that differ from the compared run, as Compare variants finds
    them (behaviour.marks): ``behav_diff``, a filter, a count; and on every row
    compared a ``behav`` text (shown on hover by the row's name). No column."""
    cols, rows, filters, summary = built
    out, n, kinds = [], 0, {}
    for r in rows:
        hit = ents.get(r.get("id")) or ents.get(r.get("href_id") or "")
        if hit is None and r.get("gene"):
            hit = ents.get(f"gene:{str(r['gene']).lower()}")
        if hit:
            n += hit["differs"]
            if hit["differs"]:                    # how many rows carry each mark, for the key
                mark = ("here" if hit["up"] else "there") if hit["one"] else ("up" if hit["up"] else "down")
                at = (mark, bool(hit["tested"]))
                kinds[at] = kinds.get(at, 0) + 1
            r = dict(r, behav="; ".join(hit["lines"]), **({"behav_diff": True, "behav_untested": not hit["tested"],
                                                             "behav_up": hit["up"], "behav_one": hit["one"]} if hit["differs"] else {}))
        out.append(r)
    filters = list(filters) + ([{"key": "behav", "label": f"differentially abundant vs {ref_label}"}] if n else [])
    return cols, out, filters, dict(
        summary, behav=n, behav_compared=n_compared, behav_ref=ref_label,
        behav_marks=[[m, t, kinds[m, t]] for m in ("up", "down", "here", "there") for t in (True, False) if (m, t) in kinds])


def untested(res: dict, k: "int | None" = None) -> "str | None":
    """Why no molecule was tested in a comparison of variants (in its contrast ``k``, or in any); None when some were."""
    status = res["status"] if k is None else [res["status"][k]]
    if any("tested" in s for s in status):
        return None
    return "one replicate per variant" if all(g["n"] == 1 for g in res["groups"]) else "no molecule could be tested"


def _replicates(res: dict, k: int, i: int) -> str:
    """The replicates molecule ``i`` was recorded in, on each side of contrast ``k`` ("3 vs 2"); by variant for a trend."""
    w, n = res["contrasts"][k]["weights"], {g["name"]: res["n"][j][i] for j, g in enumerate(res["groups"])}
    up, down = [g for g in w if w[g] > 0], [g for g in w if w[g] < 0]
    if len(up) == len(down) == 1 and len(w) == 2 and set(w.values()) == {1.0, -1.0}:
        return f"{n[up[0]]} vs {n[down[0]]}"
    return ", ".join(f"{g}: {n[g]}" for g in w)


def overlay_comparison(built, res: dict, index=None, export: bool = False):
    """A saved comparison of variants (comparisons.compute) on a list: for each contrast, a log2 fold
    change column and a q column; a row whose molecule is in several compartments takes the one with the
    smallest q (tested), else the largest change, and says which on hover. ``cmpg_called`` marks a row called
    in any contrast (a filter); rows the comparison does not have stay empty, never 0. With nothing tested there is no
    filter, and ``cmpg_untested`` in the summary says why. ``export``: also the replicates and the test's status per
    contrast, for the downloaded table, where nothing else says why a q is empty."""
    from viva_wholecell_explorer.behaviour import entity_of_species
    cols, rows, filters, summary = built
    by: dict = {}
    for i, m in enumerate(res["molecules"]):
        by.setdefault(entity_of_species(m), []).append(i)
    if index is not None:
        for e in list(by):
            sym = ((index.entries.get(e) or {}).get("gene") or {}).get("symbol")
            if sym:
                by.setdefault(f"gene:{sym.lower()}", by[e])
    K = len(res["contrasts"])

    def rank(k, i):
        q, lfc = res["q"][k][i], res["lfc"][k][i]
        return (q is None, q if q is not None else 1.0, -(abs(lfc) if lfc is not None else -1.0))
    out, n = [], 0
    for r in rows:
        ids = by.get(r.get("id")) or by.get(r.get("href_id") or "")
        if ids is None and r.get("gene"):
            ids = by.get(f"gene:{str(r['gene']).lower()}")
        if ids:
            add, hover, called = {}, [], False
            for k in range(K):
                best = min(ids, key=lambda i, k=k: rank(k, i))
                add[f"cmpg{k}_lfc"], add[f"cmpg{k}_q"] = res["lfc"][k][best], res["q"][k][best]
                if export:
                    add[f"cmpg{k}_n"], add[f"cmpg{k}_status"] = _replicates(res, k, best), res["status"][k][best]
                called = called or any(res["call"][k][i] for i in ids)
                if len(ids) > 1:
                    hover.append(f"{res['contrasts'][k]['name']}: {res['molecules'][best]}")
            n += called
            r = dict(r, **add, cmpg_called=called, **({"cmpg_which": "; ".join(hover)} if hover else {}))
        out.append(r)
    new = []
    for k, c in enumerate(res["contrasts"]):
        why = untested(res, k)
        new += [dict(col(f"cmpg{k}_lfc", f"log2FC {c['name']}", "val",
                         help=f"log2 fold change of (value + 1), {c['name']}, in the comparison {res['name']}"),
                     short="log2FC"),
                dict(col(f"cmpg{k}_q", f"q {c['name']}", "val",
                         help=f"Benjamini-Hochberg q, {c['name']}; " + (f"not tested: {why}" if why else "empty when not tested")), short="q")]
        if export:
            new += [col(f"cmpg{k}_n", f"n {c['name']}"), col(f"cmpg{k}_status", f"status {c['name']}")]
    why = untested(res)
    if why is None:
        filters = list(filters) + [{"key": "cmpg", "label": f"significant in {res['name']} (BH q < α)"}]
    return cols + new, out, filters, dict(summary, cmpg=res["name"], cmpg_called=n, cmpg_methods=res["methods"],
                                          **({"cmpg_untested": why} if why else {}))


def overlay_model(built, matched: dict, this_name: str, other_name: str):
    """Marks the rows that have a counterpart in the model compared with (``matching.match``, one list):
    a column naming it (what the match rests on, on hover), ``vs_match`` on every row, filters and counts."""
    cols, rows, filters, summary = built
    pairs = matched["pairs"]
    amb = set(matched.get("ambiguous_a") or [])
    out = []
    for r in rows:
        p = pairs.get(r.get("id"))
        if p:
            r = dict(r, vs=p["name"], vs_id=p["id"], vs_basis=p["basis"], vs_match=True,
                     vs_ids=p["peers"] if "peers" in p else [p["id"]],
                     **({"vs_value": p["value"]} if "value" in p else {}))
        else:
            r = dict(r, vs=None, vs_match=False,
                     vs_basis="ambiguous match (multiple candidates): unpaired" if r.get("id") in amb else None)
        out.append(r)
    cols = cols[:1] + [col("vs", f"In {other_name}", "text",
                           help=f"matched item in {other_name}; match basis on hover")] + cols[1:]
    n = sum(1 for r in out if r["vs_match"])
    filters = list(filters) + [{"key": "vs_both", "label": f"also in {other_name}"},
                               {"key": "vs_only", "label": f"only in {this_name}"}]
    return cols, out, filters, dict(summary, vs_both=n, vs_only=len(out) - n, vs_other=other_name,
                                    vs_this=this_name, vs_other_only=len(matched.get("only_b") or []),
                                    vs_ambiguous=len(amb))


def overlay_model_value(built, other_name: str):
    """A paired parameter's value in the model compared with, beside this model's (after ``overlay_model``)."""
    cols, rows, filters, summary = built
    at = next((i for i, c in enumerate(cols) if c["key"] == "value"), len(cols) - 1) + 1
    kind = next((c["kind"] for c in cols if c["key"] == "value"), "num")
    cols = cols[:at] + [col("vs_value", f"Value in {other_name}", kind,
                            help=f"value of the matched parameter in {other_name}")] + cols[at:]
    return cols, rows, filters, summary


#: the kinds of run column that get the compared model's value beside them: numbers only (a text column such as
#: "Fewest free subunits" or "Created / removed by" names molecules of its own model, not a figure to set beside)
PAIRED_KINDS = ("num", "signed")


def in_another_unit(cols, tcols) -> list:
    """The labels (with their unit) of the run columns ``tcols`` has in another unit than ``cols``: not set side by side."""
    runs = lambda cs: {c["key"]: c for c in cs if c.get("run") and c.get("kind") in PAIRED_KINDS}  # noqa: E731
    mine = runs(cols)
    return [c["label"] for k, c in runs(tcols).items() if k in mine and mine[k].get("unit") != c.get("unit")]


def overlay_model_run(built, theirs, other_name: str, other_run: str):
    """Beside each run column of this list (after ``overlay_model``), the same column from a run of the model
    compared with (``theirs``: that model's own list of this category, built with its run, as its own Explorer
    shows it), in ``vs_<key>``. Each figure is its own run's: Start and End are each run's own start and end,
    totals are over each run.

    A row with several counterparts (``vs_ids``: a process paired by its role) gets their sum, and ``vs_sum``
    says so; or None in a column whose figures do not add up (``sums=False``: a count of distinct species), with
    ``vs_nosum_<key>`` saying why. A row with no counterpart, or one the other run has no figure for, gets None
    (shown "—"), never 0.
    A column the other model's list does not have, or has in another unit, is not paired. Unchanged when no column pairs."""
    cols, rows, filters, summary = built
    tcols, trows = theirs[0], theirs[1]
    have = {(c["key"], c.get("unit")) for c in tcols if c.get("run") and c.get("kind") in PAIRED_KINDS}
    paired = [c for c in cols if c.get("run") and c.get("kind") in PAIRED_KINDS and (c["key"], c.get("unit")) in have]
    if not paired:
        return built
    by_id = {r.get("id"): r for r in trows}
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)  # noqa: E731
    out = []
    for r in rows:
        if r.get("vs_match"):
            got = [by_id[i] for i in dict.fromkeys(r.get("vs_ids") or []) if i in by_id]
            extra = {}
            for c in paired:
                vals = [g[c["key"]] for g in got if num(g.get(c["key"]))]
                if len(got) > 1 and c.get("sums") is False:
                    extra[f"vs_{c['key']}"] = None
                    extra[f"vs_nosum_{c['key']}"] = (f"Not summed: {c['label'].lower()} of its {len(got)} counterparts "
                                                     f"in {other_name}'s run overlap (shared items would be double-counted)")
                    continue
                extra[f"vs_{c['key']}"] = sum(vals) if vals else None
            if len(got) > 1:
                extra["vs_sum"] = (f"the sum of its {len(got)} counterparts in {other_name}'s run: "
                                   + ", ".join(str(g.get("name") or g.get("id")) for g in got))
            r = dict(r, **extra)
        out.append(r)
    new_cols = []
    for c in cols:
        new_cols.append(c)
        if c in paired:
            new_cols.append(dict(col(f"vs_{c['key']}", f"{c['label']} · {other_name}", c["kind"], True,
                                     f"{c['label']} of its counterpart in {other_name}'s run {other_run}"
                                     + (f" ({c['help']})" if c.get("help") else "")), vs_of=c["key"], vs_name=other_name,
                                 short=other_name,               # the page: beside its column, in aqua
                                 **{k: c[k] for k in ("sums", "scales") if k in c}))   # what its partner is
    return new_cols, out, filters, dict(summary, vs_run=other_run, vs_paired=len(paired))



def per_volume(built, own: "dict | None", other: "dict | None" = None):
    """The list's run figures per µm³ of cell: each divided by its own run's recorded volume (``own``: this run's,
    ``other``: the compared model's run's, for the ``vs_`` columns; each ``{"start", "end", "mean"}`` in µm³, or None
    when that run recorded none, and its columns stay as they were).

    Start is divided by the volume at the start, End by the volume at the end, and Net is End's density minus
    Start's (the volume grows, so it is not Net over any one volume). A total or mean over the run (made, used,
    initiations, a rate ...) is divided by the run's mean volume. A column that is not an amount (``scales=False``:
    a share, a count of distinct species) is left as it is. Scaled columns carry ``per`` ("µm³")."""
    cols, rows, filters, summary = built
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)  # noqa: E731
    sides = []                                     # (volume, [(column key, its own key: start, end, net, ...)])
    for vol, mine in ((own, True), (other, False)):
        if not vol:
            continue
        keys = [(c["key"], c.get("vs_of") or c["key"]) for c in cols
                if c.get("run") and c.get("kind") in PAIRED_KINDS and c.get("scales", True)
                and (not c.get("vs_of")) == mine]
        if keys:
            sides.append((vol, keys))
    if not sides:
        return built

    def scaled(r):
        r = dict(r)
        for vol, keys in sides:
            raw = {own_key: r.get(key) for key, own_key in keys}
            start, end = raw.get("start"), raw.get("end")
            for key, own_key in keys:
                x = r.get(key)
                if not num(x):
                    continue
                if own_key == "start":
                    r[key] = x / vol["start"]
                elif own_key == "end":
                    r[key] = x / vol["end"]
                elif own_key == "net" and num(start) and num(end):
                    r[key] = end / vol["end"] - start / vol["start"]
                else:
                    r[key] = x / vol["mean"]
        return r

    done = {key for _, keys in sides for key, _ in keys}
    cols = [dict(c, per="µm³") if c["key"] in done else c for c in cols]
    return cols, [scaled(r) for r in rows], filters, dict(summary, per_volume={"own": own, "other": other})

def _passes(r, f):
    if f == "vs_both":
        return r.get("vs_match")
    if f == "vs_only":
        return r.get("vs_match") is False
    if f == "behav":
        return r.get("behav_diff")
    if f == "cmpg":
        return r.get("cmpg_called")
    if f == "setup":
        return r.get("setup_diff")
    if f == "recorded":
        return r.get("recorded")
    if f == "biological":
        return r.get("group") == "Biological processes"
    if f == "in_medium":
        return r.get("in_medium")
    if f == "fba_active":
        return (r.get("made") or 0) > 0 or (r.get("used") or 0) > 0
    if f == "made_not_used":
        return (r.get("made") or 0) > 0 and not (r.get("used") or 0) > 0
    if f == "used_not_made":
        return (r.get("used") or 0) > 0 and not (r.get("made") or 0) > 0
    if f == "changed":
        return bool(r.get("net"))
    if f == "never_transcribed":
        return r.get("initiations") == 0
    if f == "low_copies":
        return r.get("end") is not None and r["end"] < 10
    if f == "regulated":
        return r.get("n_regulators", 0) > 0
    if f == "kept_as":
        return bool(r.get("kept_as"))
    if f == "default_hl":
        return "default" in str(r.get("hl_kind", ""))
    if f.startswith("t:"):
        return r.get("type_key") == f[2:]
    if f.startswith("k:"):
        return r.get("kind_key") == f[2:]
    if f == "placeholder":
        return str(r.get("label", "")).startswith("placeholder")
    if f == "no_source":
        return r.get("label") == "no source given"
    if f == "unused":
        return bool(r.get("unused"))
    if f == "traced":
        return bool(r.get("from"))
    if f == "not_stored":
        return str(r.get("status", "")).startswith("not in sim_data")
    if f == "default_kind":
        return "default" in str(r.get("kind", ""))
    if f == "has_adjustment":
        return bool(r.get("adjusted"))
    if f == "no_effect":
        return r.get("value") is not None and abs(r["value"] - 1) <= 1e-6
    if f == "off_when_bound":
        return r.get("value") is not None and r["value"] < 0.01
    if f == "has_measured":
        return bool(r.get("measured"))
    if f.startswith("route:"):
        return r.get("kind") == f.split(":", 1)[1]
    if f == "not_reproduced":
        return r.get("consistent") is False
    if f == "operon":
        return (r.get("n_genes") or 0) > 1
    if f == "attenuated":
        return r.get("attenuated")
    if f == "silent":
        return r.get("initiations") == 0
    if f == "never_present":                # recorded, and none at the start or end (not: not recorded)
        return r.get("start") == 0 and r.get("end") == 0
    if f == "formed":
        return (r.get("net") or 0) > 0
    if f == "activator":
        return (r.get("activates") or 0) > 0
    if f == "repressor":
        return (r.get("represses") or 0) > 0
    if f == "bound":
        return (r.get("bound_mean") or 0) > 0
    if f == "changed_molecules":
        return (r.get("made") or 0) > 0 or (r.get("used") or 0) > 0
    if f == "transport":
        return bool(r.get("moves")) and not r.get("crosses")
    if f == "crosses":
        return bool(r.get("crosses"))
    if f == "compartment_check":
        return bool(r.get("check"))
    if f.startswith("mv:"):
        return f[3:] in (r.get("membranes") or ())
    if f.startswith("c:"):                  # in a compartment (a reaction: moves a molecule into or out of it)
        return f[2:] in (r.get("ctags") or ())
    if f == "changed_molecules_u":
        return (r.get("created") or 0) > 0 or (r.get("removed") or 0) > 0
    if f == "kinetics":
        return r.get("kinetics")
    if f == "fba_target":
        return r.get("fba_target")
    if f == "ran":
        return r.get("ran")
    if f == "never_ran":
        return r.get("type_key") == "metabolic" and r.get("ran") is False
    return True


def query(rows, q="", filters=(), sort=None, desc=True, page=0, size=100):
    words = [w for w in (q or "").lower().split() if w]
    # prefixed filters (type, kind, membrane, compartment) are any-of within their prefix; the rest are all-of
    anyof = ("t:", "k:", "mv:", "route:", "c:")
    groups: dict = {}
    for f in filters:
        if f.startswith(anyof):
            groups.setdefault(f.split(":", 1)[0], []).append(f)
    other = [f for f in filters if not f.startswith(anyof)]
    out = []
    for r in rows:
        if words:
            hay = " ".join(str(r.get(k, "")) for k in ("name", "full", "id", "gene", "equation", "enzymes", "param", "kind", "moves",
                                                         "regulators", "tu", "where", "note", "route")).lower()
            if not all(w in hay for w in words):
                continue
        if not all(any(_passes(r, f) for f in g) for g in groups.values()):
            continue
        if not all(_passes(r, f) for f in other):                            # others: all of
            continue
        out.append(r)
    if sort:
        def key(r):
            v = r.get(sort)
            if v is None or v == "":
                return (1, 0)                 # blanks last either way
            if isinstance(v, bool):
                return (0, float(v))
            if isinstance(v, str):
                return (0, v.lower()) if sort != "value" else (1, 0)
            return (0, abs(v) if sort in ("net", "rate", "vs_net", "vs_rate") else v)
        present = [r for r in out if key(r)[0] == 0]
        blank = [r for r in out if key(r)[0] == 1]
        out = sorted(present, key=key, reverse=desc) + blank
    # what the run recorded comes first (overlay_recorded), then what was set up differently
    # (overlay_setup), then what the compared model has too (overlay_model), whatever the sort
    if any(r.get("recorded") or r.get("setup_diff") or r.get("behav_diff") or r.get("vs_match") for r in out):
        out = sorted(out, key=lambda r: (not r.get("recorded"), not r.get("behav_diff"), not r.get("setup_diff"),
                                         not r.get("vs_match")))
    total = len(out)
    return total, out[page * size:(page + 1) * size]
