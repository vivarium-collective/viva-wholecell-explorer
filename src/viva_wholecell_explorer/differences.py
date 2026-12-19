"""What differs between the open run and a reference: the baseline model, or another run.

Two runs can differ in their model build (the cache: which species and
reactions exist, the input data, what ParCa fitted from it) and in what each
run changed when it started (its perturbations, which are not in the build).
Everything here is a plain comparison of two of those; nothing is inferred.

Parameters are split by kind, because they differ for different reasons:

* **input** values come from the model's data files (a half-life, a
  translation efficiency, a kinetic constant): any difference is a change
  someone made, so every one is listed;
* **fitted** values are what ParCa computes from the inputs (basal
  probabilities, TF effects, RNA decay rates): a change to one input moves
  thousands of them a little, so only those that moved by more than
  ``REFIT_THRESHOLD`` are listed, and the rest are counted.
"""
from __future__ import annotations

import math

REFIT_THRESHOLD = 0.10
INPUT_SUBS = ("scalars", "growth_rate", "protein_half_life", "mrna_half_life", "translation_efficiency",
              "kinetics", "binding", "metabolite_targets")
# amino-acid pathway constants (KI, KD, kcat) are computed from other values when the model is
# built: a change elsewhere moves them all a few percent, so they are fitted, not inputs
FITTED_SUBS = ("basal_prob", "tf_effects", "ppgpp", "attenuation", "rna_decay", "amino_acids")
MIXED_SUBS: tuple = ()
SUB_LABEL = {"scalars": "scalar parameters", "growth_rate": "growth-rate-dependent parameters",
             "protein_half_life": "protein half-lives", "mrna_half_life": "mRNA half-lives",
             "translation_efficiency": "translation efficiencies", "kinetics": "enzyme kinetics",
             "binding": "binding constants", "metabolite_targets": "metabolite target concentrations",
             "basal_prob": "basal transcription probabilities", "tf_effects": "TF effects",
             "ppgpp": "ppGpp effects", "attenuation": "transcriptional attenuation", "rna_decay": "RNA decay rates",
             "amino_acids": "amino-acid supply and charging constants"}


def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _rel(a, b) -> float:
    if a == b:
        return 0.0
    return abs(b - a) / max(abs(a), abs(b), 1e-300)


def entity_of(row_id: str) -> str:
    """The model entity a parameter row is about (``TU-1::TF`` -> ``TU-1``, ``X[c]`` -> ``X``)."""
    return str(row_id).split("::")[0].split("[")[0]


def model_diff(idx_a, reg_a, idx_b, reg_b, catalog_mod) -> dict:
    """``a``: the open run's model; ``b``: the reference. New and removed
    species and reactions, changed inputs, and fitted values that moved by
    more than REFIT_THRESHOLD (the rest counted)."""
    ea = {k for k, e in idx_a.entries.items() if e.get("in_model")}
    eb = {k for k, e in idx_b.entries.items() if e.get("in_model")}
    ent = lambda idx, k: {"id": k, "name": (idx.entries.get(k) or {}).get("short") or (idx.entries.get(k) or {}).get("name") or k,  # noqa: E731
                          "kind": (idx.entries.get(k) or {}).get("kind")}
    out = {"species_new": [ent(idx_a, k) for k in sorted(ea - eb)],
           "species_removed": [ent(idx_b, k) for k in sorted(eb - ea)],
           "reactions_new": sorted(set(idx_a.reactions) - set(idx_b.reactions)),
           "reactions_removed": sorted(set(idx_b.reactions) - set(idx_a.reactions)),
           "inputs": [], "refit": [], "refit_small": {}, "params_only": {},
           "categories": category_diff(idx_a, reg_a, idx_b, reg_b, catalog_mod)}
    empty_cat = {"processes": {}}
    for sub in INPUT_SUBS + FITTED_SUBS + MIXED_SUBS:
        try:
            ra = catalog_mod.parameters(idx_a, reg_a, empty_cat, sub)[1]
            rb = catalog_mod.parameters(idx_b, reg_b, empty_cat, sub)[1]
        except Exception:                # noqa: BLE001 -- a subcategory one model cannot give: skipped
            continue
        ref = {r.get("id"): r for r in rb}
        mine_ids = {r.get("id") for r in ra}
        only = {"new": [{"id": r.get("id"), "name": r.get("name") or r.get("id")} for r in ra if r.get("id") not in ref],
                "missing": [{"id": r.get("id"), "name": r.get("name") or r.get("id")} for r in rb if r.get("id") not in mine_ids]}
        if only["new"] or only["missing"]:
            out["params_only"][sub] = dict(only, label=SUB_LABEL.get(sub, sub))
        small = []
        for r in ra:
            o = ref.get(r.get("id"))
            if o is None:
                continue
            a, b = _num(r.get("value")), _num(o.get("value"))
            if a is None or b is None or a == b:
                continue
            fitted = sub in FITTED_SUBS or (sub in MIXED_SUBS and "fitted" in str(r.get("note") or "").lower())
            item = {"sub": sub, "sub_label": SUB_LABEL.get(sub, sub), "id": r.get("id"), "entity": entity_of(r.get("id")),
                    "name": r.get("name") or r.get("id"), "what": r.get("param") or r.get("tf") or "",
                    "value": a, "ref": b, "rel": _rel(b, a), "units": r.get("units") or ""}
            if not fitted:
                out["inputs"].append(item)
            elif item["rel"] > REFIT_THRESHOLD:
                out["refit"].append(item)
            else:
                small.append(item["rel"])
        if small:
            s = sorted(small)
            out["refit_small"][sub] = {"n": len(s), "median": s[len(s) // 2], "label": SUB_LABEL.get(sub, sub)}
    out["inputs"].sort(key=lambda x: -x["rel"])          # the largest changes first
    out["refit"].sort(key=lambda x: (x["sub"], -x["rel"]))
    return out


# the categories whose rows come from the model's data (a cache): compared row by row, as the
# tables show them. Processes and listeners come from the code a run was made with, not its cache.
CATEGORY_KINDS = ("metabolites", "proteins", "complexes", "tus", "tfs", "unique", "reactions")


def category_rows(kind, idx, reg, catalog_mod) -> list:
    """A category's table rows for one model, without a run (what exists, not what happened)."""
    f = {"metabolites": lambda: catalog_mod.metabolites(idx), "proteins": lambda: catalog_mod.proteins(idx, reg),
         "complexes": lambda: catalog_mod.complexes(idx, reg), "tus": lambda: catalog_mod.tus(idx, reg),
         "tfs": lambda: catalog_mod.tfs(idx, reg), "unique": lambda: catalog_mod.unique(idx, {"processes": {}}),
         "reactions": lambda: catalog_mod.reactions(idx, reg)}[kind]
    return f()[1]


def category_diff(idx_a, reg_a, idx_b, reg_b, catalog_mod) -> dict:
    """kind -> {"new": rows only in the run's model, "missing": rows only in the reference},
    each [{id, name}]: what the tables would show in one and not the other."""
    out = {}
    for kind in CATEGORY_KINDS:
        try:
            ra = {r["id"]: r for r in category_rows(kind, idx_a, reg_a, catalog_mod)}
            rb = {r["id"]: r for r in category_rows(kind, idx_b, reg_b, catalog_mod)}
        except Exception:                # noqa: BLE001 -- a category one model cannot give: left out
            continue
        new = [{"id": k, "name": ra[k].get("name") or k} for k in sorted(ra.keys() - rb.keys())]
        missing = [{"id": k, "name": rb[k].get("name") or k} for k in sorted(rb.keys() - ra.keys())]
        if new or missing:
            out[kind] = {"new": new, "missing": missing}
    return out


def perturbation_diff(mine: dict, ref: dict, basal: "dict | None" = None) -> list:
    """Each knob either run set: [{key, entity, value, ref}] (None where a run
    did not set it). ``basal``: id -> the reference model's basal probability,
    shown for a synthesis knob the reference leaves at the model's value."""
    out = []
    for k in sorted(set(mine) | set(ref)):
        a, b = mine.get(k), ref.get(k)
        if a == b:
            continue
        e = entity_of(k)
        out.append({"key": k, "entity": e, "value": a, "ref": b,
                    "model_value": (basal or {}).get(e) if b is None else None})
    return out


def by_entity(model: dict, perts: list) -> dict:
    """entity id -> what differs about it, for the callouts on its page."""
    out: dict = {}
    for p in perts:
        out.setdefault(p["entity"], []).append(dict(p, kind="perturbation"))
    for k in ("inputs", "refit"):
        for x in model.get(k) or []:
            out.setdefault(x["entity"], []).append(dict(x, kind="input" if k == "inputs" else "refit"))
    for x in model.get("species_new") or []:
        out.setdefault(x["id"], []).append({"kind": "new"})
    # a TF effect is the unit's (above) and the TF's: one line per TF, how many units it changed on
    per_tf: dict = {}
    for x in model.get("refit") or []:
        if x.get("sub") == "tf_effects" and "::" in str(x.get("id")):
            per_tf.setdefault(str(x["id"]).split("::", 1)[1], []).append(x.get("name") or x.get("entity"))
    for tf, units in per_tf.items():
        out.setdefault(tf, []).append({"kind": "tf_refit", "n": len(units), "units": units[:5]})
    # a reaction only this model has (one only the reference has has no row here to mark)
    for rid in model.get("reactions_new") or []:
        out.setdefault(rid, []).append({"kind": "new"})
    # a parameter one model has and the other lacks, on the entity it belongs to (a metabolite's
    # homeostatic target, say): "new" here, or "missing" here though the reference has one
    for sub in (model.get("params_only") or {}).values():
        label = str(sub.get("label") or "parameter").rstrip("s")
        for side in ("new", "missing"):
            for x in sub.get(side) or []:
                ent = str(x.get("id", "")).rsplit("[", 1)[0]
                out.setdefault(ent, []).append({"kind": f"param_{side}", "label": label})
    return out
