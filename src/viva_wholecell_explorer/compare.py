"""Two models side by side: any model with any model, or two builds (branches) of one.

A model here is a build and the checkout it belongs to (``server.Model``); everything said about it comes
from its own views, built by its own code. Nothing in this module knows a model family: what a model is
(organism, strain), what it holds and what the Explorer can show for it are each model's own answers.

Phase 1 describes the two models and their sizes, counted as each model's front page counts them. Matching
the molecules of one to the other comes later, and will always say what a match rests on.
"""
from __future__ import annotations

from viva_wholecell_explorer import catalog as catalog_mod

#: what a model holds, in the front page's order and words: (key, label)
SIZES = [("metabolites", "Metabolites"), ("proteins", "Proteins & genes"), ("complexes", "Complexes"),
         ("tus", "Transcription units"), ("tfs", "Transcription factors"), ("unique", "Unique molecules"),
         ("reactions", "Reactions"), ("processes", "Processes"), ("parameters", "Parameters")]

#: what the Explorer can show for a model, beyond its molecules (``server._supports``): (key, label)
FEATURES = [("runs", "Recorded runs"), ("pipeline", "Model pipeline"), ("media", "Media & conditions"),
            ("parca", "ParCa's parameter tables"), ("cell", "Whole-cell page"), ("metabolism", "Escher maps"),
            ("replays", "Replays")]


def sizes(model) -> dict:
    """How many of each a model holds, by the rules its front page counts with (``/api/catalog?kind=counts``)."""
    index, reg, cat = model.index, model.regulation(), model.catalog()
    return {
        "metabolites": sum(1 for e in index.entries.values()
                           if e.get("kind") in catalog_mod.METABOLITE_KINDS and e.get("in_model")),
        "proteins": len(reg["monomers"]),
        "complexes": len(catalog_mod.complexes(index, reg)[1]),
        "tus": len(reg["tus"]),
        "tfs": len(reg["tfs"]),
        "unique": sum(1 for k in index.entries if k.startswith("unique:")),
        "reactions": len(index.reactions),
        "processes": len(cat.get("processes") or {}),
        "parameters": sum(catalog_mod.param_counts(reg, cat, index).values()),
    }


def measurement_areas(catalog) -> dict:
    """A model's measurement areas, as its front page groups them: area -> how many measurements."""
    from viva_wholecell_explorer import measurements as measurements_mod
    try:
        got = measurements_mod.measurements(catalog, None)
    except Exception:                         # noqa: BLE001 -- a catalog that cannot say: no areas
        return {}
    return {a["area"]: a.get("n_fields") or 0 for a in got.get("areas") or []}


def describe(model, key: str, name: str, supports: dict, organism: "dict | None" = None) -> dict:
    """One model, as the comparison shows it: what it is (``organism``: as its pages show it, else its own
    identity's), whose code and which build, what the Explorer can show for it, its sizes and its processes."""
    code = model.code()
    cat = model.catalog()
    processes = sorted(({"name": p.get("name") or k, "label": p.get("label") or k,
                         "class": p.get("process_class") or p.get("class"), "roles": p.get("roles") or []}
                        for k, p in (cat.get("processes") or {}).items()), key=lambda p: p["label"].lower())
    return {"key": key, "name": name, "family": getattr(model, "family", None),
            "organism": organism if organism is not None else (model.identity() or {}).get("organism"),
            "checkout": code.get("name"), "branch": code.get("branch"),
            "commit": (code.get("commit") or "")[:9] or None,
            "build": model.cache.name, "build_path": str(model.cache),
            "supports": {k: bool(supports.get(k)) for k, _ in FEATURES},
            "sizes": sizes(model),
            "processes": processes,
            "measurements": measurement_areas(cat),
            "catalog_unavailable": (cat.get("unavailable") or {}).get("message")}


def overview(a: dict, b: dict) -> dict:
    """The two described models, with their sizes and features lined up, and their processes split into
    those with the same name in both (two builds of one model) and those each has alone."""
    # by the name the pages show (a model's own process keys can carry its prefix: two models may both have
    # "complexation" under different keys); a shared name says only that, not that they do the same thing
    pa = {p["label"].lower(): p for p in a["processes"]}
    pb = {p["label"].lower(): p for p in b["processes"]}
    both = sorted(set(pa) & set(pb), key=str.lower)
    from viva_wholecell_explorer.matching import ROLES
    by_role = [{"role": k, "label": label, "a": [p["label"] for p in a["processes"] if k in p.get("roles", [])],
                "b": [p["label"] for p in b["processes"] if k in p.get("roles", [])]} for k, label in ROLES.items()]
    return {
        "roles": [r for r in by_role if r["a"] or r["b"]],
        "models": [a, b],
        "sizes": [{"key": k, "label": label, "a": a["sizes"].get(k), "b": b["sizes"].get(k)} for k, label in SIZES],
        "features": [{"key": k, "label": label, "a": a["supports"][k], "b": b["supports"][k]}
                     for k, label in FEATURES],
        "processes": {
            "same_name": [{"name": n, "a": pa[n], "b": pb[n]} for n in both],
            "a_only": [pa[n] for n in sorted(set(pa) - set(pb), key=str.lower)],
            "b_only": [pb[n] for n in sorted(set(pb) - set(pa), key=str.lower)],
        },
    }
