"""What the model measures each tick -- its listeners -- by biological area.

A listener is a step that writes a summary of the cell to the ``listeners``
store every tick (``listeners__<listener>__<field>`` in a run's output). The
model declares the full set (the process catalog's ``listener_fields``); a run
records some or all of it (a distilled run keeps a few, plus columns of its
own). This puts both together: every measurement the model or the run has,
grouped by listener and by area, with what this run recorded marked and its
values at the start and end of the generation.

Areas are a reading aid, keyed by listener name; a listener not named here,
and a distilled run's own columns, go to "Other measurements", so nothing a
model or a run adds is dropped.
"""
from __future__ import annotations

AREAS = [
    ("Mass & growth", "the cell's mass, its parts, volume and growth", ("mass", "growth", "unique_molecule_counts")),
    ("Replication", "forks, oriC, initiation and DnaA", ("replication_data", "dnaA_binding", "dnaa_binding")),
    ("Transcription", "RNA polymerases, synthesis probabilities and RNAs made", ("rnap_data", "rna_synth_prob", "transcript_elongation_listener", "rna_counts")),
    ("Translation", "ribosomes, elongation, tRNA charging and ppGpp", ("ribosome_data", "growth_limits", "monomer_counts")),
    ("Metabolism", "FBA, enzyme kinetics, ATP and exchange", ("fba_results", "enzyme_kinetics", "fba_bridge", "atp", "exchange_fluxes", "exchange")),
]
# a listener's own name where the generic one ("likelihood") would mislead: the log-likelihood of
# each tick's random initiation draws, for parameter inference -- zero unless initiation runs in
# Poisson mode. It is not a measure of how well the model fits data. (In Other measurements.)
LABELS = {"likelihood": "log-likelihood (for inference)"}
OWN = "Computed by the run"          # a distilled run's own columns (not a listener's): a listener entry
OTHER = "Other measurements"         # the area for them, and for listeners the areas do not name
OTHER_DESC = "the log-likelihood used for inference, listeners a model adds, and columns a run computed itself"


_STOP = {"n", "idx", "count", "total", "cumulative", "per", "of", "number", "num", "data", "listener", "the"}


def _tokens(name: str) -> set:
    import re
    out = set()
    for w in re.split(r"[^A-Za-z0-9]+", name):
        w = w.lower()
        if len(w) > 3 and w.endswith("s"):
            w = w[:-1]
        if w and w not in _STOP:
            out.add(w)
    return out


def place_own_columns(columns: list, listener_fields: dict) -> dict:
    """A run's own (distilled) columns, matched to the listener they come from
    by name: an exact field name, else the words they share with a listener's
    name and fields, each word weighted by how few listeners have it (a word
    every listener has says nothing). ``listener_fields``: listener -> field
    names. Returns column -> (listener, how); a column whose best match is
    shared with another listener, or that matches nothing, is left out."""
    vocab = {L: _tokens(L) | set().union(*[_tokens(f) for f in fs]) if fs else _tokens(L)
             for L, fs in listener_fields.items()}
    df: dict = {}
    for words in vocab.values():
        for w in words:
            df[w] = df.get(w, 0) + 1
    out = {}
    for col in columns:
        exact = [L for L, fs in listener_fields.items() if col in fs]
        if len(exact) == 1:
            out[col] = (exact[0], f"the same name as a {exact[0].replace('_', ' ')} field")
            continue
        words = _tokens(col)
        score = {L: sum(1.0 / df[w] for w in words & v) for L, v in vocab.items()}
        best = sorted(score.items(), key=lambda kv: -kv[1])
        if best and best[0][1] > 0 and (len(best) == 1 or best[0][1] > best[1][1]):
            shared = sorted(words & vocab[best[0][0]])
            out[col] = (best[0][0], f"matched by name ({', '.join(shared)})")
    return out


def listener_of(column: str) -> "str | None":
    return column.split("__")[1] if column.startswith("listeners__") and column.count("__") >= 1 else None


def area_of(listener: "str | None") -> str:
    if listener is None:
        return OTHER
    for name, _, ls in AREAS:
        if listener in ls:
            return name
    return OTHER


def _label(listener: str) -> str:
    return LABELS.get(listener) or listener.replace("_listener", "").replace("_", " ")


def measurements(catalog: "dict | None", recorded: "dict | None") -> dict:
    """``catalog``: the process catalog (None if it could not be built);
    ``recorded``: run_view.recorded_columns for the open run (None without one).
    Returns {"areas": [{area, desc, listeners: [...], n_fields, n_recorded}],
    "declared": bool}; each listener {name, label, area, writers, fields:
    [{column, label, unit, array, recorded, first, last, constant, links}]}."""
    from v2ecoli.browser.run_view import _column_label, _column_unit
    listeners: dict = {}

    def lst(name):
        key = name or OWN
        if key not in listeners:
            listeners[key] = {"name": key, "label": _label(name) if name else OWN, "area": area_of(name),
                              "writers": [], "fields": {}}
        return listeners[key]

    for f in (catalog or {}).get("listener_fields") or []:
        lst(f["listener"])["fields"][f["column"]] = {
            "column": f["column"], "label": _column_label(f["column"]), "unit": _column_unit(f["column"]),
            "array": f["array"], "recorded": False}
    for p in ((catalog or {}).get("processes") or {}).values():
        for name in p.get("writes_listeners") or []:
            if name in listeners or any(x["listener"] == name for x in (catalog or {}).get("listener_fields") or []):
                lst(name)["writers"].append({"path": p["path"], "label": p["label"], "kind": p["kind"]})
    placed: dict = {}
    if recorded:
        cols = [c for g in recorded.get("groups") or [] for c in g["columns"]]
        # a run's own columns: a molecule's count (its manifest says which) is a molecule, shown with
        # the molecules; the rest are placed with the listener they come from, when the name says
        own = [c for c in cols if listener_of(c["column"]) is None]
        counts = {c["column"] for c in own if any(x.get("how") == "count" for x in c.get("links") or [])}
        fields_of: dict = {}
        for f in (catalog or {}).get("listener_fields") or []:
            fields_of.setdefault(f["listener"], set()).add(f["column"].split("__", 2)[-1])
        for c in cols:
            if listener_of(c["column"]):
                fields_of.setdefault(listener_of(c["column"]), set()).add(c["column"].split("__", 2)[-1])
        placed = place_own_columns([c["column"] for c in own if c["column"] not in counts], fields_of)
        for c in cols:
            if c["column"] in counts:
                continue
            home, how = placed.get(c["column"], (listener_of(c["column"]), None))
            fields = lst(home)["fields"]
            same = f"listeners__{home}__{c['column']}"
            if how and same in fields:            # the declared field it is: fill that row, not a second
                f = fields[same]
                f["source"] = c["column"]
            else:
                f = fields.setdefault(c["column"], {
                    "column": c["column"], "label": c["label"], "unit": c["unit"], "array": False})
            f.update(recorded=True, label=f.get("label") if f.get("source") else c["label"], first=c["first"],
                     last=c["last"], constant=c["constant"], links=c.get("links") or [], array=False)
            if how:
                f["derived"] = how                # the run computed it; placed here by its name
        for col in recorded.get("vectors") or []:
            f = lst(listener_of(col))["fields"].setdefault(col, {
                "column": col, "label": _column_label(col), "unit": _column_unit(col), "array": True})
            f.update(recorded=True, array=True)
    order = {name: i for i, (name, _, _) in enumerate(AREAS)}
    desc = {name: d for name, d, _ in AREAS}
    areas: dict = {}
    for L in listeners.values():
        fields = sorted(L["fields"].values(), key=lambda f: (not f["recorded"], f["array"], f["label"]))
        L = dict(L, fields=fields, n_fields=len(fields), n_recorded=sum(f["recorded"] for f in fields),
                 writers=sorted(L["writers"], key=lambda w: (w["kind"] != "listener", w["label"])))
        a = areas.setdefault(L["area"], {"area": L["area"], "desc": desc.get(L["area"], OTHER_DESC),
                                         "listeners": []})
        a["listeners"].append(L)
    out = []
    for a in sorted(areas.values(), key=lambda a: order.get(a["area"], len(AREAS))):
        # listeners first, then the run's own columns
        a["listeners"].sort(key=lambda x: (x["name"] == OWN, -x["n_recorded"], x["label"]))
        a["n_fields"] = sum(x["n_fields"] for x in a["listeners"])
        a["n_recorded"] = sum(x["n_recorded"] for x in a["listeners"])
        out.append(a)
    return {"areas": out, "declared": bool((catalog or {}).get("listener_fields")),
            # column -> listener, for a run's own columns placed by name (their listener's page draws them)
            "placed": {c: L for c, (L, _) in placed.items()}}
