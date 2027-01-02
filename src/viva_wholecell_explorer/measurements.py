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
    ("Mass & growth", "cell mass, mass components, volume and growth rate", ("mass", "growth")),
    ("Replication", "forks, oriC and initiation", ("replication_data",)),
    ("Transcription", "RNA polymerase activity, synthesis probabilities and transcript counts", ("rnap_data", "rna_synth_prob", "transcript_elongation_listener", "rna_counts")),
    ("Translation", "ribosome activity, elongation, tRNA charging and ppGpp", ("ribosome_data", "growth_limits", "monomer_counts")),
    ("Metabolism", "FBA, enzyme kinetics, ATP and exchange", ("fba_results", "enzyme_kinetics", "fba_bridge", "atp", "exchange_fluxes", "exchange")),
]
# a listener whose fields belong to different areas: each field goes to the area of what it counts
# (unique_molecule_counts: one count per unique-molecule type). A field the map does not name goes
# to Other measurements.
FIELD_AREAS = {
    "unique_molecule_counts": {
        "oriC": "Replication", "active_replisome": "Replication", "full_chromosome": "Replication",
        "chromosome_domain": "Replication", "chromosomal_segment": "Replication", "DnaA_box": "Replication",
        "active_RNAP": "Transcription", "RNA": "Transcription", "promoter": "Transcription", "gene": "Transcription",
        "active_ribosome": "Translation",
    },
}


def field_area(listener: str, column: str, default: str) -> str:
    """The area a field of ``listener`` is shown in: its own (FIELD_AREAS) for a split listener."""
    by = FIELD_AREAS.get(listener)
    if by is None:
        return default
    return by.get(str(column).rsplit("__", 1)[-1], OTHER)


# what a list field holds, one value per... : the model's entities a list of that length matches
# (its name settles a tie: per_cistron is per gene, per_TU per transcription unit), or, for a list
# whose length changes tick to tick, the molecules it lists (by the field's name)
ENTITY_LINK = {"transcription unit": "#browse=tus", "mRNA transcription unit": "#browse=tus",
               "rRNA transcription unit": "#browse=tus", "attenuated transcription unit": "#browse=tus",
               "gene": "#browse=proteins", "mRNA gene": "#browse=proteins", "rRNA gene": "#browse=proteins",
               "protein": "#browse=proteins", "metabolic reaction": "#browse=reactions",
               "kinetically constrained reaction": "#browse=reactions", "exchange molecule": "#media",
               "bulk molecule": "#browse=metabolites",
               "transcription factor": "#browse=tfs", "complexation reaction": "#browse=complexes",
               "equilibrium product molecule": "#browse=complexes"}
NAME_HINTS = (("per_cistron", ("gene", "mRNA gene", "rRNA gene")), ("cistron", ("gene", "mRNA gene", "rRNA gene")),
              ("per_tu", ("transcription unit", "mRNA transcription unit", "rRNA transcription unit")),
              ("_tu", ("transcription unit", "mRNA transcription unit", "rRNA transcription unit")),
              ("aa_importers", ("amino acid importer",)), ("aa_exporters", ("amino acid exporter",)),
              ("unprocessed_rnas", ("unprocessed RNA",)), ("mature_rnas", ("mature RNA",)),
              ("maturation_enzyme", ("RNA maturation enzyme",)), ("complexation_events", ("complexation reaction",)),
              ("equilibrium_listener__reaction_rates", ("equilibrium product molecule",)))
# entities a list is matched to only by its name (their sizes are too common to go by alone)
HINT_ONLY = {"amino acid importer", "amino acid exporter", "unprocessed RNA", "mature RNA", "RNA maturation enzyme",
             "complexation reaction", "equilibrium product molecule"}
# a list with one entry per event this tick (not per molecule present)
EVENTS = (("collision_coordinates", "collision"),)
MOLECULES = (("active_rnap", "active RNA polymerase"), ("dnaa_box", "DnaA box"), ("fork", "replication fork"),
             ("bound_tf", "bound transcription factor"), ("mrna_tu_index", "mRNA being translated"),
             ("n_ribosomes_on_each_mrna", "mRNA being translated"), ("polysomes", "mRNA being translated"),
             ("oric", "oriC"), ("replisome", "replisome"), ("ribosome", "active ribosome"))
# the per-entity lists a page draws (field -> what draws it)
DRAWN = {"target_rna_synth_prob": "each transcription unit's page", "actual_rna_synth_prob": "each transcription unit's page",
         "rna_init_event": "each transcription unit's page", "mRNA_counts": "each mRNA transcription unit's page",
         "full_mRNA_counts": "each mRNA transcription unit's page", "mRNA_cistron_counts": "each gene's page",
         "counts_attenuated": "each attenuated transcription unit's page",
         "fork_coordinates": "the replication fork chart", "fork_domains": "the replication fork chart",
         "fork_unique_index": "the replication fork chart",      # which fork: each line is one
         "n_actual_bound": "the transcription factor chart",
         # what the target is made of: the breakdown on each unit's box
         "basal_per_TU": "each transcription unit's page", "regulated_per_TU": "each transcription unit's page",
         "promoter_copy_number": "each transcription unit's page", "tu_is_overcrowded": "each transcription unit's page",
         "target_rna_synth_prob_per_cistron": "each gene's page", "actual_rna_synth_prob_per_cistron": "each gene's page",
         "gene_copy_number": "each gene's page", "rna_init_event_per_cistron": "each gene's page",
         "count_RNA_degraded_per_cistron": "each gene's page",
         "n_available_promoters": "each transcription factor's page", "p_promoter_bound": "each transcription factor's page",
         "n_promoter_bound": "each transcription factor's page",
         # which TF is on which unit's promoters: how often, on each unit's and TF's page
         "bound_TF_TUs": "each transcription unit's and transcription factor's page",
         # where each bound TF is: the start of its unit's promoter, and which chromosome copy
         "bound_TF_coordinates": "the bound transcription factor map",
         "bound_TF_domains": "the bound transcription factor map",
         "bound_TF_indexes": "each transcription unit's and transcription factor's page",
         # where each active RNA polymerase is, which chromosome copy, which one (identity), the
         # ones making rRNA or tRNA, and the ribosomes on its unfinished mRNA
         "active_rnap_coordinates": "the RNA polymerase map", "active_rnap_domain_indexes": "the RNA polymerase map",
         "active_rnap_unique_indexes": "the RNA polymerase map",
         "active_rnap_on_stable_RNA_indexes": "the RNA polymerase map",
         "active_rnap_n_bound_ribosomes": "the ribosomes-on-unfinished-mRNA chart",
         # where a fork knocked an RNAP off (head-on / co-directional), and the transcripts cut short
         "headon_collision_coordinates": "the RNA polymerase map",
         "codirectional_collision_coordinates": "the RNA polymerase map",
         "incomplete_transcription_event": "each transcription unit's page",
         # transcripts full-length and still being made; rRNA being made; transcripts finished
         "partial_mRNA_counts": "each mRNA transcription unit's page",
         "full_mRNA_cistron_counts": "each gene's page", "partial_mRNA_cistron_counts": "each gene's page",
         "partial_rRNA_counts": "each rRNA transcription unit's page", "partial_rRNA_cistron_counts": "each gene's page",
         "count_rna_synthesized": "each transcription unit's page",
         "reaction_fluxes": "each metabolite's and reaction's page", "external_exchange_fluxes": "Media & conditions",
         "target_fluxes": "each reaction's page", "actual_fluxes": "each reaction's page",
         "bulk__count": "each molecule's page"}


# where a chart of the whole list is: its listener's charts page (the Explorer draws it there)
# growth_limits: each amino acid's, tRNA's and NTP's entries, on its own page (charts and its table)
DRAWN.update({k: "each amino acid's page" for k in (
    "aa_synthesis", "aa_import", "aa_export", "aa_supply", "trna_charged", "aas_used", "aa_count_diff",
    "aa_request_size", "aa_allocated", "aa_pool_size", "aa_conc", "charged_trna_conc", "uncharged_trna_conc",
    "synthetase_conc", "fraction_aa_to_elongate", "aa_supply_fraction_fwd", "aa_supply_fraction_rev",
    "aa_supply_enzymes_fwd", "aa_supply_enzymes_rev", "aa_in_media", "spot_deg_inhibited")})
DRAWN.update({"fraction_trna_charged": "each tRNA's page", "net_charged": "each tRNA's page",
              "ntp_pool_size": "each NTP's page", "ntp_request_size": "each NTP's page", "ntp_used": "each NTP's page",
              "rela_syn": "the ppGpp page",
              # ribosome_data's and metabolism's lists per amino acid: in the same table
              "aa_counts": "each amino acid's page", "aa_count_in_sequence": "each amino acid's page",
              "translation_supply": "each amino acid's page", "target_aa_conc": "each amino acid's page",
              # each transporter's count (bulk_total), which its own page charts
              "aa_importers": "each amino acid importer's page", "aa_exporters": "each amino acid exporter's page",
              # RNA maturation: per unprocessed unit (its page, Transcription of this unit), per mature
              # RNA (its gene's card), and each processing enzyme's count (its own page)
              "unprocessed_rnas_consumed": "each unprocessed RNA's page", "mature_rnas_generated": "each mature RNA's page",
              "maturation_enzyme_counts": "each RNA maturation enzyme's page",
              # complexation: how often each reaction ran, on its reaction's line (each complex's page)
              "complexation_events": "each complexation reaction's line",
              "dnaa_box_pool_label": "the DnaA box page",
              # equilibrium: one value per product molecule (not per reaction, whatever the name)
              "reaction_rates": "each equilibrium reaction's line",
              # ribosome_data per protein: on each protein's page (its translation, in the Protein card)
              **{k: "each protein's page" for k in (
                  "ribosome_init_event_per_monomer", "target_prob_translation_per_transcript",
                  "actual_prob_translation_per_transcript", "mRNA_is_overcrowded", "n_ribosomes_per_transcript",
                  "n_ribosomes_on_partial_mRNA_per_transcript")},
              # each protein's copies, free and in complexes, machinery and bound TFs: each protein's
              # page counts the same total from the verified ledger (equal every tick, but for a
              # protein a multi-product reaction holds; that page says so)
              "monomer_counts": "each protein's page",
              # metabolism's homeostatic molecules: target, objective term and shadow price on each one's page
              "target_concentrations": "each homeostatic metabolite's page",
              "homeostatic_objective_values": "each homeostatic metabolite's page",
              "shadow_prices": "each homeostatic metabolite's page",
              # kinetically constrained reactions: the target's bounds and objective term; every
              # reaction: its reduced cost (each reaction's page)
              "target_fluxes_lower": "each reaction's page", "target_fluxes_upper": "each reaction's page",
              "kinetic_objective_values": "each reaction's page", "reduced_costs": "each reaction's page",
              # each exchange molecule's import limit: the Media & conditions exchange table
              "constrained_molecules": "Media & conditions", "unconstrained_molecules": "Media & conditions",
              "uptake_constraints": "Media & conditions",
              # the elongation histograms: on the active ribosome page
              "actual_elongation_hist": "the active ribosome page",
              "elongations_non_terminating_hist": "the active ribosome page"})

DRAWN_AT = {"fork_coordinates": "#listener=replication_data", "fork_domains": "#listener=replication_data",
            "bound_TF_coordinates": "#listener=rna_synth_prob", "bound_TF_domains": "#listener=rna_synth_prob",
            "fork_unique_index": "#listener=replication_data",
            "n_actual_bound": "#listener=rna_synth_prob",
            "rela_syn": "#id=GUANOSINE-5DP-3DP",
            "dnaa_box_pool_label": "#id=unique%3ADnaA_box",
            "actual_elongation_hist": "#id=unique:active_ribosome",
            "elongations_non_terminating_hist": "#id=unique:active_ribosome",
            **{f"active_rnap_{k}": "#listener=rnap_data" for k in
               ("coordinates", "domain_indexes", "unique_indexes", "on_stable_RNA_indexes", "n_bound_ribosomes")},
            "headon_collision_coordinates": "#listener=rnap_data",
            "codirectional_collision_coordinates": "#listener=rnap_data"}


# recorded, but not drawn: (short, why)
NOT_DRAWN_WHY = {
    "expected_rna_init_per_cistron": ("truncated to integers when recorded",
                                      "truncated to integers when recorded (stored as uint16), so most genes read 0; "
                                      "each gene's page shows its recorded initiations instead"),
    "max_p_per_protein": ("per-protein initiation cap",
                          "polypeptide initiation's limit on each protein's share (max_p × its mRNA copies); "
                          "only a capped time step uses it, and each protein's page says how many time steps crowding "
                          "capped it (mRNA_is_overcrowded)"),
    "protein_mass_on_polysomes": ("nascent polypeptide mass per mRNA",
                                  "nascent polypeptide mass (fg) on the ribosomes of each full-length mRNA "
                                  "(translation deriver); the Explorer draws the ribosomes on each mRNA instead"),
    # where each DnaA box is: what it says, not whether boxes bind (that depends on the model and
    # the run's settings: the DnaA box page says it, from the run's own data)
    **{k: ("DnaA box positions",
           "chromosomal position of each DnaA box (and its chromosome copy); the DnaA box page plots their "
           "number, and by pool") for k in ("dnaa_box_coordinates",
                                                                     "dnaa_box_domain_index")},
    # a full column name, where the field's own name is too general
    "bulk__id": ("bulk molecule ids, not a measurement",
                 "index of the bulk count array: the id of every bulk molecule. Each molecule's page plots its count"),
}

# drawn on several pages, each linked: [text, href]
DRAWN_LINKS = {
    "mRNA_TU_index": [["each mRNA transcription unit's page", "#browse=tus"],
                      ["the active ribosome page", "#id=unique:active_ribosome"]],
    "n_ribosomes_on_each_mRNA": [["each mRNA transcription unit's page", "#browse=tus"],
                                 ["the active ribosome page", "#id=unique:active_ribosome"]],
}

# recorded, but a copy of a field that is drawn: which, and why (polypeptide_elongation.py)
SAME_AS = {
    "original_aa_supply": "identical to aa supply: both are written from one value, after the supply is "
                          "adjusted for the amino acid concentrations",
    "aa_supply_aa_conc": "aa conc in mM: the listener writes aa_conc × 10⁻³",
    # transcript_initiation.py: rna_init_event[idx_rRNA], and that ÷ the polymerases started
    "rRNA_initiated_TU": "rnap data's rna init event for the 7 rRNA units, which each unit's page "
                         "draws as transcription started",
    "rRNA_init_prob_TU": "each rRNA unit's initiations ÷ total rna init (every RNA polymerase started "
                         "that time step): the realised fraction, not a synthesis probability",
    # allocator.py: the ATP row of each partitioned process's request and grant
    "atp_requested": "ATP requested from the allocator by RNA degradation, transcript elongation and polypeptide "
                     "elongation; shown on each process page under “Requested, allocated, consumed”",
    "atp_allocated_initial": "ATP allocated to each of those processes; shown on each process page under “Requested, allocated, consumed”",
    # metabolism.py: counts read and written at metabolism's turn in the tick
    "delta_metabolites": "net change of each metabolite by metabolism per time step; shown on each metabolite's page under "
                         "“Production and consumption by process”",
    "metabolite_counts_init": "each of metabolism's molecules' count when metabolism runs, before its change; "
                              "each metabolite's page draws its count",
    "metabolite_counts_final": "metabolite counts init + delta metabolites: the count after metabolism's change",
    "catalyst_counts": "each catalyst's count when metabolism runs; each one's page draws its count",
    "enzyme_counts_init": "each kinetic enzyme's count when metabolism runs; each one's page draws its count",
    "conc_updates": "target concentrations that metabolism recomputes each time step, for a subset of its molecules "
                    "(their entries of target concentrations)",
    "base_reaction_fluxes": "reaction fluxes summed to base reactions (metabolism's reaction mapping "
                            "matrix); each reaction's page draws its flux",
}

# drawn on the pages of more than one kind of entity: a link to each kind's table
DRAWN_ON_PAGES = {"bound_TF_TUs": ("transcription unit", "transcription factor"),
                  "bound_TF_indexes": ("transcription unit", "transcription factor")}


def describe_list(column: str, length: "tuple | None", sizes: dict) -> dict:
    out = _describe_list(column, length, sizes)
    leaf = str(column).split("__")[-1]
    at = DRAWN_AT.get(leaf)
    if at and out.get("drawn"):
        out["drawn_href"] = at
    why = NOT_DRAWN_WHY.get(str(column)) or NOT_DRAWN_WHY.get(leaf)
    if why:
        out["not_drawn_short"], out["not_drawn_why"] = why
    if leaf in DRAWN_LINKS:
        out["drawn"] = out.get("drawn") or DRAWN_LINKS[leaf][0][0]
        out["drawn_links"] = DRAWN_LINKS[leaf]
    if leaf in SAME_AS:
        out["same_as"] = SAME_AS[leaf]
    if leaf in DRAWN_ON_PAGES and out.get("drawn"):
        out["drawn_links"] = [[f"each {k}'s page", ENTITY_LINK[k]] for k in DRAWN_ON_PAGES[leaf]]
    return out


def _describe_list(column: str, length: "tuple | None", sizes: dict) -> dict:
    """What one value of a list field is: {"kind": "entity"|"molecule"|"empty"|"item"|"unknown",
    "what", "n" (or "lo"/"hi"), "href", "drawn"}."""
    leaf = str(column).split("__")[-1]
    low = str(column).lower()
    if not length:
        return {"kind": "unknown"}
    lo, hi = length
    if hi == 0:
        return {"kind": "empty"}
    drawn = DRAWN.get(str(column)) or DRAWN.get(leaf)
    if leaf.endswith("_hist") or "_hist_" in leaf:      # bins, whatever else has as many entries
        return {"kind": "histogram", "n": hi, "drawn": drawn}
    if lo != hi:
        ev = next((name for key, name in EVENTS if key in low), None)
        if ev:
            return {"kind": "molecule", "what": ev, "event": True, "lo": lo, "hi": hi, "drawn": drawn}
        what = next((name for key, name in MOLECULES if key in low), "molecule")
        return {"kind": "molecule", "what": what, "lo": lo, "hi": hi, "drawn": drawn}
    matches = [k for k, v in sizes.items() if v == hi]
    hinted = False
    for key, prefer in NAME_HINTS:
        if key in low:
            m = [k for k in matches if k in prefer]
            if m:
                matches, hinted = m, True
                break
    if not hinted:
        matches = [k for k in matches if k not in HINT_ONLY]
    if len(matches) >= 1:
        what = matches[0]
        return {"kind": "entity", "what": what, "n": hi, "href": ENTITY_LINK.get(what), "drawn": drawn}
    return {"kind": "item", "n": hi, "drawn": drawn}


def zero_why(column: str, reasons=()) -> "dict | None":
    """{"name", "short", "detail"} for a field whose zero has a known reason, else None. The reasons
    are the model's own (the process catalog's ``zero_reasons``, built and checked with its code)."""
    import re
    for r in reasons:
        if re.search(r["pattern"], str(column)):
            return {"name": r["name"], "short": r["short"], "detail": r["detail"]}
    return None


# a listener's own name where the generic one ("likelihood") would mislead: the log-likelihood of
# each tick's random initiation draws, for parameter inference -- zero unless initiation runs in
# Poisson mode. It is not a measure of how well the model fits data. (In Other measurements.)
LABELS = {"likelihood": "log-likelihood (for inference)"}
OWN = "Computed by the run"          # a distilled run's own columns (not a listener's): a listener entry (a key)
OWN_LABEL = "Derived columns (computed by the run)"          # how the page names it
OTHER = "Other measurements"         # the area for them, and for listeners the areas do not name
OTHER_DESC = "log-likelihood (inference), model-specific listeners, derived columns"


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


def with_declared_columns(catalog: "dict | None", spec: "dict | None") -> "dict | None":
    """The catalog with the listener columns the model's own whole-cell page reads (its builder's ``whole_cell``)
    among its fields. A listener can be declared as a store with no fields listed (v2ecoli's unique-molecule
    counts); these are ones the model does name."""
    if not catalog or not spec:
        return catalog
    fields = list(catalog.get("listener_fields") or [])
    have = {f["column"] for f in fields}
    for q in [x for p in spec.get("panels") or [] for x in p["series"]] + list(spec.get("extra") or []):
        for c in (q.get("column"), q.get("recorded")):
            if c and c not in have and listener_of(c) and c.count("__") > 1:
                have.add(c)
                fields.append({"listener": listener_of(c), "column": c, "array": False})
    return dict(catalog, listener_fields=fields)


def measurements(catalog: "dict | None", recorded: "dict | None") -> dict:
    """``catalog``: the process catalog (None if it could not be built);
    ``recorded``: run_view.recorded_columns for the open run (None without one).
    Returns {"areas": [{area, desc, listeners: [...], n_fields, n_recorded}],
    "declared": bool}; each listener {name, label, area, writers, fields:
    [{column, label, unit, array, recorded, first, last, constant, links}]}."""
    from viva_wholecell_explorer.run_view import _column_label, _column_unit
    units = (catalog or {}).get("column_units")          # the catalog's own model's; without one, the Explorer's
    reasons = ((catalog or {}).get("zero_reasons") or {}).get("reasons") or []   # the model's own
    listeners: dict = {}
    # the area a model's own builder puts a listener in (``listener_fields[].area``): one of the general
    # areas every model's pages share (Mass & growth, Replication ...), so two models line up; else by name
    known = {name for name, _, _ in AREAS} | {OTHER}
    declared = {f["listener"]: f["area"] for f in (catalog or {}).get("listener_fields") or []
                if f.get("area") in known}

    def lst(name):
        key = name or OWN
        if key not in listeners:
            listeners[key] = {"name": key, "label": _label(name) if name else OWN_LABEL,
                              "area": declared.get(name) or area_of(name), "writers": [], "fields": {}}
        return listeners[key]

    for f in (catalog or {}).get("listener_fields") or []:
        lst(f["listener"])["fields"][f["column"]] = {
            "column": f["column"], "label": _column_label(f["column"]), "unit": _column_unit(f["column"], units),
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
                     last=c["last"], constant=c["constant"], missing=c.get("missing") or 0, steps=c.get("steps"), links=c.get("links") or [], array=False,
                     no_unit=not f["unit"] and bool(c.get("no_unit")))
            if how:
                f["derived"] = how                # the run computed it; placed here by its name
        for c in recorded.get("texts") or []:            # a text at each time step: shown, never plotted
            f = lst(listener_of(c["column"]))["fields"].setdefault(c["column"], {"column": c["column"], "label": c["label"], "unit": ""})
            f.update(c, recorded=True, array=False, text=True, no_unit=False)
        for col in recorded.get("vectors") or []:
            f = lst(listener_of(col))["fields"].setdefault(col, {
                "column": col, "label": _column_label(col), "unit": _column_unit(col, units), "array": True})
            f.update(recorded=True, array=True, no_unit=not f["unit"] and col in (recorded.get("vectors_no_unit") or []))
    for L0 in listeners.values():
        # a store declared with no fields listed is not itself a field, once the run shows what it holds
        for c in [c for c, f in L0["fields"].items() if not f["recorded"] and any(
                g["recorded"] and k.startswith(c + "__") for k, g in L0["fields"].items())]:
            del L0["fields"][c]
        for f in L0["fields"].values():
            w = zero_why(f["column"], reasons)
            if w:
                f["why_zero"] = w
    order = {name: i for i, (name, _, _) in enumerate(AREAS)}
    desc = {name: d for name, d, _ in AREAS}
    # a model whose listeners the areas do not name at all (viva-mgen's: physiology, metabolism, genome ...):
    # each of its listener groups is an area of its own, named after it, rather than one "Other" for all
    own_named = [L0 for L0 in listeners.values() if L0["name"] != OWN]
    if len(own_named) > 1 and all(L0["area"] == OTHER for L0 in own_named) and not declared and not any(
            L0["name"] in FIELD_AREAS for L0 in own_named):
        for L0 in sorted(own_named, key=lambda x: x["label"]):
            name = L0["label"][:1].upper() + L0["label"][1:]
            L0["area"] = name
            desc[name] = f"listener fields for {L0['label']}"
            order[name] = len(order)
    areas: dict = {}
    for L0 in listeners.values():
        fields = sorted(L0["fields"].values(), key=lambda f: (not f["recorded"], f["array"], f["label"]))
        # a split listener appears in each area its fields belong to, with those fields
        parts: dict = {}
        for f in fields:
            parts.setdefault(field_area(L0["name"], f["column"], L0["area"]), []).append(f)
        for area, fs in (parts or {L0["area"]: []}).items():
            L = dict(L0, area=area, fields=fs, n_fields=len(fs), n_recorded=sum(f["recorded"] for f in fs),
                     writers=sorted(L0["writers"], key=lambda w: (w["kind"] != "listener", w["label"])))
            a = areas.setdefault(area, {"area": area, "desc": desc.get(area, OTHER_DESC), "listeners": []})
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
