"""How much of a molecule the model makes: gene -> transcription -> mRNA -> protein.

Two halves:

* :func:`build_regulation` -- what the *model* says controls each gene's
  expression, read from ``sim_data``: the transcription units (TUs) a gene is
  on, the transcription factors (TFs) acting on each TU and by how much, the
  ppGpp response of each TU, tRNA attenuation, the DnaA autoregulation hook,
  and the downstream rates (mRNA and protein half-lives, translation
  efficiency). Saved as JSON keyed by (sim_data, code).
* :class:`ExpressionSeries` -- what happened in a recorded *run*: per-tick
  synthesis probability and initiations of each TU, mRNA count of each cistron,
  protein (monomer) count, and the number of each TF bound to promoters, from
  the run's parquet listeners.

How transcription initiation uses these (``TranscriptInitiation`` with ppGpp
regulation on, as in the baseline cell):

    b_u(t)   = norm[ (e_free,u (1 - f) + e_ppGpp,u f) (k_deg,u + mu) / n_u ]   (+ attenuation adj.)
    p_pr     = b_u + s(b_u) * sum_j (Delta_uj / b0_u) * bound_j,pr      s(b) = b^2 / (b + K)
    p        = normalize(max(p_pr, 0))   (then x (1 - s f_box) for the dnaA TU)

so a TF bound to a TU's promoter multiplies its probability by roughly
``1 + Delta_uj / b0_u`` -- the fold change reported here.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from viva_wholecell_explorer_builders._common import percentiles
from viva_wholecell_explorer_builders.v2ecoli.names import base_of
from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data

REGULATION_VERSION = 6
TF_TYPE_LABEL = {
    "0CS": "always active",
    "1CS": "active when bound to its ligand",
    "2CS": "active when phosphorylated (two-component system)",
}
TF_OFF_BY_LIGAND = "active when not bound to its ligand"
# Only DnaaBoxBinding writes process_state/dnaa_hydrolysis/promoter_fraction
# (the input of the dnaA autoregulation factor in TranscriptInitiation). In a
# composite without it the factor is 1.
DNAA_AUTOREG_WRITER = "DnaaBoxBinding"
# how a TU's autoregulation reads on its page: in v2ecoli the dnaA unit's initiation is scaled by
# the bound fraction of DnaA boxes, once a step writes it (the catalog's autoreg_wired)
DNAA_AUTOREG = {"label": "DnaA-box autoregulation",
                "active": "scales initiation by (1 − s·f), f = bound fraction of DnaA boxes",
                "idle": "wired into initiation, but nothing in this model writes its input, so the factor is 1"}


def _struct(x):
    return x.fullArray() if hasattr(x, "fullArray") else x


def build_regulation(sim_data) -> dict:
    tr = sim_data.process.transcription
    reg = sim_data.process.transcription_regulation
    tl = sim_data.process.translation
    rna = _struct(tr.rna_data)
    cis = _struct(tr.cistron_data)
    mon = _struct(tl.monomer_data)

    try:
        from v2ecoli.processes.transcript_initiation import DNAA_TU_IDX
    except ImportError:                 # a model without v2ecoli's DnaA promoter handling (vEcoli)
        DNAA_TU_IDX = None

    n_tu, n_cis = len(rna), len(cis)
    M = tr.cistron_tu_mapping_matrix.tocsc()          # cistron x TU
    Mr = tr.cistron_tu_mapping_matrix.tocsr()
    b0 = np.asarray(reg.basal_prob, float)
    exp_free, exp_ppgpp = np.asarray(tr.exp_free, float), np.asarray(tr.exp_ppgpp, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        ppgpp_fold = np.where(exp_free > 0, exp_ppgpp / exp_free, np.nan)

    # TF effects as the running process sees them (ppGpp-normalized delta)
    dI = np.asarray(reg.delta_prob["deltaI"])
    dJ = np.asarray(reg.delta_prob["deltaJ"])
    dV = np.asarray(reg.delta_prob["deltaV"], float)
    scale = b0[dI].copy()
    scale[scale == 0] = 1.0
    rel = dV / scale

    tf_ids = [str(t) for t in reg.tf_ids]
    tu_tfs = [[] for _ in range(n_tu)]
    for i, j, d, r in zip(dI.tolist(), dJ.tolist(), dV.tolist(), rel.tolist()):
        tu_tfs[i].append({"tf": j, "delta": d, "fold_bound": max(0.0, 1.0 + r)})

    # targets EcoCyc lists for a TF but the model fitted no effect for
    listed = {}
    for tf, targets in (getattr(sim_data.relation, "tf_id_to_target_RNAs", {}) or {}).items():
        listed[str(tf)] = {str(t) for t in targets}
    rna_index = {str(r): k for k, r in enumerate(rna["id"])}

    attenuated = {int(i): float(a) for i, a in zip(tr.attenuated_rna_indices,
                                                   tr.attenuation_basal_prob_adjustments)}
    mrna_cis_pos = np.full(n_cis, -1)
    mrna_cis_pos[np.flatnonzero(cis["is_mRNA"])] = np.arange(int(cis["is_mRNA"].sum()))
    mrna_tu_pos = np.full(n_tu, -1)
    mrna_tu_pos[np.flatnonzero(rna["is_mRNA"])] = np.arange(int(rna["is_mRNA"].sum()))
    # where a unit or gene sits in rna_counts' rRNA lists (the rRNA units and genes, in order)
    rrna_tu_pos = np.full(n_tu, -1)
    rrna_tu_pos[np.flatnonzero(rna["is_rRNA"])] = np.arange(int(rna["is_rRNA"].sum()))
    rrna_cis_pos = np.full(n_cis, -1)
    rrna_cis_pos[np.flatnonzero(cis["is_rRNA"])] = np.arange(int(cis["is_rRNA"].sum()))

    # where a unit sits in RNA maturation's unprocessed list (rna_maturation_listener's
    # unprocessed_rnas_consumed), and a gene in its mature list (mature_rnas_generated: a mature
    # RNA's id is its gene's with a compartment)
    unproc_pos = np.full(n_tu, -1)
    unproc_pos[np.flatnonzero(rna["is_unprocessed"])] = np.arange(int(rna["is_unprocessed"].sum()))
    cis_index = {str(c): k for k, c in enumerate(cis["id"])}
    mature_ids = [str(x) for x in tr.mature_rna_data["id"]]
    mature_pos = np.full(n_cis, -1)
    for k, m in enumerate(mature_ids):
        if m.rsplit("[", 1)[0] in cis_index:
            mature_pos[cis_index[m.rsplit("[", 1)[0]]] = k
    # maturation folds the variant rRNAs into the main 23S, 16S and 5S (rna_maturation)
    groups = sim_data.molecule_groups
    folded = {}
    for g in ("s50_23s_rRNA", "s30_16s_rRNA", "s50_5s_rRNA"):
        ids = [str(x).rsplit("[", 1)[0] for x in getattr(groups, g)]
        folded.update({v: ids[0] for v in ids[1:]})

    tus = []
    for u in range(n_tu):
        cistrons = M[:, u].nonzero()[0].tolist()
        tus.append({
            "id": str(rna["id"][u]),
            "cistrons": cistrons,
            "is_mRNA": bool(rna["is_mRNA"][u]),
            "is_rRNA": bool(rna["is_rRNA"][u]),
            "is_tRNA": bool(rna["is_tRNA"][u]),
            "coordinate": int(rna["replication_coordinate"][u]),
            "forward": bool(rna["is_forward"][u]),
            "length": int(rna["length"][u]),
            "half_life_min": _half_life_min(rna["deg_rate"][u]),
            "basal_prob": float(b0[u]),
            "ppgpp_fold": None if not np.isfinite(ppgpp_fold[u]) else float(ppgpp_fold[u]),
            "tfs": tu_tfs[u],
            "attenuation_adj": attenuated.get(u),
            "attenuation_pos": (list(attenuated).index(u) if u in attenuated else None),
            "autoreg": DNAA_AUTOREG if u == DNAA_TU_IDX else None,
            "mrna_pos": int(mrna_tu_pos[u]),
            "rrna_pos": int(rrna_tu_pos[u]),
            "unproc_pos": int(unproc_pos[u]),
        })

    cistrons = []
    for c in range(n_cis):
        cistrons.append({
            "id": str(cis["id"][c]),
            "gene_id": str(cis["gene_id"][c]),
            "tus": Mr[c, :].nonzero()[1].tolist(),
            "is_mRNA": bool(cis["is_mRNA"][c]),
            "is_rRNA": bool(cis["is_rRNA"][c]),
            "half_life_min": _half_life_min(cis["deg_rate"][c]),
            "mrna_pos": int(mrna_cis_pos[c]),
            "rrna_pos": int(rrna_cis_pos[c]),
            "mature_pos": int(mature_pos[c]),
            "folded_into": folded.get(str(cis["id"][c])),
        })

    te = np.asarray(tl.translation_efficiencies_by_monomer, float)
    c2m = np.asarray(sim_data.relation.cistron_to_monomer_mapping)
    monomers = {}
    for m in range(len(mon)):
        monomers[base_of(str(mon["id"][m]))] = {
            "index": m,
            "id": str(mon["id"][m]),
            "cistron": int(c2m[m]),
            "half_life_min": _half_life_min(mon["deg_rate"][m]),
            "length": int(mon["length"][m]),
            "translation_efficiency": float(te[m]),
            "te_percentile": None,              # rank_efficiencies, once it is known which were measured
        }

    tfs = []
    for j, tf in enumerate(tf_ids):
        bound = reg.active_to_bound.get(tf, tf)
        kind = reg.tf_to_tf_type.get(tf)
        # a one-component factor whose ligand-bound form is not its active one is switched off by its ligand (ArgP, CytR, PutA)
        label = TF_OFF_BY_LIGAND if kind == "1CS" and str(bound) != tf else TF_TYPE_LABEL.get(kind, kind)
        targets = [(i, d, r) for i, jj, d, r in zip(dI.tolist(), dJ.tolist(), dV.tolist(), rel.tolist())
                   if jj == j]
        fitted = {tus[i]["id"] for i, _, _ in targets}
        unfitted = sorted(t for t in listed.get(tf, set()) if t not in fitted and t in rna_index)
        tfs.append({
            "index": j,
            "id": tf,
            "bound_id": str(bound),
            "gene": reg.tf_to_gene_id.get(tf),
            "type": reg.tf_to_tf_type.get(tf),
            "type_label": label,
            "targets": [{"tu": i, "delta": d, "fold_bound": max(0.0, 1.0 + r)} for i, d, r in targets],
            "listed_unfitted": [rna_index[t] for t in unfitted],
        })

    # complexes -> protein subunits, from reactions that form ONE complex
    recipes, not_unpacked = _recipes(sim_data)
    memo: dict = {}

    def expand(sid, depth=0):
        if sid in memo:
            return memo[sid]
        if sid not in recipes or depth > 30:
            return {sid: 1.0}
        out: dict = {}
        for sub, n in recipes[sid].items():
            for leaf, k in expand(sub, depth + 1).items():
                out[leaf] = out.get(leaf, 0.0) + n * k
        memo[sid] = out
        return out

    mon_species = {str(x) for x in mon["id"]}
    # a subunit tagged with another compartment than its protein's (the shipped ParCa fixture's
    # two-component system has PHOR-MONOMER[i] and DCUS-MONOMER[i]; the proteins are [c]): that
    # protein, as the counts step reads it (sim_data._tcs_bulk_ids)
    by_base = {base_of(x): x for x in mon_species}
    complexes = {}
    membership: dict = {base_of(x): [[x, 1.0]] for x in mon_species}
    for sid in sorted(recipes):
        mons: dict = {}
        for leaf, k in expand(sid).items():
            m = leaf if leaf in mon_species else by_base.get(base_of(leaf))
            if m is not None:
                mons[m] = mons.get(m, 0.0) + k
        if mons:
            complexes[base_of(sid)] = [{"monomer": base_of(m), "n": k} for m, k in sorted(mons.items())]
            for m, k in mons.items():
                membership[base_of(m)].append([sid, k])

    # every species inside a complex, at any depth (its subunits, theirs, ...), with how many
    memo_all: dict = {}

    def expand_all(sid, depth=0):
        if sid in memo_all:
            return memo_all[sid]
        out: dict = {}
        if sid in recipes and depth <= 30:
            for sub, n in recipes[sid].items():
                out[sub] = out.get(sub, 0.0) + n
                for inner, k in expand_all(sub, depth + 1).items():
                    out[inner] = out.get(inner, 0.0) + n * k
        memo_all[sid] = out
        return out

    # where each complex's copies are, as membership is for a protein: its own species, and every larger complex
    # it is part of (with how many of it each holds)
    complex_membership: dict = {}
    for sid in sorted(recipes):
        if base_of(sid) in complexes:
            complex_membership.setdefault(base_of(sid), []).append([sid, 1.0])
    for big in sorted(recipes):
        for inner, k in expand_all(big).items():
            if inner in recipes and base_of(inner) in complexes:
                complex_membership.setdefault(base_of(inner), []).append([big, k])

    # subunits held in active machinery (unique molecules), as counts_deriver
    mi, mg = sim_data.molecule_ids, sim_data.molecule_groups
    machinery_parts = {
        "active_RNAP": [(str(mi.full_RNAP), 1.0)],
        "active_ribosome": [(str(mi.s30_full_complex), 1.0), (str(mi.s50_full_complex), 1.0)],
        "active_replisome": [(str(x), 3.0) for x in mg.replisome_trimer_subunits]
                            + [(str(x), 1.0) for x in mg.replisome_monomer_subunits],
    }
    machinery: dict = {}
    complex_machinery: dict = {}                          # the same for complexes: copies of each in active machinery
    for utype, parts in machinery_parts.items():
        for sid, n in parts:
            for leaf, k in expand(sid).items():
                if leaf in mon_species:
                    machinery.setdefault(base_of(leaf), {}).setdefault(utype, 0.0)
                    machinery[base_of(leaf)][utype] += n * k
            for inner, k in [(sid, 1.0), *expand_all(sid).items()]:
                if inner in recipes and base_of(inner) in complexes:
                    complex_machinery.setdefault(base_of(inner), {}).setdefault(utype, 0.0)
                    complex_machinery[base_of(inner)][utype] += n * k

    # transcription factors bound to promoters leave bulk; their subunits
    bulk_ids = [str(x) for x in sim_data.internal_state.bulk_molecules.bulk_data["id"]]
    by_base = {}
    for b in bulk_ids:
        by_base.setdefault(base_of(b), b)
    tf_parts: dict = {}
    for tf in tfs:
        sid = by_base.get(tf["id"])
        tf["species"] = sid
        if sid is None:
            continue
        for leaf, k in expand(sid).items():
            if leaf in mon_species:
                tf_parts.setdefault(base_of(leaf), []).append([tf["index"], k])

    # where each RNA gene's RNA is (not an mRNA: its RNA is the gene's product), as membership is for a protein: its own
    # species; a tRNA's charged form too (the transcription data pairs them in order); every complex holding it, at any
    # depth (a 16S rRNA in each 30S subunit, ...); and active machinery holding it (in each active ribosome)
    tx = sim_data.process.transcription
    charged_of = dict(zip((str(x) for x in getattr(tx, "uncharged_trna_names", [])),
                          (str(x) for x in getattr(tx, "charged_trna_names", []))))
    rna_membership: dict = {}
    rna_charged: dict = {}                                # a tRNA -> its charged form's species
    rna_species = {}
    for c in cistrons:
        if c["is_mRNA"]:
            continue
        sid = by_base.get(c["id"])
        if sid is None:
            continue
        rna_species[sid] = c["id"]
        rna_membership[c["id"]] = [[sid, 1.0]] + ([[charged_of[sid], 1.0]] if sid in charged_of else [])
        if sid in charged_of:
            rna_charged[c["id"]] = charged_of[sid]
    for big in sorted(recipes):
        for leaf, k in expand(big).items():
            if leaf in rna_species:
                rna_membership[rna_species[leaf]].append([big, k])
    rna_machinery: dict = {}
    for utype, parts in machinery_parts.items():
        for sid, n in parts:
            for leaf, k in expand(sid).items():
                if leaf in rna_species:
                    m = rna_machinery.setdefault(rna_species[leaf], {})
                    m[utype] = m.get(utype, 0.0) + n * k

    return {
        "version": REGULATION_VERSION,
        "n_tu": n_tu, "n_cistron": n_cis, "n_monomer": len(mon),
        "n_mrna_tu": int(rna["is_mRNA"].sum()), "n_mrna_cistron": int(cis["is_mRNA"].sum()),
        "n_rrna_tu": int(rna["is_rRNA"].sum()), "n_rrna_cistron": int(cis["is_rRNA"].sum()),
        "n_unprocessed": int(rna["is_unprocessed"].sum()), "n_mature": len(mature_ids),
        "tus": tus, "cistrons": cistrons, "monomers": monomers, "tfs": tfs,
        "complexes": complexes,
        "membership": membership,
        "machinery": machinery,
        "complex_membership": complex_membership,
        "complex_machinery": complex_machinery,
        "rna_membership": rna_membership,
        "rna_machinery": rna_machinery,
        "rna_charged": rna_charged,
        "tf_parts": tf_parts,
        "not_unpacked": not_unpacked,
        "tu_index": {base_of(t["id"]): k for k, t in enumerate(tus)},
        "cistron_index": {c["id"]: k for k, c in enumerate(cistrons)},
        "attenuated": list(attenuated),
        "dnaa_tu": int(DNAA_TU_IDX) if DNAA_TU_IDX is not None else None,
        "media": media_table(sim_data),
    }


def media_table(sim_data) -> dict:
    """Conditions, media recipes and exchange molecules, from sim_data.

    ``exchange_ids`` is the order of the ``external_exchange_fluxes`` listener:
    the SORTED external exchange molecules (Metabolism sorts them before
    building the FBA; see workflow.analyses._shims.external_exchange_molecule_ids).
    Concentrations are mM; ``None`` means unlimited (inf in the recipe)."""
    import math
    es = sim_data.external_state

    def mm(v):
        try:
            f = float(v.asNumber()) if hasattr(v, "asNumber") else float(v)
        except Exception:
            return None
        return None if math.isinf(f) else f

    conds = {}
    for name, c in (getattr(sim_data, "conditions", {}) or {}).items():
        if "__" in name:
            continue                         # per-TF active/inactive fitting conditions
        dt = (getattr(sim_data, "condition_to_doubling_time", {}) or {}).get(name)
        conds[name] = {"nutrients": c.get("nutrients"), "perturbations": c.get("perturbations") or {},
                       "doubling_min": float(dt.asNumber()) if hasattr(dt, "asNumber") else None}
    tfc = {}
    for tf, c in (getattr(sim_data, "tf_to_active_inactive_conditions", {}) or {}).items():
        tfc[str(tf)] = {"active": c.get("active nutrients"), "inactive": c.get("inactive nutrients"),
                        "active_perturbations": c.get("active genotype perturbations") or {},
                        "inactive_perturbations": c.get("inactive genotype perturbations") or {}}
    media = {mid: {str(k): mm(v) for k, v in recipe.items()} for mid, recipe in es.saved_media.items()}
    return {"condition": getattr(sim_data, "condition", None), "conditions": conds, "tf_conditions": tfc,
            "media": media, "exchange_ids": sorted(str(m) for m in es.all_external_exchange_molecules),
            "secretion_ids": sorted(str(m) for m in getattr(es, "secretion_exchange_molecules", []))}


def _recipes(sim_data):
    """species -> {subunit species: n} for every reaction that forms exactly one
    product (complexation, equilibrium binding, two-component phosphorylation).

    Equilibrium reactions with more than one product are not complex formation
    -- in this model DNAA-INTRINSIC-HYDROLYSIS-RXN (DnaA-ATP + H2O -> DnaA-ADP +
    Pi + H+) -- and unpacking their "products" would count every Pi and proton
    as a DnaA. They are skipped and reported.
    """
    recipes: dict = {}
    not_unpacked = []
    for proc in (sim_data.process.complexation, sim_data.process.equilibrium):
        S = proc.stoich_matrix()
        S = S.toarray() if hasattr(S, "toarray") else np.asarray(S)
        names = [str(x) for x in proc.molecule_names]
        rxns = [str(x) for x in (getattr(proc, "rxn_ids", None) or getattr(proc, "ids_reactions", []))]
        for j in range(S.shape[1]):
            col = S[:, j]
            prod = np.flatnonzero(col > 0)
            if len(prod) != 1:
                not_unpacked.append({
                    "reaction": rxns[j] if j < len(rxns) else str(j),
                    "stoich": {names[i]: float(col[i]) for i in np.flatnonzero(col)}})
                continue
            p = names[prod[0]]
            recipes.setdefault(p, {k: v for k, v in
                                   ((names[i], float(-col[i] / col[prod[0]])) for i in np.flatnonzero(col < 0))})
    for cplx, parts in (sim_data.process.two_component_system.complex_to_monomer or {}).items():
        recipes.setdefault(str(cplx), {str(k): float(v) for k, v in parts.items()})
    return recipes, not_unpacked


def _half_life_min(k):
    try:
        k = float(getattr(k, "asNumber", lambda *_: k)())
    except Exception:
        k = float(k)
    return float(np.log(2) / k / 60.0) if k > 0 else None


def build(cache_dir, repo_root=None, ref="main") -> dict:
    """The regulation table and, under ``sources``, where each value comes from (provenance)."""
    from viva_wholecell_explorer_builders.v2ecoli import provenance
    sd = load_sim_data(Path(cache_dir) / "simData.cPickle")
    reg = build_regulation(sd)
    try:
        reg["sources"] = provenance.build(sd, reg)
    except ImportError:                 # a model without v2ecoli's ParCa provenance (vEcoli): values, no sources
        reg["sources"] = {}
    rank_efficiencies(reg)
    return reg


def rank_efficiencies(reg: dict) -> None:
    """Each protein's ``te_percentile`` among the proteins whose translation efficiency was measured, and how many
    those are (``te_ranked``). None for a protein the model gave the average, and for all of them where the model does
    not say which were measured (no ``sources``)."""
    src = reg["sources"].get("monomers") or {}
    measured = [i for i in reg["monomers"] if ((src.get(i) or {}).get("te") or {}).get("kind") == "measured"]
    pct = percentiles({i: m["translation_efficiency"] for i, m in reg["monomers"].items()}, measured)
    for i, m in reg["monomers"].items():
        m["te_percentile"] = pct.get(i)
    reg["te_ranked"] = len(pct)
