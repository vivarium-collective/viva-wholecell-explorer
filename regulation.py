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

import json
import os
import tempfile
from pathlib import Path

import numpy as np

from v2ecoli.browser.name_index import base_of, file_sha256, load_sim_data

REGULATION_VERSION = 4
TF_TYPE_LABEL = {
    "0CS": "always active",
    "1CS": "active when bound to its ligand",
    "2CS": "active when phosphorylated (two-component system)",
}
# Only DnaaBoxBinding writes process_state/dnaa_hydrolysis/promoter_fraction
# (the input of the dnaA autoregulation factor in TranscriptInitiation). In a
# composite without it the factor is 1.
DNAA_AUTOREG_WRITER = "DnaaBoxBinding"


def _struct(x):
    return x.fullArray() if hasattr(x, "fullArray") else x


def build_regulation(sim_data) -> dict:
    tr = sim_data.process.transcription
    reg = sim_data.process.transcription_regulation
    tl = sim_data.process.translation
    rna = _struct(tr.rna_data)
    cis = _struct(tr.cistron_data)
    mon = _struct(tl.monomer_data)

    from v2ecoli.processes.transcript_initiation import DNAA_TU_IDX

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
            "dnaa_autoreg": u == DNAA_TU_IDX,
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
    te_rank = (np.argsort(np.argsort(te)) + 1) / len(te)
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
            "te_percentile": float(te_rank[m]),
        }

    tfs = []
    for j, tf in enumerate(tf_ids):
        bound = reg.active_to_bound.get(tf, tf)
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
            "type_label": TF_TYPE_LABEL.get(reg.tf_to_tf_type.get(tf), reg.tf_to_tf_type.get(tf)),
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

    # subunits held in active machinery (unique molecules), as counts_deriver
    mi, mg = sim_data.molecule_ids, sim_data.molecule_groups
    machinery_parts = {
        "active_RNAP": [(str(mi.full_RNAP), 1.0)],
        "active_ribosome": [(str(mi.s30_full_complex), 1.0), (str(mi.s50_full_complex), 1.0)],
        "active_replisome": [(str(x), 3.0) for x in mg.replisome_trimer_subunits]
                            + [(str(x), 1.0) for x in mg.replisome_monomer_subunits],
    }
    machinery: dict = {}
    for utype, parts in machinery_parts.items():
        for sid, n in parts:
            for leaf, k in expand(sid).items():
                if leaf in mon_species:
                    machinery.setdefault(base_of(leaf), {}).setdefault(utype, 0.0)
                    machinery[base_of(leaf)][utype] += n * k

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
        "tf_parts": tf_parts,
        "not_unpacked": not_unpacked,
        "tu_index": {base_of(t["id"]): k for k, t in enumerate(tus)},
        "cistron_index": {c["id"]: k for k, c in enumerate(cistrons)},
        "attenuated": list(attenuated),
        "dnaa_tu": int(DNAA_TU_IDX),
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


def load_or_build(cache_dir, index_dir="out/browser") -> dict:
    cache_dir = Path(cache_dir)
    from v2ecoli.browser import provenance
    key = (file_sha256(cache_dir / "simData.cPickle")[:16] + "_" +
           file_sha256(Path(__file__))[:6] + file_sha256(Path(provenance.__file__))[:6])
    path = Path(index_dir) / f"regulation_{key}_v{REGULATION_VERSION}.json"
    if path.exists():
        return json.loads(path.read_text())
    sd = load_sim_data(cache_dir / "simData.cPickle")
    reg = build_regulation(sd)
    reg["sources"] = provenance.build(sd, reg)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    with os.fdopen(fd, "w") as fh:
        json.dump(reg, fh)
    json.loads(Path(tmp).read_text())
    os.chmod(tmp, 0o644)
    os.replace(tmp, path)
    return reg


# --------------------------------------------------------------------------- #
# the expression chain for one entity
# --------------------------------------------------------------------------- #

def _resolve(reg: dict, eid: str, gene_symbol: str | None = None) -> dict:
    """Which monomer / cistrons / TUs / TF an entity id stands for."""
    out = {"monomer": None, "cistrons": [], "tus": [], "tf": None, "subunits": None}
    m = reg["monomers"].get(eid)
    if m:
        out["monomer"] = eid
        out["cistrons"] = [m["cistron"]]
    elif eid in reg["tu_index"]:
        u = reg["tu_index"][eid]
        out["tus"] = [u]
        out["cistrons"] = reg["tus"][u]["cistrons"]
    elif eid in reg["cistron_index"]:
        out["cistrons"] = [reg["cistron_index"][eid]]
    elif eid in reg["complexes"]:
        out["subunits"] = reg["complexes"][eid]
    if out["cistrons"] and not out["tus"]:
        out["tus"] = sorted({u for c in out["cistrons"] for u in reg["cistrons"][c]["tus"]})
    for tf in reg["tfs"]:
        if eid in (tf["id"], tf["bound_id"]) or (gene_symbol and tf["gene"] == gene_symbol
                                                 and (out["monomer"] or out["subunits"])):
            out["tf"] = tf["index"]
    return out


def expression_view(reg: dict, eid: str, gene_symbol=None, series=None, run=None,
                    autoreg_wired: bool = False, n_bins: int = 60) -> dict | None:
    r = _resolve(reg, eid, gene_symbol)
    if not (r["monomer"] or r["tus"] or r["tf"] is not None or r["subunits"]):
        return None
    tus = reg["tus"]

    src = reg.get("sources") or {}

    def tu_row(u):
        t = tus[u]
        tsrc = (src.get("tus") or {}).get(str(u), {})
        row = {
            "index": u, "id": t["id"], "genes": [reg["cistrons"][c]["gene_id"] for c in t["cistrons"]],
            "cistrons": [reg["cistrons"][c]["id"] for c in t["cistrons"]],
            "basal_prob": t["basal_prob"], "ppgpp_fold": t["ppgpp_fold"],
            "half_life_min": t["half_life_min"], "coordinate": t["coordinate"], "forward": t["forward"],
            "is_mRNA": t["is_mRNA"],
            "tfs": [dict(x, id=reg["tfs"][x["tf"]]["id"], gene=reg["tfs"][x["tf"]]["gene"],
                         source=(tsrc.get("tfs") or {}).get(reg["tfs"][x["tf"]]["id"]))
                    for x in sorted(t["tfs"], key=lambda x: -abs(np.log(max(x["fold_bound"], 1e-3))))],
            "ppgpp_source": tsrc.get("ppgpp"),
            "attenuated": t["attenuation_adj"] is not None,
            "dnaa_autoreg": t["dnaa_autoreg"],
            "dnaa_autoreg_active": t["dnaa_autoreg"] and autoreg_wired,
        }
        if series is not None:
            row["run"] = series.tu(u, t["attenuation_pos"], n_bins)
            if t["is_mRNA"]:
                rb = series.tu_ribosomes(u, n_bins)
                if rb is not None:
                    row["run"]["translation"] = rb
            b = series.tu_bound(u)
            if b is not None:
                row["run"]["tf_bound"] = {reg["tfs"][j]["id"]: v for j, v in b.items()}
        return row

    out = {"entity": eid, "monomer": None, "tus": [tu_row(u) for u in r["tus"]],
           "cistrons": [], "tf": None, "subunits": None, "has_run": series is not None}
    for c in r["cistrons"]:
        cc = reg["cistrons"][c]
        row = {"id": cc["id"], "gene_id": cc["gene_id"], "half_life_min": cc["half_life_min"],
               "is_mRNA": cc["is_mRNA"], "gene_run": series.gene(c) if series is not None else None,
               "units": [tus[u]["id"] for u in cc["tus"]],      # every unit the gene is on
               "half_life_source": ((src.get("cistrons") or {}).get(cc["id"]) or {}).get("half_life"),
               "expression_source": ((src.get("cistrons") or {}).get(cc["id"]) or {}).get("expression")}
        if series is not None and cc["mrna_pos"] >= 0:
            row["run"] = series.mrna(cc["mrna_pos"], n_bins)
        if series is not None and cc.get("is_rRNA"):
            rr = series.rrna("rrna_cis", cc.get("rrna_pos", -1))
            row["is_rRNA"] = True
            row["rrna_run"] = {"mean": rr["mean"]} if rr else None
        out["cistrons"].append(row)
    if r["monomer"]:
        m = reg["monomers"][r["monomer"]]
        out["monomer"] = {k: m[k] for k in ("id", "half_life_min", "length",
                                             "translation_efficiency", "te_percentile")}
        ms = (src.get("monomers") or {}).get(r["monomer"]) or {}
        out["monomer"]["half_life_source"] = ms.get("half_life")
        out["monomer"]["te_source"] = ms.get("te")
        if series is not None:
            out["monomer"]["run"] = series.protein(r["monomer"], n_bins)
            out["monomer"]["translation"] = series.translation(m["index"], n_bins)
    if not r["monomer"] and r["tus"] and len(r["cistrons"]) > 0:
        # a transcription unit's page: the protein each of its genes makes, so the flow ends somewhere
        made = {}
        for mid, m in reg["monomers"].items():
            made.setdefault(m["cistron"], []).append(mid)
        out["proteins"] = []
        for c in r["cistrons"]:
            for mid in made.get(c, []):
                m = reg["monomers"][mid]
                ms = (src.get("monomers") or {}).get(mid) or {}
                row = {k: m[k] for k in ("half_life_min", "translation_efficiency", "te_percentile")}
                row.update(id=mid, species=m["id"], cistron=reg["cistrons"][c]["id"], half_life_source=ms.get("half_life"),
                           te_source=ms.get("te"))
                if series is not None:
                    pr = series.protein(mid, n_bins)
                    row["run"] = {k: pr[k] for k in ("first", "last", "mean")} if pr else None
                out["proteins"].append(row)
    if r["tf"] is not None:
        tf = reg["tfs"][r["tf"]]
        targets = sorted(tf["targets"], key=lambda x: -abs(np.log(max(x["fold_bound"], 1e-3))))
        out["tf"] = {
            "index": tf["index"], "id": tf["id"], "bound_id": tf["bound_id"], "gene": tf["gene"], "type_label": tf["type_label"],
            "n_targets": len(targets),
            "activates": sum(1 for x in targets if x["fold_bound"] > 1),
            "represses": sum(1 for x in targets if x["fold_bound"] < 1),
            "targets": [{"tu": tus[x["tu"]]["id"], "fold_bound": x["fold_bound"],
                         "genes": [reg["cistrons"][c]["gene_id"] for c in tus[x["tu"]]["cistrons"]]}
                        for x in targets],
            "listed_unfitted": [{"tu": tus[u]["id"],
                                 "genes": [reg["cistrons"][c]["gene_id"] for c in tus[u]["cistrons"]]}
                                for u in tf["listed_unfitted"]],
        }
        if series is not None:
            out["tf"]["run"] = series.tf_bound(tf["index"], n_bins)
            b = series.tf_units_bound(tf["index"])
            if b is not None:
                out["tf"]["run"]["units_bound"] = {tus[u]["id"]: v for u, v in b.items()}
    if r["subunits"]:
        out["subunits"] = r["subunits"]
    return out


# --------------------------------------------------------------------------- #
# per-tick expression from a recorded run's listeners
# --------------------------------------------------------------------------- #

class ExpressionSeries:
    """Per-tick expression listeners for a run, one ``.npy`` per quantity,
    stored entity-major (so one gene's series is contiguous) and memory-mapped.

    ``target_synth`` (per TU)  -- rna_synth_prob.target_rna_synth_prob: the
                                  per-TU initiation probability after regulation
    ``actual_synth`` (per TU)  -- rna_synth_prob.actual_rna_synth_prob: the target
                                  after the overcrowding cap, what initiation samples
    ``init``         (per TU)  -- rnap_data.rna_init_event: initiations per tick
    ``mrna``    (per mRNA cistron) -- rna_counts.mRNA_cistron_counts
    ``atten``  (per attenuated TU) -- transcript_elongation_listener.counts_attenuated

    Protein totals and promoter-bound TFs come from the run's ledger instead
    (verified bulk counts), not from listeners: ``monomer_counts`` unpacks the
    DnaA-ATP hydrolysis reaction as if Pi and H+ were DnaA complexes, and
    ``n_actual_bound`` accumulated across ticks in runs recorded before #904 (its type added
    rather than replaced; since then it equals the ledger's bound counts on ~98% of TF-ticks).
    """

    DIR = "expression"
    COLS = {
        "target_synth": ("listeners__rna_synth_prob__target_rna_synth_prob", np.float32),
        "actual_synth": ("listeners__rna_synth_prob__actual_rna_synth_prob", np.float32),
        # what the target is made of (recorded by transcript initiation since #903): per unit,
        # summed over its promoter copies, the basal probability used and the probability after
        # TF effects, before normalisation; and the unit's promoter copies
        "basal_tu": ("listeners__rna_synth_prob__basal_per_TU", np.float32),
        "regulated_tu": ("listeners__rna_synth_prob__regulated_per_TU", np.float32),
        "copies": ("listeners__rna_synth_prob__promoter_copy_number", np.uint8),
        # whether crowding capped each unit that tick (transcript initiation)
        "overcrowded": ("listeners__rna_synth_prob__tu_is_overcrowded", np.uint8),
        # per gene (cistron): its share of synthesis, target and actual; expected initiations;
        # its copies on the chromosome (the rna_synth_prob listener step)
        "c_target": ("listeners__rna_synth_prob__target_rna_synth_prob_per_cistron", np.float32),
        "c_actual": ("listeners__rna_synth_prob__actual_rna_synth_prob_per_cistron", np.float32),
        # each gene's initiations that tick (rnap_data): a count. (expected_rna_init_per_cistron
        # is not used: the emitter stores it as uint16 (vEcoli's USE_UINT16, to save space), so a
        # gene's expected value below 1 a tick is recorded as 0.)
        "c_init": ("listeners__rnap_data__rna_init_event_per_cistron", np.uint16),
        "c_copies": ("listeners__rna_synth_prob__gene_copy_number", np.uint8),
        # each gene's RNA copies degraded that tick, summed over the units it is on, plus its
        # mature RNA (RNA degradation; an mRNA counts when its full-length transcript is removed)
        "c_degraded": ("listeners__rna_degradation_listener__count_RNA_degraded_per_cistron", np.uint16),
        # per TF (tf_binding): promoter copies it could bind, the chance each is bound, how many it bound
        "tf_avail": ("listeners__rna_synth_prob__n_available_promoters", np.uint16),
        "tf_p": ("listeners__rna_synth_prob__p_promoter_bound", np.float32),
        "tf_nbound": ("listeners__rna_synth_prob__n_promoter_bound", np.uint16),
        "init": ("listeners__rnap_data__rna_init_event", np.uint16),
        # transcripts cut short that tick: their RNA polymerase was removed by a replication fork
        # (chromosome_structure; per unit)
        "cut_short": ("listeners__rnap_data__incomplete_transcription_event", np.uint16),
        "mrna": ("listeners__rna_counts__mRNA_cistron_counts", np.uint32),
        "atten": ("listeners__transcript_elongation_listener__counts_attenuated", np.int64),
        # each mRNA transcription unit's transcripts (unique RNA molecules: an mRNA never becomes
        # a bulk count, so a TU's bulk id stays at zero); all = full-length + still being made
        "mrna_tu": ("listeners__rna_counts__mRNA_counts", np.uint32),
        "mrna_tu_full": ("listeners__rna_counts__full_mRNA_counts", np.uint32),
        "mrna_tu_partial": ("listeners__rna_counts__partial_mRNA_counts", np.uint32),
        # each mRNA gene's transcripts, full-length and still being made
        "c_full": ("listeners__rna_counts__full_mRNA_cistron_counts", np.uint32),
        "c_partial": ("listeners__rna_counts__partial_mRNA_cistron_counts", np.uint32),
        # rRNA still being made, per rRNA unit and gene: transcript elongation removes a finished
        # rRNA from the unique RNAs (it becomes a bulk count and matures), so every rRNA left is
        # unfinished
        "rrna_tu": ("listeners__rna_counts__partial_rRNA_counts", np.uint32),
        "rrna_cis": ("listeners__rna_counts__partial_rRNA_cistron_counts", np.uint32),
        # transcripts finished that tick, per unit (transcript elongation)
        "finished": ("listeners__transcript_elongation_listener__count_rna_synthesized", np.uint16),
        # RNA maturation, that tick: copies of each unprocessed unit processed, and of each mature
        # RNA made (rna_maturation_listener; in reg's unproc_pos and mature_pos order)
        "processed": ("listeners__rna_maturation_listener__unprocessed_rnas_consumed", np.uint16),
        "matured": ("listeners__rna_maturation_listener__mature_rnas_generated", np.uint16),
        # per protein (polypeptide initiation, in the model's monomer order): its share of each
        # tick's new ribosomes, target and after the crowding cap; whether crowding capped it;
        # its initiations
        "p_target": ("listeners__ribosome_data__target_prob_translation_per_transcript", np.float32),
        "p_actual": ("listeners__ribosome_data__actual_prob_translation_per_transcript", np.float32),
        "p_crowded": ("listeners__ribosome_data__mRNA_is_overcrowded", np.uint8),
        "p_init": ("listeners__ribosome_data__ribosome_init_event_per_monomer", np.uint16),
        # per protein (the translation deriver, after the tick): ribosomes making it, and those of
        # them on an mRNA still being transcribed
        "p_ribo": ("listeners__ribosome_data__n_ribosomes_per_transcript", np.uint16),
        "p_ribo_partial": ("listeners__ribosome_data__n_ribosomes_on_partial_mRNA_per_transcript", np.uint16),
    }
    OPTIONAL = {"mrna_tu", "mrna_tu_full", "actual_synth", "basal_tu", "regulated_tu", "copies", "overcrowded",
                "c_target", "c_actual", "c_init", "c_copies", "c_degraded", "tf_avail", "tf_p", "tf_nbound", "cut_short",
                "mrna_tu_partial", "c_full", "c_partial", "rrna_tu", "rrna_cis", "finished", "processed", "matured",
                "p_target", "p_actual", "p_crowded", "p_init", "p_ribo", "p_ribo_partial"}
    VERSION = 13                                  # what done.json records; older folders are re-extracted

    def __init__(self, run, reg: dict):
        self.run = run
        self.reg = reg
        d = run.dir / self.DIR
        try:
            built = json.loads((d / "done.json").read_text()).get("expression_version")
        except (OSError, ValueError):
            built = None
        if built != self.VERSION:
            self._build(d, reg)
        self.row_time = np.load(d / "row_time.npy")
        have = [k for k in self.COLS if (d / f"{k}.npy").exists()]
        self.a = {k: np.load(d / f"{k}.npy", mmap_mode="r") for k in have}
        self.valid = {k: np.load(d / f"{k}_valid.npy") for k in have}
        # rows inside the verified window, in tick order
        row_of = {float(t): k for k, t in enumerate(self.row_time)}
        self.rows = np.array([row_of.get(float(t), -1) for t in run.times])
        self.times = np.asarray(run.times, float)

    @staticmethod
    def available(run) -> bool:
        return (run.dir / ExpressionSeries.DIR / "done.json").exists() or bool(
            run.meta.get("parquet_dir") and Path(run.meta["parquet_dir"]).exists())

    def _build(self, d: Path, reg: dict):
        from v2ecoli.browser.run_view import history_table
        cols = ["global_time"] + [c for c, _ in self.COLS.values()]
        t = history_table(self.run, cols)
        want = {"target_synth": reg["n_tu"], "actual_synth": reg["n_tu"], "basal_tu": reg["n_tu"],
                "regulated_tu": reg["n_tu"], "copies": reg["n_tu"], "overcrowded": reg["n_tu"], "init": reg["n_tu"],
                "cut_short": reg["n_tu"],
                "c_target": reg["n_cistron"], "c_actual": reg["n_cistron"], "c_init": reg["n_cistron"],
                "c_copies": reg["n_cistron"], "c_degraded": reg["n_cistron"], "tf_avail": len(reg["tfs"]), "tf_p": len(reg["tfs"]),
                "tf_nbound": len(reg["tfs"]), "mrna": reg["n_mrna_cistron"],
                "atten": len(reg["attenuated"]), "mrna_tu": reg["n_mrna_tu"], "mrna_tu_full": reg["n_mrna_tu"],
                "mrna_tu_partial": reg["n_mrna_tu"], "c_full": reg["n_mrna_cistron"], "c_partial": reg["n_mrna_cistron"],
                "rrna_tu": reg["n_rrna_tu"], "rrna_cis": reg["n_rrna_cistron"], "finished": reg["n_tu"],
                "processed": reg["n_unprocessed"], "matured": reg["n_mature"],
                **{k: reg["n_monomer"] for k in ("p_target", "p_actual", "p_crowded", "p_init", "p_ribo",
                                                 "p_ribo_partial")}}
        d.mkdir(parents=True, exist_ok=True)
        tmpdir = Path(tempfile.mkdtemp(dir=d, prefix=".build"))
        for k, (col, dt) in self.COLS.items():
            if k in self.OPTIONAL and col not in t.column_names:
                continue
            raw = t[col].to_numpy(zero_copy_only=False)
            # an optional list empty on every row was not recorded (rna_synth_prob's lists in runs
            # made before #903, when the step waited for an off-by-default matrix): skip it as if
            # absent. One with values of the wrong length still fails below: that is a wrong order
            if k in self.OPTIONAL and not any(x is not None and len(x) for x in raw):
                continue
            n = want[k]
            arr = np.zeros((n, len(raw)), dtype=dt)
            valid = np.zeros(len(raw), dtype=bool)
            for row, x in enumerate(raw):
                if x is not None and len(x) == n:
                    arr[:, row] = np.asarray(x, dtype=dt)
                    valid[row] = True
            # a listener not yet written (the t=0 row) is missing, not zero;
            # most rows must have the right length or the ordering is wrong
            if valid.sum() < 0.9 * len(raw):
                raise ValueError(f"{col}: only {valid.sum()} of {len(raw)} rows have {n} values")
            np.save(tmpdir / f"{k}.npy", np.ascontiguousarray(arr))
            np.save(tmpdir / f"{k}_valid.npy", valid)
        np.save(tmpdir / "row_time.npy", t["global_time"].to_numpy().astype(np.float64))
        self._build_bound(tmpdir, reg)
        self._build_polysomes(tmpdir, reg, t["global_time"].to_numpy().astype(np.float64))
        for f in tmpdir.iterdir():
            os.chmod(f, 0o644)
            os.replace(f, d / f.name)
        tmpdir.rmdir()
        (d / "done.json").write_text(json.dumps({"rows": t.num_rows, "version": REGULATION_VERSION,
                                                 "expression_version": self.VERSION}))

    BOUND = ("listeners__rna_synth_prob__bound_TF_TUs", "listeners__rna_synth_prob__bound_TF_indexes",
             "listeners__rna_synth_prob__promoter_copy_number")

    def _build_bound(self, d: Path, reg: dict):
        """Per (unit, TF), over the verified ticks: on how many a TF was bound to at least one of the
        unit's promoter copies, and how many copies in all; per unit, its promoter copies in all.
        From the listener's bound_TF_TUs and bound_TF_indexes (recorded since #903; a coordinate
        alone does not say which unit) and promoter_copy_number, all written at the same point in
        the tick (the end, after chromosome structure). Nothing written for a run without them."""
        from v2ecoli.browser.run_view import history_table
        try:
            t = history_table(self.run, ["global_time", *self.BOUND])
        except Exception:                                   # noqa: BLE001 -- not recorded
            return
        if any(c not in t.column_names for c in self.BOUND):
            return
        n_tu, n_tf = reg["n_tu"], len(reg["tfs"])
        keep = {float(x) for x in self.run.times}
        ticks = np.zeros((n_tu, n_tf), np.int32)
        copies = np.zeros((n_tu, n_tf), np.int32)
        promoters = np.zeros(n_tu, np.int64)
        n = 0
        for gt, tus, tfs, pc in zip(*(t[c].to_pylist() for c in ("global_time", *self.BOUND))):
            if float(gt) not in keep or tus is None or tfs is None or not pc or len(pc) != n_tu:
                continue
            key = np.asarray(tus, np.int64) * n_tf + np.asarray(tfs, np.int64)
            k, c = np.unique(key, return_counts=True)
            ticks.flat[k] += 1
            copies.flat[k] += c.astype(np.int32)
            promoters += np.asarray(pc, np.int64)
            n += 1
        np.savez(d / "bound_pairs.npz", ticks=ticks, copies=copies, promoters=promoters, n=n)

    POLYSOME = ("listeners__ribosome_data__mRNA_TU_index", "listeners__ribosome_data__n_ribosomes_on_each_mRNA")
    POLYSOME_MAX = 200                                       # ribosomes on one transcript: the last bin is "this many or more"

    def _build_polysomes(self, d: Path, reg: dict, row_time):
        """Per unit, after each tick (the translation deriver): the ribosomes on its full-length
        transcripts that can still be translated (a cleaved one is marked not, until RNA
        degradation removes it), in the history's row order; and over the verified ticks, how many of its
        transcript-ticks carried each number of ribosomes. From ribosome_data's per-mRNA lists
        (each full-length mRNA's unit index into all units, and its ribosomes). Nothing written for
        a run without them."""
        from v2ecoli.browser.run_view import history_table
        try:
            t = history_table(self.run, ["global_time", *self.POLYSOME])
        except Exception:                                   # noqa: BLE001 -- not recorded
            return
        if any(c not in t.column_names for c in self.POLYSOME):
            return
        n_tu, B = reg["n_tu"], self.POLYSOME_MAX
        row_of = {float(x): k for k, x in enumerate(row_time)}
        keep = {float(x) for x in self.run.times}
        ribo = np.zeros((n_tu, len(row_time)), np.uint32)
        valid = np.zeros(len(row_time), bool)
        hist = np.zeros((n_tu, B + 1), np.int64)
        for gt, tus, nr in zip(*(t[c].to_pylist() for c in ("global_time", *self.POLYSOME))):
            k = row_of.get(float(gt))
            if k is None or tus is None or nr is None or len(tus) != len(nr):
                continue
            tus, nr = np.asarray(tus, np.int64), np.asarray(nr, np.int64)
            ribo[:, k] = np.bincount(tus, weights=nr, minlength=n_tu).astype(np.uint32)
            valid[k] = True
            if float(gt) in keep:
                np.add.at(hist, (tus, np.minimum(nr, B)), 1)
        np.save(d / "polysome_ribo.npy", ribo)
        np.save(d / "polysome_ribo_valid.npy", valid)
        np.save(d / "polysome_hist.npy", hist)

    def tu_ribosomes(self, u, n_bins):
        """An mRNA unit's translation in the run: the ribosomes on its full-length transcripts after
        each tick (bin means), their mean, the mean per full-length transcript, and how many of its
        transcript-ticks carried each number of ribosomes. None for a run without the lists."""
        d = self.run.dir / self.DIR
        if not (d / "polysome_hist.npy").exists():
            return None
        if not hasattr(self, "_poly"):
            self._poly = (np.load(d / "polysome_ribo.npy", mmap_mode="r"), np.load(d / "polysome_ribo_valid.npy"),
                          np.load(d / "polysome_hist.npy", mmap_mode="r"))
        ribo, valid, hist = self._poly
        have = self.rows >= 0
        have[have] = valid[self.rows[have]]
        s = np.zeros(len(self.rows))
        s[have] = ribo[u, self.rows[have]]
        h = np.asarray(hist[u], np.int64)
        n = int(h.sum())
        if not have.any():
            return None
        top = int(np.nonzero(h)[0].max()) if n else 0
        return {"ribosomes": self._bins(s, have, n_bins), "ribosomes_mean": float(s[have].mean()),
                "per_transcript_mean": float((h * np.arange(len(h))).sum() / n) if n else None,
                "transcript_ticks": n, "hist": h[:top + 1].tolist(),
                "hist_capped": bool(top == self.POLYSOME_MAX), "none_share": float(h[0] / n) if n else None}

    def bound_pairs(self):
        """(ticks, copies, promoters, n) from _build_bound, or None for a run without the lists."""
        f = self.run.dir / self.DIR / "bound_pairs.npz"
        if not hasattr(self, "_bp"):
            self._bp = None
            if f.exists():
                z = np.load(f)
                self._bp = (z["ticks"], z["copies"], z["promoters"], int(z["n"]))
        return self._bp

    def tu_bound(self, u):
        """{TF index: {"frac": share of ticks bound to any copy, "copies": mean copies bound,
        "of": mean promoter copies}} for TFs bound to unit u at some point."""
        bp = self.bound_pairs()
        if not bp or not bp[3]:
            return None
        ticks, copies, promoters, n = bp
        return {int(j): {"frac": ticks[u, j] / n, "copies": copies[u, j] / n, "of": promoters[u] / n}
                for j in np.nonzero(ticks[u])[0]}

    def tf_units_bound(self, j):
        """{unit index: {"frac", "copies", "of"}} for the units TF j was bound to."""
        bp = self.bound_pairs()
        if not bp or not bp[3]:
            return None
        ticks, copies, promoters, n = bp
        return {int(u): {"frac": ticks[u, j] / n, "copies": copies[u, j] / n, "of": promoters[u] / n}
                for u in np.nonzero(ticks[:, j])[0]}

    # -- per-entity series ------------------------------------------------------

    def _series(self, key, i):
        have = self.rows >= 0
        have[have] = self.valid[key][self.rows[have]]
        s = np.zeros(len(self.rows), dtype=np.float64)
        s[have] = self.a[key][i, self.rows[have]]
        return s, have

    def tu_ticks(self, u):
        """A unit's transcription each tick, as recorded: RNA polymerases that started on it, finished
        it and were knocked off it by a fork (rnap_data / transcript elongation listeners), at the
        run's own tick times. A tick a field was not recorded in is None, never 0."""
        p, have = self._series("init", u)
        out = {"time": self.times[have].tolist(), "started": p[have].astype(int).tolist()}
        for key, name in (("finished", "finished"), ("cut_short", "cut_short"), ("copies", "copies")):
            if key in self.a:
                x, hx = self._series(key, u)
                out[name] = [int(v) if h else None for v, h in zip(x[have], hx[have])]
        # ribosomes on its full-length transcripts after each tick (ribosome_data's per-mRNA lists)
        d = self.run.dir / self.DIR
        if (d / "polysome_ribo.npy").exists():
            ribo = np.load(d / "polysome_ribo.npy", mmap_mode="r")
            valid = np.load(d / "polysome_ribo_valid.npy")
            hr = self.rows >= 0
            hr[hr] = valid[self.rows[hr]]
            vals = np.zeros(len(self.rows))
            vals[hr] = ribo[u, self.rows[hr]]
            out["ribosomes"] = [float(v) if h else None for v, h in zip(vals[have], hr[have])]
        return out

    def made_so_far(self, u):
        """A unit's transcripts finished since the start of the run, after each tick (the running
        total of count_rna_synthesized), at the run's own tick times; None without the field."""
        if "finished" not in self.a:
            return None
        f, hf = self._series("finished", u)
        if not hf.any():
            return None
        return {"time": self.times.tolist(), "made": np.cumsum(np.where(hf, f, 0)).astype(int).tolist()}

    def _bins(self, s, have, n_bins, how="mean"):
        if not have.any():
            return None
        edges = np.linspace(0, len(s), n_bins + 1).astype(int)
        vals = []
        for a, b in zip(edges[:-1], edges[1:]):
            seg = s[a:b][have[a:b]]
            vals.append(None if not seg.size else float(seg.mean() if how == "mean" else seg.sum()))
        t = self.times
        end = min(len(s), len(t))                   # a series can end before the run (a shorter check)
        return {"t0": float(t[0]) if len(t) else 0.0, "t1": float(t[end - 1]) if end else 0.0,
                "values": vals, "how": how}

    def tu(self, u, atten_pos, n_bins):
        p, have = self._series("target_synth", u)
        k, _ = self._series("init", u)
        minutes = have.sum() / 60.0
        out = {
            "synth_prob": self._bins(p, have, n_bins),
            "synth_prob_mean": float(p[have].mean()) if have.any() else None,
            "initiations": self._bins(k, have, n_bins, "sum"),
            "initiations_total": int(k[have].sum()),
            "initiations_per_min": float(k[have].sum() / minutes) if minutes else None,
        }
        if "finished" in self.a:
            f, hf = self._series("finished", u)
            out["finished_total"] = int(f[have & hf].sum())
            out["finished"] = self._bins(f, have & hf, n_bins, "sum")
        pu = self.reg["tus"][u].get("unproc_pos", -1)
        if "processed" in self.a and pu >= 0:
            x, hx = self._series("processed", pu)
            out["processed_total"] = int(x[have & hx].sum())
        if "cut_short" in self.a:
            c, hc = self._series("cut_short", u)
            ok = have & hc
            out["cut_short_total"] = int(c[ok].sum())
            out["cut_short_ticks"] = int((c[ok] > 0).sum())
            out["cut_short"] = self._bins(c, ok, n_bins, "sum")
        if "copies" in self.a:                    # copies of the unit on the chromosome (rna_synth_prob)
            cp, hcp = self._series("copies", u)
            if hcp.any():
                out["copies"] = self._bins(cp, have & hcp, n_bins)
        if "actual_synth" in self.a:
            # the overcrowding cap: a promoter crowded with polymerases takes fewer, and the other
            # units are scaled up to make it up; "cut" counts ticks this unit lost over 1%
            q, _ = self._series("actual_synth", u)
            out["actual_prob"] = self._bins(q, have, n_bins)
            out["actual_prob_mean"] = float(q[have].mean()) if have.any() else None
            out["ticks"] = int(have.sum())
            if "overcrowded" in self.a:          # recorded by transcript initiation, each tick
                o, ho = self._series("overcrowded", u)
                out["cut_ticks"] = int((o[have & ho] > 0).sum())
                out["cut_from"] = "recorded"
            else:                                # a run from before the flag was recorded
                out["cut_ticks"] = int(((q < 0.99 * p) & (p > 0) & have).sum())
                out["cut_from"] = "actual below target"
        if "basal_tu" in self.a and "regulated_tu" in self.a:
            # the target, stage by stage, as recorded (run means): basal used (all copies), after
            # TF effects (all copies); the share is the target. Copies are context: recorded after
            # chromosome structure, they can lead initiation's by a tick, so nothing divides by them.
            b, hb = self._series("basal_tu", u)
            r, _ = self._series("regulated_tu", u)
            ok = have & hb
            out["breakdown"] = {"basal": float(b[ok].mean()) if ok.any() else None,
                                "regulated": float(r[ok].mean()) if ok.any() else None}
            if "copies" in self.a:
                c, hc = self._series("copies", u)
                if hc.any():
                    out["breakdown"]["copies"] = [int(c[hc].min()), int(c[hc].max())]
        if atten_pos is not None:
            a, _ = self._series("atten", atten_pos)
            out["attenuated_total"] = int(a[have].sum())
        return out

    def mrna(self, pos, n_bins):
        s, have = self._series("mrna", pos)
        return {"count": self._bins(s, have, n_bins), "first": float(s[have][0]) if have.any() else None,
                "last": float(s[have][-1]) if have.any() else None,
                "mean": float(s[have].mean()) if have.any() else None,
                "zero_frac": float((s[have] == 0).mean()) if have.any() else None,
                **{f"{k}_mean": float(self._series(c, pos)[0][have].mean())
                   for k, c in (("full", "c_full"), ("partial", "c_partial")) if c in self.a and have.any()}}

    def rrna(self, key, pos) -> "dict | None":
        """rRNA still being made after each tick, for one rRNA unit (key "rrna_tu") or gene
        ("rrna_cis"); None when the run did not record it."""
        if key not in self.a or pos < 0:
            return None
        s, have = self._series(key, pos)
        if not have.any():
            return None
        return {"time": self.times[have].tolist(), "count": s[have].astype(int).tolist(),
                "mean": float(s[have].mean())}

    def gene(self, c):
        """One gene's (cistron's) run: its share of synthesis (target and actual, summed over the
        units it is on) and its copies (rna_synth_prob), and its initiations (rnap_data); None for
        a run without them."""
        if "c_target" not in self.a:
            return None
        out = {}
        for key, name in (("c_target", "target"), ("c_actual", "actual"), ("c_init", "initiations")):
            if key in self.a:
                x, ok = self._series(key, c)
                if name == "initiations":
                    out["initiations"] = int(x[ok].sum()) if ok.any() else None
                    out["minutes"] = float(ok.sum()) / 60.0
                else:
                    out[name] = float(x[ok].mean()) if ok.any() else None
        mp = self.reg["cistrons"][c].get("mature_pos", -1)
        if "matured" in self.a and mp >= 0:
            x, ok = self._series("matured", mp)
            out["matured"] = int(x[ok].sum()) if ok.any() else None
            out["folded_into"] = self.reg["cistrons"][c].get("folded_into")
        if "c_degraded" in self.a:
            x, ok = self._series("c_degraded", c)
            out["degraded"] = int(x[ok].sum()) if ok.any() else None
        if "c_copies" in self.a:
            x, h = self._series("c_copies", c)
            if h.any():
                out["copies"] = [int(x[h].min()), int(x[h].max())]
        return out

    def tu_mrna(self, pos) -> "dict | None":
        """One mRNA transcription unit's transcripts after each tick: all of them and the
        full-length ones (the rest are still being made). None when the run did not record them."""
        if "mrna_tu" not in self.a:
            return None
        s, have = self._series("mrna_tu", pos)
        full = self._series("mrna_tu_full", pos)[0] if "mrna_tu_full" in self.a else None
        part = self._series("mrna_tu_partial", pos)[0] if "mrna_tu_partial" in self.a else None
        t = self.times[have]
        return {"time": t.tolist(), "count": s[have].astype(int).tolist(),
                "full": full[have].astype(int).tolist() if full is not None else None,
                "partial": part[have].astype(int).tolist() if part is not None else None}

    def bound_per_tick(self, j) -> np.ndarray:
        """Copies of TF j bound to promoters after each tick.

        Bound TFs are out of bulk; tf_unbinding returns every one of them at
        the start of the next tick, so the count bound after tick k is what
        tf_unbinding releases in tick k+1 (exact, including tick 0's initial
        state and promoters lost to replication after tf_binding ran). The
        last tick has no next one and uses minus tf_binding's change instead.
        """
        sid = self.reg["tfs"][j].get("species")
        n = len(self.run.times)
        if not sid or not n:
            return np.zeros(n)
        released = self.run.writer_delta(sid, "ecoli-tf-unbinding")
        bound = self.run.writer_delta(sid, "ecoli-tf-binding")
        if released is None or bound is None:
            return np.zeros(n)
        return np.append(released[1:], -bound[-1])

    def protein_total(self, mon: str):
        """Every copy of a protein after each tick, and where it is: free, in
        each complex, in active machinery, in promoter-bound TFs."""
        n = len(self.run.times)
        # unique molecules can be checked over fewer ticks than bulk ones (RunLedger): a total that
        # adds copies in active machinery covers only the ticks both were checked for
        if self.reg["machinery"].get(mon):
            n = min(n, getattr(self.run, "n_unique_ticks", n))
        total = np.zeros(n)
        parts = []
        for sid, k in self.reg["membership"].get(mon, []):
            c = self.run.bulk_counts(sid)
            if c is not None and k:
                c = c[:n]
                total += k * c
                parts.append({"where": sid, "kind": "free" if base_of(sid) == mon else "complex",
                              "n_per": k, "last": float(k * c[-1]) if n else 0.0,
                              "mean": float(k * c.mean()) if n else 0.0})
        for utype, k in (self.reg["machinery"].get(mon) or {}).items():
            c = self.run.unique_counts(utype)
            if c is not None:
                c = c[:n]
                total += k * c
                parts.append({"where": utype, "kind": "machinery", "n_per": k,
                              "last": float(k * c[-1]) if n else 0.0, "mean": float(k * c.mean()) if n else 0.0})
        for j, k in self.reg["tf_parts"].get(mon, []):
            b = self.bound_per_tick(j)[:n]
            total += k * b
            parts.append({"where": self.reg["tfs"][j]["id"], "kind": "bound TF",
                          "n_per": k, "last": float(k * b[-1]) if n else 0.0, "mean": float(k * b.mean()) if n else 0.0})
        parts.sort(key=lambda x: -x["mean"])
        return total, parts

    def translation(self, m, n_bins):
        """One protein's translation in the run (m: its index in the model's monomers): its share of
        each tick's new ribosomes, target and actual (run means); on how many ticks the crowding cap
        cut it; its initiations; the ribosomes making it, and those on unfinished mRNA (run means).
        None for a run without them."""
        if "p_init" not in self.a:
            return None
        k, have = self._series("p_init", m)
        out = {"ticks": int(have.sum())}
        if have.any():
            minutes = have.sum() / 60.0
            out.update(initiations_total=int(k[have].sum()), initiations_per_min=float(k[have].sum() / minutes),
                       initiations=self._bins(k, have, n_bins, "sum"))
        for key, name in (("p_target", "target"), ("p_actual", "actual")):
            if key in self.a:
                x, h = self._series(key, m)
                out[f"{name}_mean"] = float(x[h].mean()) if h.any() else None
        if "p_crowded" in self.a:
            x, h = self._series("p_crowded", m)
            out["crowded_ticks"] = int((x[h] > 0).sum())
            out["crowded_of"] = int(h.sum())
        for key, name in (("p_ribo", "ribosomes"), ("p_ribo_partial", "ribosomes_partial")):
            if key in self.a:
                x, h = self._series(key, m)
                out[f"{name}_mean"] = float(x[h].mean()) if h.any() else None
        return out

    def protein(self, mon, n_bins):
        s, parts = self.protein_total(mon)
        have = np.ones(len(s), bool)
        return {"count": self._bins(s, have, n_bins), "first": float(s[0]) if len(s) else None,
                "last": float(s[-1]) if len(s) else None, "mean": float(s.mean()) if len(s) else None,
                "parts": [p for p in parts if p["mean"] > 0][:8]}

    def tf_bound(self, j, n_bins):
        s = self.bound_per_tick(j)
        have = np.ones(len(s), bool)
        out = {"count": self._bins(s, have, n_bins),
               "mean": float(s.mean()) if len(s) else None, "max": float(s.max()) if len(s) else None}
        # tf_binding's own numbers each tick: promoter copies it could bind, the chance each is
        # bound, and how many it bound (no more than its free active copies)
        for key, name in (("tf_avail", "available"), ("tf_p", "p_bound"), ("tf_nbound", "promoters_bound")):
            if key in self.a:
                x, h = self._series(key, j)
                out[name] = float(x[h].mean()) if h.any() else None
        return out
