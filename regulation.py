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

REGULATION_VERSION = 1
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
        })

    cistrons = []
    for c in range(n_cis):
        cistrons.append({
            "id": str(cis["id"][c]),
            "gene_id": str(cis["gene_id"][c]),
            "tus": Mr[c, :].nonzero()[1].tolist(),
            "is_mRNA": bool(cis["is_mRNA"][c]),
            "half_life_min": _half_life_min(cis["deg_rate"][c]),
            "mrna_pos": int(mrna_cis_pos[c]),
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
    complexes = {}
    membership: dict = {base_of(x): [[x, 1.0]] for x in mon_species}
    for sid in sorted(recipes):
        mons = {leaf: k for leaf, k in expand(sid).items() if leaf in mon_species}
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
        return row

    out = {"entity": eid, "monomer": None, "tus": [tu_row(u) for u in r["tus"]],
           "cistrons": [], "tf": None, "subunits": None, "has_run": series is not None}
    for c in r["cistrons"]:
        cc = reg["cistrons"][c]
        row = {"id": cc["id"], "gene_id": cc["gene_id"], "half_life_min": cc["half_life_min"],
               "is_mRNA": cc["is_mRNA"],
               "half_life_source": ((src.get("cistrons") or {}).get(cc["id"]) or {}).get("half_life")}
        if series is not None and cc["mrna_pos"] >= 0:
            row["run"] = series.mrna(cc["mrna_pos"], n_bins)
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
    if r["tf"] is not None:
        tf = reg["tfs"][r["tf"]]
        targets = sorted(tf["targets"], key=lambda x: -abs(np.log(max(x["fold_bound"], 1e-3))))
        out["tf"] = {
            "id": tf["id"], "bound_id": tf["bound_id"], "gene": tf["gene"], "type_label": tf["type_label"],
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
    ``init``         (per TU)  -- rnap_data.rna_init_event: initiations per tick
    ``mrna``    (per mRNA cistron) -- rna_counts.mRNA_cistron_counts
    ``atten``  (per attenuated TU) -- transcript_elongation_listener.counts_attenuated

    Protein totals and promoter-bound TFs come from the run's ledger instead
    (verified bulk counts), not from listeners: ``monomer_counts`` unpacks the
    DnaA-ATP hydrolysis reaction as if Pi and H+ were DnaA complexes, and
    ``n_actual_bound`` accumulates across ticks.
    """

    DIR = "expression"
    COLS = {
        "target_synth": ("listeners__rna_synth_prob__target_rna_synth_prob", np.float32),
        "init": ("listeners__rnap_data__rna_init_event", np.uint16),
        "mrna": ("listeners__rna_counts__mRNA_cistron_counts", np.uint32),
        "atten": ("listeners__transcript_elongation_listener__counts_attenuated", np.int64),
    }

    def __init__(self, run, reg: dict):
        self.run = run
        self.reg = reg
        d = run.dir / self.DIR
        if not (d / "done.json").exists():
            self._build(d, reg)
        self.row_time = np.load(d / "row_time.npy")
        self.a = {k: np.load(d / f"{k}.npy", mmap_mode="r") for k in self.COLS}
        self.valid = {k: np.load(d / f"{k}_valid.npy") for k in self.COLS}
        # rows inside the verified window, in tick order
        row_of = {float(t): k for k, t in enumerate(self.row_time)}
        self.rows = np.array([row_of.get(float(t), -1) for t in run.times])
        self.times = np.asarray(run.times, float)

    @staticmethod
    def available(run) -> bool:
        return (run.dir / ExpressionSeries.DIR / "done.json").exists() or bool(
            run.meta.get("parquet_dir") and Path(run.meta["parquet_dir"]).exists())

    def _build(self, d: Path, reg: dict):
        import pyarrow as pa
        import pyarrow.parquet as pq
        from v2ecoli.browser.run_view import _generation_files
        pdir = Path(self.run.meta["parquet_dir"])
        files = sorted(pdir.glob("**/history/**/*.pq"))
        files = _generation_files(files, self.run.meta)
        cols = ["global_time"] + [c for c, _ in self.COLS.values()]
        t = pa.concat_tables([pq.read_table(f, columns=cols) for f in files]).sort_by("global_time")
        want = {"target_synth": reg["n_tu"], "init": reg["n_tu"], "mrna": reg["n_mrna_cistron"],
                "atten": len(reg["attenuated"])}
        d.mkdir(parents=True, exist_ok=True)
        tmpdir = Path(tempfile.mkdtemp(dir=d, prefix=".build"))
        for k, (col, dt) in self.COLS.items():
            raw = t[col].to_numpy(zero_copy_only=False)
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
        for f in tmpdir.iterdir():
            os.chmod(f, 0o644)
            os.replace(f, d / f.name)
        tmpdir.rmdir()
        (d / "done.json").write_text(json.dumps({"rows": t.num_rows, "version": REGULATION_VERSION}))

    # -- per-entity series ------------------------------------------------------

    def _series(self, key, i):
        have = self.rows >= 0
        have[have] = self.valid[key][self.rows[have]]
        s = np.zeros(len(self.rows), dtype=np.float64)
        s[have] = self.a[key][i, self.rows[have]]
        return s, have

    def _bins(self, s, have, n_bins, how="mean"):
        if not have.any():
            return None
        edges = np.linspace(0, len(s), n_bins + 1).astype(int)
        vals = []
        for a, b in zip(edges[:-1], edges[1:]):
            seg = s[a:b][have[a:b]]
            vals.append(None if not seg.size else float(seg.mean() if how == "mean" else seg.sum()))
        t = self.times
        return {"t0": float(t[0]) if len(t) else 0.0, "t1": float(t[-1]) if len(t) else 0.0,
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
        if atten_pos is not None:
            a, _ = self._series("atten", atten_pos)
            out["attenuated_total"] = int(a[have].sum())
        return out

    def mrna(self, pos, n_bins):
        s, have = self._series("mrna", pos)
        return {"count": self._bins(s, have, n_bins), "first": float(s[have][0]) if have.any() else None,
                "last": float(s[have][-1]) if have.any() else None,
                "mean": float(s[have].mean()) if have.any() else None,
                "zero_frac": float((s[have] == 0).mean()) if have.any() else None}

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
        total = np.zeros(n)
        parts = []
        for sid, k in self.reg["membership"].get(mon, []):
            c = self.run.bulk_counts(sid)
            if c is not None and k:
                total += k * c
                parts.append({"where": sid, "kind": "free" if base_of(sid) == mon else "complex",
                              "n_per": k, "last": float(k * c[-1]) if n else 0.0,
                              "mean": float(k * c.mean()) if n else 0.0})
        for utype, k in (self.reg["machinery"].get(mon) or {}).items():
            c = self.run.unique_counts(utype)
            if c is not None:
                total += k * c
                parts.append({"where": utype, "kind": "machinery", "n_per": k,
                              "last": float(k * c[-1]) if n else 0.0, "mean": float(k * c.mean()) if n else 0.0})
        for j, k in self.reg["tf_parts"].get(mon, []):
            b = self.bound_per_tick(j)
            total += k * b
            parts.append({"where": self.reg["tfs"][j]["id"], "kind": "bound TF",
                          "n_per": k, "last": float(k * b[-1]) if n else 0.0, "mean": float(k * b.mean()) if n else 0.0})
        parts.sort(key=lambda x: -x["mean"])
        return total, parts

    def protein(self, mon, n_bins):
        s, parts = self.protein_total(mon)
        have = np.ones(len(s), bool)
        return {"count": self._bins(s, have, n_bins), "first": float(s[0]) if len(s) else None,
                "last": float(s[-1]) if len(s) else None, "mean": float(s.mean()) if len(s) else None,
                "parts": [p for p in parts if p["mean"] > 0][:8]}

    def tf_bound(self, j, n_bins):
        s = self.bound_per_tick(j)
        have = np.ones(len(s), bool)
        return {"count": self._bins(s, have, n_bins),
                "mean": float(s.mean()) if len(s) else None, "max": float(s.max()) if len(s) else None}
