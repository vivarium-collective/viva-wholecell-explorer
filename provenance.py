"""Where a model number comes from: the input file, the row, the raw value,
and what ParCa did to it.

Files are resolved exactly as ParCa resolves them (``SourceBundle``: the
pinned ``ecoli-sources`` package with v2ecoli's ``flat_overrides`` on top), and
each value follows ParCa's own selection rules (cited per function). Every
record carries the value the model actually uses, so a mismatch between the
file and the model is shown rather than hidden: ``consistent`` is False when
the file + documented adjustments do not reproduce the model value.

Links point at the exact file version: ``ecoli-sources`` at the installed
commit, v2ecoli overrides at ``main``.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

V2ECOLI_BLOB = "https://github.com/vivarium-collective/v2ecoli/blob/main/{path}#L{line}"
SOURCES_BLOB = "https://github.com/vivarium-collective/ecoli-sources/blob/{commit}/{path}#L{line}"
_REPO_ROOT = Path(__file__).resolve().parents[2]


# --------------------------------------------------------------------------- #
# reading the files ParCa reads
# --------------------------------------------------------------------------- #

class Sources:
    def __init__(self):
        from v2ecoli.processes.parca.reconstruction.ecoli.sources import SourceBundle
        self.bundle = SourceBundle()
        self._tables: dict = {}
        self.commit = _sources_commit()

    def path(self, key) -> Path:
        return Path(self.bundle.path(key))

    def table(self, key) -> list[dict]:
        """Rows of one file, each with its 1-based physical line number."""
        if key not in self._tables:
            rows = []
            with open(self.path(key), newline="") as fh:
                header = None
                for lineno, line in enumerate(fh, 1):
                    if line.startswith("#") or not line.strip():
                        continue
                    cells = next(csv.reader([line.rstrip("\n")], delimiter="\t", quotechar="\x00"))
                    cells = [_cell(c) for c in cells]
                    if header is None:
                        header = cells
                        continue
                    row = dict(zip(header, cells))
                    row["_line"] = lineno
                    rows.append(row)
            self._tables[key] = rows
        return self._tables[key]

    def ref(self, key, line=None) -> dict:
        p = self.path(key).resolve()
        name = p.name if "__" not in key else key.replace("__", "/") + p.suffix
        parts = p.as_posix().split("/site-packages/ecoli_sources/", 1)
        if len(parts) == 2:
            rel = "ecoli_sources/" + parts[1]
            url = SOURCES_BLOB.format(commit=self.commit, path=rel, line=line or 1) if self.commit else None
            where = f"ecoli-sources@{self.commit[:7]}" if self.commit else "ecoli-sources"
        else:
            try:
                rel = p.relative_to(_REPO_ROOT).as_posix()
                url = V2ECOLI_BLOB.format(path=rel, line=line or 1)
            except ValueError:
                url = None
            where = "v2ecoli override"
        if line is None and url:
            url = url.rsplit("#", 1)[0]
        return {"file": name, "line": line, "url": url, "where": where}


def _cell(c: str):
    c = c.strip()
    if c == "":
        return ""
    try:
        return json.loads(c)
    except ValueError:
        return c


def _sources_commit() -> str | None:
    try:
        import importlib.metadata as md
        d = json.loads(md.distribution("ecoli-sources").read_text("direct_url.json") or "{}")
        return (d.get("vcs_info") or {}).get("commit_id")
    except Exception:
        return None


def _is_float(x):
    # ParCa's reader yields int for "2" and float for "2.0"; it keeps only floats
    return isinstance(x, float)


def _close(a, b, rel=1e-6):
    if a is None or b is None:
        return False
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-300)


# --------------------------------------------------------------------------- #
# per-value provenance
# --------------------------------------------------------------------------- #

def protein_half_life(src: Sources, monomer: str, full_id: str, model_min: float | None) -> dict:
    """translation.py ``_build_monomer_data``: modified > measured >
    pulsed-SILAC > N-end rule; then step 2 multiplies the degradation rate by
    ``protein_deg_rates_adjustments`` (so the half-life is divided by it)."""
    out = {"what": "protein half-life", "model": model_min, "unit": "min"}
    adj = _adjustment(src, "adjustments__protein_deg_rates_adjustments", full_id)
    if adj and not adj["applied"]:
        out["adjustment"], adj = adj, None
    for key, col, label in (("protein_half_lives_modified", "half life (units.min)", "set by hand"),
                            ("protein_half_lives_measured", "half life (units.min)", "measured"),
                            ("protein_half_lives_pulsed_silac", "half_life (units.min)", "measured (pulsed SILAC)")):
        row = next((r for r in src.table(key) if r.get("id") == monomer), None)
        if row is not None:
            raw = float(row[col])
            out.update(kind=label, raw=raw, source=src.ref(key, row["_line"]),
                       note=row.get("_comments") or None)
            break
    else:
        # N-end rule: the half-life is set by the N-terminal residue. Find the
        # residue row that, with any adjustment, reproduces the model value.
        k = adj["value"] if adj else 1.0
        rows = src.table("protein_half_lives_n_end_rule")
        row = next((r for r in rows if model_min is not None
                    and _close(float(r["half life (units.min)"]) / k, model_min)), None)
        out.update(kind="default (N-end rule)",
                   raw=float(row["half life (units.min)"]) if row else None,
                   source=src.ref("protein_half_lives_n_end_rule", row["_line"] if row else None),
                   note=(f"no measured half-life; N-terminal residue {row['aa_code']}"
                         if row else "no measured half-life; set from the N-terminal residue"))
    expected = out.get("raw")
    if adj and expected is not None:
        expected = expected / adj["value"]
        out["adjustment"] = adj
    out["consistent"] = _close(expected, model_min)
    return out


def mrna_half_life(src: Sources, gene_id: str, cistron_id: str, model_min: float | None,
                   average_min: float | None) -> dict:
    """transcription.py ``_build_cistron_data``: rna_half_lives.tsv by gene id
    (if > 0), else the mean reported mRNA half-life; then step 2 multiplies the
    degradation rate by ``rna_deg_rates_adjustments``."""
    out = {"what": "mRNA half-life", "model": model_min, "unit": "min"}
    row = next((r for r in src.table("rna_half_lives") if r.get("id") == gene_id), None)
    if row is not None and float(row["half_life (units.min)"]) > 0:
        out.update(kind="measured", raw=float(row["half_life (units.min)"]),
                   source=src.ref("rna_half_lives", row["_line"]))
    else:
        out.update(kind="default (mean of measured mRNAs)", raw=average_min,
                   source=src.ref("rna_half_lives"),
                   note="not in rna_half_lives.tsv; ParCa uses the mean reported mRNA half-life")
    adj = _adjustment(src, "adjustments__rna_deg_rates_adjustments", cistron_id)
    if adj and not adj["applied"]:
        out["adjustment"], adj = adj, None
    expected = out["raw"]
    if adj and expected is not None:
        expected = expected / adj["value"]
        out["adjustment"] = adj
    out["consistent"] = _close(expected, model_min, rel=1e-4)
    return out


def translation_efficiency(src: Sources, gene_id: str, monomer: str, full_id: str, model_te: float,
                           mean_te: float | None) -> dict:
    """translation.py ``_build_translation_efficiency`` (NA -> mean of the
    file), then step 2: multiply by ``translation_efficiencies_adjustments``
    and average within each ``balanced_translation_efficiencies`` group."""
    out = {"what": "translation efficiency", "model": model_te, "unit": ""}
    # dict comprehension in ParCa: the last row for a gene wins; only floats count
    row = None
    for r in src.table("translation_efficiency"):
        if r.get("geneId") == gene_id and _is_float(r.get("translationEfficiency")):
            row = r
    any_row = next((r for r in src.table("translation_efficiency") if r.get("geneId") == gene_id), None)
    if row is not None:
        out.update(kind="measured", raw=float(row["translationEfficiency"]),
                   source=src.ref("translation_efficiency", row["_line"]))
    elif any_row is not None and isinstance(any_row.get("translationEfficiency"), int):
        out.update(kind="default (mean of measured)", raw=mean_te,
                   source=src.ref("translation_efficiency", any_row["_line"]),
                   note=(f"the file gives {any_row['translationEfficiency']}, a whole number; ParCa only "
                         "accepts decimal values here, so it used the mean instead"))
    else:
        out.update(kind="default (mean of measured)", raw=mean_te,
                   source=src.ref("translation_efficiency", any_row["_line"] if any_row else None),
                   note="no value in translation_efficiency.tsv; ParCa uses the mean")
    expected = out["raw"]
    adj = _adjustment(src, "adjustments__translation_efficiencies_adjustments", full_id)
    if adj and not adj["applied"]:
        out["adjustment"], adj = adj, None
    if adj and expected is not None:
        expected *= adj["value"]
        out["adjustment"] = adj
    for g in src.table("adjustments__balanced_translation_efficiencies"):
        if monomer in (g.get("proteins") or []):
            out["balanced"] = {"n": len(g["proteins"]), "note": g.get("_comments"),
                               "source": src.ref("adjustments__balanced_translation_efficiencies", g["_line"])}
            expected = None              # averaged over the group: not reproducible from one row
    out["consistent"] = None if expected is None else _close(expected, model_te, rel=1e-4)
    return out


def tf_fold(src: Sources, tf_symbol: str, target_symbols: list[str], fitted: float,
            used: dict | None = None) -> dict:
    """simulation_data.py: fold_changes.tsv then fold_changes_nca.tsv (a later
    row replaces an earlier one), skipping Regulation_direct > 2 and positive
    autoregulation; ``fold_changes_removed`` drops pairs. ParCa then fits the
    TU-level effect (``delta_prob``) -- ``fitted`` -- to reproduce these."""
    measured = []
    for sym in target_symbols:
        hit = None
        for key in ("fold_changes", "fold_changes_nca"):
            for r in src.table(key):
                if r.get("TF") != tf_symbol or r.get("Target") != sym:
                    continue
                rd = r.get("Regulation_direct")
                if rd not in ("", None) and isinstance(rd, (int, float)) and rd > 2:
                    continue
                fc = r.get("log2 FC mean")
                if not isinstance(fc, (int, float)) or (tf_symbol == sym and fc > 0):
                    continue
                hit = {"target": sym, "log2fc": float(fc), "fold": float(2 ** fc),
                       "std": r.get("log2 FC std") if isinstance(r.get("log2 FC std"), (int, float)) else None,
                       "source": src.ref(key, r["_line"])}
        if hit and any(r.get("TF") == tf_symbol and r.get("Target") == sym
                       for r in src.table("fold_changes_removed")):
            hit = None                 # dropped by REMOVED_DATA before ParCa sees it
        if hit:
            if used is not None and sym in used:
                hit["used_by_parca"] = _close(hit["fold"], used[sym], rel=1e-6)
            measured.append(hit)
    removed = [{"target": r["Target"], "note": r.get("_comments"), "source": src.ref("fold_changes_removed", r["_line"])}
               for r in src.table("fold_changes_removed")
               if r.get("TF") == tf_symbol and r.get("Target") in target_symbols]
    return {"what": "TF effect", "model": fitted, "kind": "fitted by ParCa", "measured": measured,
            "removed": removed}


def ppgpp(src: Sources, symbols: list[str], model_fold: float | None, used: dict) -> dict:
    """transcription.py ``_build_ppgpp_regulation``: direction from
    ppgpp_regulation.tsv (ppGpp + DksA-ppGpp), log2 fold change from
    ppgpp_fc.tsv '1+2+ 5 min' when its category is A-D and agrees in sign,
    else a default. ``used`` is the log2 change ParCa stored per gene."""
    genes = []
    for sym in symbols:
        reg = [r for r in src.table("ppgpp_regulation") if sym in (r.get("Gene"), r.get("Curated Gene"))]
        fc = next((r for r in src.table("ppgpp_fc") if r.get("Gene") == sym), None)
        if not reg and sym not in used:
            continue
        g = {"gene": sym, "regulation": [src.ref("ppgpp_regulation", r["_line"]) for r in reg],
             "direction": int(sum((r.get("ppGpp") or 0) + (r.get("DksA-ppGpp") or 0) for r in reg
                                  if isinstance(r.get("ppGpp") or 0, (int, float))
                                  and isinstance(r.get("DksA-ppGpp") or 0, (int, float))))}
        if fc is not None:
            g["data"] = {"log2fc": fc.get("1+2+ 5 min"), "category": fc.get("1+2+ 5 min Category"),
                         "source": src.ref("ppgpp_fc", fc["_line"])}
        if sym in used:
            g["used_log2fc"] = float(used[sym])
            d = g.get("data") or {}
            g["used_data"] = (isinstance(d.get("log2fc"), (int, float))
                              and _close(float(d["log2fc"]), float(used[sym]), rel=1e-6))
        genes.append(g)
    return {"what": "ppGpp response", "model": model_fold, "kind": "fitted by ParCa", "genes": genes,
            "source": src.ref("ppgpp_regulation")}


def _minutes(q):
    if q is None:
        return None
    s = str(q)
    try:
        v = float(q.asNumber()) if hasattr(q, "asNumber") else float(q)
    except Exception:
        return None
    return v if "[min]" in s else v / 60.0 if "[s]" in s else v


def _adjustment(src, key, name):
    """The adjustment row ParCa applies: matched on the exact model id
    (``np.where(ids == name)``). A row for the same molecule in another
    compartment is returned with ``applied: False`` -- ParCa skips it."""
    near = None
    for r in src.table(key):
        if r.get("name") == name:
            return {"value": float(r["value"]), "note": r.get("_comments") or None,
                    "source": src.ref(key, r["_line"]), "applied": True}
        if str(r.get("name", "")).rsplit("[", 1)[0] == name.rsplit("[", 1)[0]:
            near = {"value": float(r["value"]), "note": r.get("_comments") or None, "listed_as": r["name"],
                    "source": src.ref(key, r["_line"]), "applied": False}
    return near


# --------------------------------------------------------------------------- #
# reaction kinetics
# --------------------------------------------------------------------------- #

def kinetics(src: Sources, sim_data) -> dict:
    """metabolism_kinetics.tsv rows (kcat, Km, Ki, PubMed) per model reaction,
    whether FBA uses the reaction as a kinetic target, its temperature-adjusted
    kcat range there, and whether it is disabled."""
    m = sim_data.process.metabolism
    model_rxns = set(map(str, getattr(m, "reaction_stoich", {}) or {}))
    used = [str(x) for x in getattr(m, "kinetic_constraint_reactions", [])]
    kcats = np.asarray(getattr(m, "_kcats", np.zeros((0, 3))), float)
    disabled = {str(r.get("disabled reaction")): r["_line"] for r in src.table("disabled_kinetic_reactions")}

    def base(rid):
        rid = rid[: -len(" (reverse)")] if rid.endswith(" (reverse)") else rid
        return rid

    by_file_id: dict = {}
    for r in src.table("metabolism_kinetics"):
        by_file_id.setdefault(str(r.get("reactionID")), []).append(r)
    out: dict = {}
    def file_id_of(rid):
        """Longest file reactionID that the model id extends: model ids add a
        substrate/product suffix ('-A/B//C.67.'), a compartment ('[CCO-…]')
        or an enzyme ('__ENZ') to the EcoCyc reaction id."""
        b = base(rid)
        if b in by_file_id:
            return b
        for i in range(len(b) - 1, 0, -1):
            if b[i] in "-[_" and b[:i] in by_file_id:
                return b[:i]
        return None

    for rid in sorted(model_rxns | set(used)):
        fid = file_id_of(rid)
        rows = by_file_id.get(fid, []) if fid else []
        j = used.index(rid) if rid in used else None
        if not rows and j is None and rid not in disabled:
            continue
        # the model reaction's enzyme: an '__ENZ' suffix, else its catalysts
        enz = {rid.rsplit("__", 1)[1]} if "__" in base(rid) else {
            str(c).rsplit("[", 1)[0] for c in (getattr(m, "reaction_catalysts", {}) or {}).get(rid, [])}
        rows = sorted(rows, key=lambda r: 0 if str(r.get("enzymeID")) in enz else 1)
        out[rid] = {
            "enzymes": sorted(enz),
            "rows": [{
                "enzyme": r.get("enzymeID"), "substrates": r.get("substrateIDs") or [],
                "same_enzyme": str(r.get("enzymeID")) in enz,
                "temp_c": r.get("Temp") if isinstance(r.get("Temp"), (int, float)) else None,
                "kcat": r.get("kcat (1/units.s)") or [], "km": r.get("kM (units.umol/units.L)") or [],
                "ki": r.get("kI (units.umol/units.L)") or [],
                "custom": bool(r.get("customRateEquation")),
                "pubmed": str(r.get("Pubmed ID") or "") or None,
                "source": src.ref("metabolism_kinetics", r["_line"]),
            } for r in rows][:6],
            "n_rows": len(rows),
            "file_id": fid,
            "used_in_fba": j is not None,
            "kcat_range": kcats[j].tolist() if j is not None and j < len(kcats) else None,
            "disabled": src.ref("disabled_kinetic_reactions", disabled[rid]) if rid in disabled else None,
        }
    return out


# --------------------------------------------------------------------------- #
# everything for the regulation table
# --------------------------------------------------------------------------- #

def build(sim_data, reg: dict) -> dict:
    src = Sources()
    sym_of = {str(g["id"]): g.get("symbol") for g in src.table("genes")}
    tr = sim_data.process.transcription
    avg = getattr(tr, "average_mRNA_cistron_half_life", None)
    avg_min = _minutes(avg)
    # ParCa's default: nanmean over monomers of the efficiencies it found
    te_by_gene = {}
    for r in src.table("translation_efficiency"):
        if _is_float(r.get("translationEfficiency")):
            te_by_gene[r["geneId"]] = float(r["translationEfficiency"])
    found = [te_by_gene[reg["cistrons"][m["cistron"]]["gene_id"]] for m in reg["monomers"].values()
             if reg["cistrons"][m["cistron"]]["gene_id"] in te_by_gene]
    mean_te = float(np.mean(found)) if found else None

    monomers = {}
    for mon, m in reg["monomers"].items():
        c = reg["cistrons"][m["cistron"]]
        monomers[mon] = {
            "half_life": protein_half_life(src, mon, m["id"], m["half_life_min"]),
            "te": translation_efficiency(src, c["gene_id"], mon, m["id"], m["translation_efficiency"], mean_te),
        }
    cistrons = {}
    for c in reg["cistrons"]:
        if c["is_mRNA"]:
            cistrons[c["id"]] = {"half_life": mrna_half_life(src, c["gene_id"], c["id"],
                                                            c["half_life_min"], avg_min)}
    # measured TF fold changes ParCa kept (per cistron RNA id), by gene symbol
    tf_used = getattr(sim_data, "tf_to_fold_change", {}) or {}
    cis_sym = {c["id"]: sym_of.get(c["gene_id"]) for c in reg["cistrons"]}
    ppgpp_used = {}
    for rna, fc in zip(getattr(tr, "ppgpp_regulated_genes", []), getattr(tr, "ppgpp_fold_changes", [])):
        s = cis_sym.get(str(rna))
        if s:
            ppgpp_used[s] = float(fc)
    tus = {}
    for u, t in enumerate(reg["tus"]):
        syms = [cis_sym.get(reg["cistrons"][c]["id"]) for c in t["cistrons"]]
        syms = [s for s in syms if s]
        entry = {}
        if t["tfs"]:
            entry["tfs"] = {}
            for x in t["tfs"]:
                tf = reg["tfs"][x["tf"]]
                used = {cis_sym.get(k): v for k, v in (tf_used.get(tf["id"]) or {}).items() if cis_sym.get(k)}
                entry["tfs"][tf["id"]] = tf_fold(src, tf["gene"], syms, x["fold_bound"], used)
        if t["ppgpp_fold"] is not None and any(s in ppgpp_used for s in syms):
            entry["ppgpp"] = ppgpp(src, syms, t["ppgpp_fold"], ppgpp_used)
        if entry:
            tus[str(u)] = entry
    return {"monomers": monomers, "cistrons": cistrons, "tus": tus,
            "kinetics": kinetics(src, sim_data), "binding": binding_rates(src, sim_data),
            "reactions": reaction_sources(src, sim_data),
            "parameters": parameters(src, sim_data), "growth_rate": growth_rate_table(src),
            "metabolite_targets": metabolite_targets(src, sim_data),
            "amino_acids": amino_acid_supply(src, sim_data),
            "rna_decay": rna_decay_kms(sim_data),
            "sources_commit": src.commit}

# --------------------------------------------------------------------------- #
# binding equilibria and two-component signalling: rate constants
# --------------------------------------------------------------------------- #

def binding_rates(src: Sources, sim_data) -> dict:
    """Mass-action rate constants of the equilibrium and two-component
    reactions, as the model uses them (``rates_fwd`` / ``rates_rev`` in
    sim_data), with the file row they came from.

    Concentrations are mol/L (counts / (V N_A)), so k_fwd has units
    M^(1-n_reactants) s^-1 and k_rev M^(1-n_products) s^-1; K = k_rev/k_fwd is
    a dissociation constant (M) for a two-into-one binding reaction. A
    reactant such as water enters the rate law like any other.
    """
    out = {}
    eq = sim_data.process.equilibrium
    rows = {str(r.get("id")): r for r in src.table("equilibrium_reaction_rates")}
    fwd_med = float(np.median([float(r["forward_rate"]) for r in rows.values()])) if rows else None
    S = eq.stoich_matrix()
    S = S.toarray() if hasattr(S, "toarray") else np.asarray(S)
    names = [str(x) for x in eq.molecule_names]
    mask = np.asarray(getattr(eq, "integrate_dt_mask", np.zeros(len(eq.rxn_ids), bool)), bool)
    for j, rid in enumerate(map(str, eq.rxn_ids)):
        col = S[:, j]
        reac = [names[i] for i in np.flatnonzero(col < 0)]
        prod = [names[i] for i in np.flatnonzero(col > 0)]
        row = rows.get(rid)
        out[rid] = _rate_record(float(eq.rates_fwd[j]), float(eq.rates_rev[j]), reac, prod,
                                "integrated over each step" if mask[j] else "solved to equilibrium each step")
        out[rid]["source"] = src.ref("equilibrium_reaction_rates", row["_line"] if row else None)
        if row is None:
            out[rid]["note"] = f"not in the file; ParCa uses the median rates (forward {fwd_med:g})"
        out[rid]["integrated"] = bool(mask[j])
    tcs = sim_data.process.two_component_system
    tmpl = src.table("two_component_system_templates")
    St = tcs.stoich_matrix()
    St = St.toarray() if hasattr(St, "toarray") else np.asarray(St)
    tnames = [str(x) for x in tcs.molecule_names]
    for j, rid in enumerate(map(str, tcs.rxn_ids)):
        orient, step = rid.split("-", 1)[0], rid.rsplit("-", 1)[-1]
        row = next((r for r in tmpl if str(r.get("id", "")).startswith(orient + "-")
                    and str(r.get("id", "")).endswith("-" + step)), None)
        col = St[:, j]
        out[rid] = _rate_record(float(tcs.rates_fwd[j]), float(tcs.rates_rev[j]),
                                [tnames[i] for i in np.flatnonzero(col < 0)],
                                [tnames[i] for i in np.flatnonzero(col > 0)], "integrated over each step")
        out[rid]["source"] = src.ref("two_component_system_templates", row["_line"] if row else None)
        if row is not None:
            out[rid]["template"] = row.get("id")
    return out


def _rate_record(kf, kr, reac, prod, how):
    nr, np_ = len(reac), len(prod)
    rec = {"kf": kf, "kr": kr, "n_reactants": nr, "n_products": np_, "how": how,
           "kf_unit": _conc_unit(1 - nr), "kr_unit": _conc_unit(1 - np_)}
    if kf > 0 and kr > 0:
        rec["K"] = kr / kf
        rec["K_unit"] = _conc_unit(nr - np_, rate=False)
        rec["is_kd"] = nr == 2 and np_ == 1
    if any(x.startswith("WATER[") for x in reac):
        rec["water_in_rate"] = True
    return rec


def _conc_unit(power, rate=True):
    m = "" if power == 0 else "M" if power == 1 else f"M^{power}"
    s = "s⁻¹" if rate else ""
    return " ".join(x for x in (m, s) if x) or "dimensionless"

# --------------------------------------------------------------------------- #
# where each reaction is defined, the complexation rate, removed reactions
# --------------------------------------------------------------------------- #

DEFINITION_FILES = {
    # later files override earlier ones (knowledge_base_raw: _modified replaces
    # rows, _added appends, _removed drops)
    "complexation": ["complexation_reactions", "complexation_reactions_added", "complexation_reactions_modified"],
    "equilibrium": ["equilibrium_reactions", "equilibrium_reactions_added"],
    "metabolic": ["metabolic_reactions", "metabolic_reactions_added", "metabolic_reactions_modified"],
}
REMOVED_FILES = {"complexation": "complexation_reactions_removed",
                 "equilibrium": "equilibrium_reactions_removed",
                 "metabolic": "metabolic_reactions_removed"}
LABEL = {"_added": "added", "_modified": "modified"}


def _longest_prefix(rid, table):
    rid = rid[: -len(" (reverse)")] if rid.endswith(" (reverse)") else rid
    if rid in table:
        return rid
    for i in range(len(rid) - 1, 0, -1):
        if rid[i] in "-[_" and rid[:i] in table:
            return rid[:i]
    return None


def reaction_sources(src: Sources, sim_data) -> dict:
    defs: dict = {}
    for kind, keys in DEFINITION_FILES.items():
        table = {}
        for key in keys:
            label = next((v for k, v in LABEL.items() if key.endswith(k)), "original")
            for r in src.table(key):
                table[str(r.get("id"))] = {"source": src.ref(key, r["_line"]), "status": label}
        defs[kind] = table
    removed: dict = {}
    for kind, key in REMOVED_FILES.items():
        base_rows = {str(r.get("id")): r for r in src.table(DEFINITION_FILES[kind][0])}
        for r in src.table(key):
            rid = str(r.get("id"))
            row = base_rows.get(rid) or base_rows.get(_longest_prefix(rid, base_rows) or "")
            st = (row or {}).get("stoichiometry") or {}
            rec = {"id": rid, "type": kind, "note": r.get("_comments") or None,
                   "source": src.ref(key, r["_line"]),
                   "defined": src.ref(DEFINITION_FILES[kind][0], row["_line"]) if row else None}
            for sp in (st if isinstance(st, dict) else {}):
                b = str(sp).split("[", 1)[0]
                removed.setdefault(b, []).append(rec)
    prow = next((r for r in src.table("parameters") if r.get("name") == "complexation_rate"), None)
    rate = sim_data.constants.complexation_rate
    complexation = {"rate": float(rate.asNumber()) if hasattr(rate, "asNumber") else float(rate),
                    "unit": "s⁻¹", "note": (prow or {}).get("_comments") or (prow or {}).get("_source") or None,
                    "source": src.ref("parameters", prow["_line"] if prow else None)}
    return {"definitions": defs, "removed": removed, "complexation": complexation}


def definition_of(rs: dict, kind: str, rid: str, base: str | None = None):
    table = (rs.get("definitions") or {}).get(kind) or {}
    for cand in (rid, base):
        if cand and cand in table:
            return dict(table[cand], file_id=cand)
    k = _longest_prefix(base or rid, table)
    return dict(table[k], file_id=k) if k else None


# --------------------------------------------------------------------------- #
# scalar parameters from the parameter files
# --------------------------------------------------------------------------- #

PARAMETER_FILES = ["parameters", "mass_parameters", "dna_supercoiling",
                   "new_gene_data__new_gene_baseline_expression_parameters"]


def _file_unit(expr: str):
    """A unit string from a parameter file ('units.g/units.L'), evaluated the
    way knowledge_base_raw does, but only over the ``units`` namespace."""
    from v2ecoli.processes.parca.wholecell.utils import units as U
    expr = (expr or "").strip()
    if not expr:
        return None
    import re
    if not re.fullmatch(r"[\w.\s*/()+-^]+", expr) or "__" in expr:
        return None
    try:
        return U.getUnit(eval(expr, {"__builtins__": {}}, {"units": U}))  # noqa: S307 - units namespace only
    except Exception:
        return None


def _unit_label(expr: str) -> str:
    return (expr or "").replace("units.", "").replace(" ", "")


def _kind_of_note(source: str, comments: str) -> str:
    t = f"{source} {comments}".lower()
    if "placeholder" in t or "estimat" in t or "guess" in t:
        return "placeholder / estimate"
    if "fit" in t or "chosen" in t or "tuned" in t:
        return "fitted / chosen"
    if source.strip():
        return "literature"
    return "no source given"


def parameters(src: Sources, sim_data) -> list:
    """Every row of the scalar parameter files, with the value the model uses
    (sim_data.constants / sim_data.mass, converted to the file's units) and
    whether it matches the file."""
    homes = [("constants", getattr(sim_data, "constants", None)), ("mass", getattr(sim_data, "mass", None))]
    out = []
    for key in PARAMETER_FILES:
        try:
            rows = src.table(key)
        except Exception:
            continue
        for r in rows:
            name = str(r.get("name"))
            raw = r.get("value")
            unit_expr = str(r.get("units") or "")
            u = _file_unit(unit_expr)
            model, where = None, None
            for label, home in homes:
                if home is not None and hasattr(home, name.lstrip("_")):
                    v = getattr(home, name.lstrip("_"))
                    try:
                        model = float(v.asNumber(u)) if (u is not None and hasattr(v, "asNumber")) else \
                            float(v.asNumber()) if hasattr(v, "asNumber") else float(v)
                        where = f"sim_data.{label}.{name.lstrip('_')}"
                    except Exception:
                        model = None
                    break
            try:
                fv = float(raw)
            except (TypeError, ValueError):
                fv = None
            status = ("not in sim_data under this name" if where is None else
                      "as in the file" if (fv is not None and model is not None and _close(fv, model, rel=1e-9)) else
                      "differs from the file")
            out.append({
                "name": name, "value": fv if fv is not None else raw, "units": _unit_label(unit_expr),
                "model": model, "model_at": where, "status": status,
                "note": " — ".join(x for x in (str(r.get("_source") or ""), str(r.get("_comments") or "")) if x),
                "kind": _kind_of_note(str(r.get("_source") or ""), str(r.get("_comments") or "")),
                "source": src.ref(key, r["_line"]),
            })
    return out


def growth_rate_table(src: Sources) -> list:
    """growth_rate_dependent_parameters.tsv: one row per doubling time; ParCa
    interpolates these at the condition's doubling time."""
    out = []
    try:
        rows = src.table("growth_rate_dependent_parameters")
    except Exception:
        return out
    for r in rows:
        dt = r.get("doublingTime (units.min)")
        for k, v in r.items():
            if k.startswith("_") or k.startswith("doublingTime") or not isinstance(v, (int, float)):
                continue
            nm, _, unit = k.partition(" (")
            out.append({"name": f"{nm} @ {dt:g} min", "param": nm, "doubling_min": dt, "value": float(v),
                        "units": _unit_label(unit.rstrip(")")), "source": src.ref("growth_rate_dependent_parameters", r["_line"])})
    return out



def metabolite_targets(src: Sources, sim_data) -> list:
    """FBA's homeostatic target concentrations (sim_data.process.metabolism
    .conc_dict, mol/L) with the measurements in metabolite_concentrations.tsv
    (Bennett, Park, Lempp, Kochanowski, Sander) for the same metabolite, and
    which of them the model's value equals."""
    m = sim_data.process.metabolism
    rows = {}
    for key in ("metabolite_concentrations", "metabolite_concentrations_added"):
        try:
            for r in src.table(key):
                rows[str(r.get("Metabolite"))] = (key, r)
        except Exception:
            continue
    out = []
    for sp, v in (getattr(m, "conc_dict", {}) or {}).items():
        try:
            val = float(v.asNumber()) if hasattr(v, "asNumber") else float(v)
        except Exception:
            continue
        b = str(sp).rsplit("[", 1)[0]
        hit = rows.get(b)
        meas, match = {}, None
        if hit:
            for k, x in hit[1].items():
                if k.endswith("(units.mol/units.L)") and isinstance(x, (int, float)) and x == x:
                    study = k.split(" Concentration")[0]
                    meas[study] = float(x)
                    if match is None and _close(float(x), val, rel=1e-6):
                        match = study
        out.append({"species": str(sp), "id": b, "value": val, "measured": meas, "matches": match,
                    "source": src.ref(hit[0], hit[1]["_line"]) if hit else None})
    return out


# --------------------------------------------------------------------------- #
# amino-acid supply, transport and tRNA charging; RNA decay Kms
# --------------------------------------------------------------------------- #

_PARCA_DIR = _REPO_ROOT / "v2ecoli" / "processes" / "parca"


def code_ref(rel: str, needle: str) -> dict | None:
    """A link to the line of v2ecoli code containing ``needle`` (a ParCa fit)."""
    path = _REPO_ROOT / rel
    try:
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if needle in line:
                return {"file": path.name, "line": n, "url": V2ECOLI_BLOB.format(path=rel, line=n),
                        "where": "v2ecoli ParCa (fitted)"}
    except OSError:
        pass
    return None


def _num(v, scale=1.0):
    """A finite float (times ``scale``), else None; inf means 'no such term'."""
    try:
        x = float(v.asNumber() if hasattr(v, "asNumber") else v)
    except (TypeError, ValueError):
        return None
    return x * scale if np.isfinite(x) else None


def amino_acid_supply(src: Sources, sim_data) -> list:
    """Per amino acid, the constants polypeptide elongation uses for supply
    (synthesis with feedback inhibition, import, export) and tRNA charging.
    ParCa fits most of them (kcats so that supply balances demand in minimal and
    rich media); the file values it started from are given alongside.
    Concentrations in µM; kcats in 1/s."""
    m = sim_data.process.metabolism
    tr = sim_data.process.transcription
    aas = [str(a) for a in sim_data.molecule_groups.amino_acids]
    if not hasattr(m, "aa_kcats_fwd"):
        return []
    uM = 1e6                                            # stored in mol/L
    path_rows = {str(r.get("Amino acid")): r for r in _safe_table(src, "amino_acid_pathways")}
    exp_rows = {str(r.get("Amino Acid")).rsplit("[", 1)[0]: r for r in _safe_table(src, "amino_acid_export_kms")}
    up_rows = {str(r.get("Amino acid")): r for r in _safe_table(src, "amino_acid_uptake_rates")}

    def arr(obj, name, units_to=None):
        v = getattr(obj, name, None)
        if v is None:
            return None
        if units_to is not None and hasattr(v, "asNumber"):
            return np.asarray(v.asNumber(units_to), dtype=float)
        return np.asarray(v.asNumber() if hasattr(v, "asNumber") else v, dtype=float)

    from v2ecoli.processes.parca.wholecell.utils import units as pu
    umol = pu.umol / pu.L
    syn_km, trna_km = arr(tr, "aa_kms", umol), arr(tr, "trna_kms", umol)
    kd_rela, ki_spot = arr(tr, "KD_RelA", umol), arr(tr, "KI_SpoT", umol)
    default_syn = _num(sim_data.constants.Km_synthetase_amino_acid.asNumber(umol)) \
        if hasattr(sim_data.constants, "Km_synthetase_amino_acid") else None
    fit = code_ref("v2ecoli/processes/parca/reconstruction/ecoli/dataclasses/process/metabolism.py",
                   "def set_mechanistic_supply_constants")
    out = []
    for i, aa in enumerate(aas):
        b = aa.rsplit("[", 1)[0]
        pr, er, ur = path_rows.get(b), exp_rows.get(b), up_rows.get(b)
        upstream = {aas[j].rsplit("[", 1)[0]: float(m.aa_upstream_kms[i, j]) * uM
                    for j in np.flatnonzero(m.aa_upstream_kms[i])}
        ki_file = [pr.get("KI, lower bound (units.mmol/units.L)"), pr.get("KI, upper bound (units.mmol/units.L)")] if pr else None
        row = {
            "id": b, "species": aa,
            "kcat_fwd": _num(m.aa_kcats_fwd[i]), "kcat_rev": _num(m.aa_kcats_rev[i]),
            "kcat_file": _num(pr.get("kcat (1/units.s)")) if pr else None,
            "ki": _num(m.aa_kis[i], uM),
            "ki_file_mM": [float(x) for x in ki_file if _num(x) is not None] if ki_file else None,
            "km_reverse": _num(m.aa_reverse_kms[i], uM), "km_degradation": _num(m.aa_degradation_kms[i], uM),
            "km_upstream": upstream,
            "import_kcat": _num(m.import_kcats_per_aa[i]), "import_ki": _num(m.aa_import_kis[i], uM),
            "max_import": _num(m.max_specific_import_rates[i]),       # molecules / s / fg dry mass
            "uptake_measured": _num(ur.get("Uptake (units.mmol/units.g/units.h)")) if ur else None,
            "export_kcat": _num(m.export_kcats_per_aa[i]), "export_km": _num(m.aa_export_kms[i], uM),
            "export_km_measured": bool(er),
            "synthetase_km": _num(syn_km[i]) if syn_km is not None else None,
            "synthetase_km_default": bool(syn_km is not None and default_syn is not None
                                          and _close(float(syn_km[i]), default_syn, rel=1e-9)),
            "trna_km": _num(trna_km[i]) if trna_km is not None else None,
            "kd_rela": _num(kd_rela[i]) if kd_rela is not None else None,
            "ki_spot": _num(ki_spot[i]) if ki_spot is not None else None,
            "source": src.ref("amino_acid_pathways", pr["_line"]) if pr else fit,
            "export_source": src.ref("amino_acid_export_kms", er["_line"]) if er else None,
            "uptake_source": src.ref("amino_acid_uptake_rates", ur["_line"]) if ur else None,
            "fit": fit,
        }
        out.append(row)
    return out


def _safe_table(src: Sources, key: str) -> list:
    try:
        return src.table(key)
    except Exception:          # a file absent from this ecoli-sources version
        return []


def rna_decay_kms(sim_data) -> list:
    """The endoRNase Km of every RNA, which RNA degradation uses (sim_data
    rna_data / mature_rna_data ``Km_endoRNase``). ParCa fits them so the
    cooperative, nonlinear decay reproduces each RNA's half-life."""
    tr = sim_data.process.transcription
    ref = code_ref("v2ecoli/processes/parca/steps/step_03_basal_specs.py", 'rna_data["Km_endoRNase"] = Km')
    stable_rrna = bool(getattr(sim_data, "stable_rrna", False))
    out = []
    for table, mature in ((tr.rna_data, False), (getattr(tr, "mature_rna_data", None), True)):
        if table is None:
            return out
        names = table.fullArray().dtype.names
        km = np.asarray(table["Km_endoRNase"].asNumber(), dtype=float) * 1e6
        rate = table["deg_rate"].asNumber() if "deg_rate" in names else None
        for k in range(len(table)):
            if mature:
                kind = "mature rRNA" if table["is_rRNA"][k] else "mature tRNA" if table["is_tRNA"][k] else "mature RNA"
            else:
                kind = ("mRNA" if table["is_mRNA"][k] else "rRNA" if table["is_rRNA"][k] else
                        "tRNA" if table["is_tRNA"][k] else "misc RNA")
            # where the half-life came from (transcription.py sets the mature ones)
            if mature and table["is_rRNA"][k]:
                hl_from = ("stable_RNA_half_life (stable_rrna on)" if stable_rrna else
                           "average mRNA half-life: free rRNA only; rRNA in ribosomal subunits does not degrade")
            elif mature and table["is_tRNA"][k]:
                hl_from = "stable_RNA_half_life"
            elif "deg_rate_is_measured" in names:
                hl_from = "measured" if table["deg_rate_is_measured"][k] else "not measured"
            else:
                hl_from = ""
            d = float(rate[k]) if rate is not None else None
            out.append({"id": str(table["id"][k]), "km": float(km[k]), "kind": kind, "mature": mature,
                        "half_life_min": float(np.log(2) / d / 60.0) if d else None,
                        "half_life_from": hl_from,
                        "source": ref})
    return out
