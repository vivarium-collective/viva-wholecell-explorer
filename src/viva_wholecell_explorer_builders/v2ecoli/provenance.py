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
_REPO_ROOT = Path.cwd()       # builders run in the model's checkout (viva_wholecell_explorer.builders)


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
            with open(self.path(key), newline="", encoding="utf-8") as fh:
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
        return {"file": name, "line": line, "url": url, "where": where, "key": key}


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
    return bool(abs(a - b) <= rel * max(abs(a), abs(b), 1e-300))


def _adjusted_half_life(half_life, factor):
    """A half-life after ParCa multiplies its degradation rate by ``factor``
    (step 2, ``adjust_protein_deg_rates`` / ``adjust_rna_deg_rates``): divided by
    it. A factor of 0 leaves a rate of 0, no degradation: the half-life is
    infinite whatever the file gives, even when it gives none."""
    if factor == 0:
        return float("inf")
    return None if half_life is None else half_life / factor


def _same_half_life(expected, model_min, rel):
    """Whether the rebuilt half-life is the model's. The model gives ``None`` for a
    rate of 0 (``regulation._half_life_min``): no degradation, an infinite one."""
    if expected == float("inf"):
        return model_min is None
    return _close(expected, model_min, rel)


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
        # residue row that, with any adjustment, reproduces the model value. With
        # an adjustment of 0 every residue gives the same infinite half-life, so
        # the model value cannot tell which residue it was.
        k = adj["value"] if adj else 1.0
        rows = src.table("protein_half_lives_n_end_rule")
        row = None if k == 0 else next(
            (r for r in rows if model_min is not None
             and _close(_adjusted_half_life(float(r["half life (units.min)"]), k), model_min)), None)
        out.update(kind="default (N-end rule)",
                   raw=float(row["half life (units.min)"]) if row else None,
                   source=src.ref("protein_half_lives_n_end_rule", row["_line"] if row else None),
                   note=(f"no measured half-life; N-terminal residue {row['aa_code']}"
                         if row else "no measured half-life; set from the N-terminal residue"))
    expected = out.get("raw")
    if adj and (expected is not None or adj["value"] == 0):
        expected = _adjusted_half_life(expected, adj["value"])
        out["adjustment"] = adj
    out["consistent"] = _same_half_life(expected, model_min, rel=1e-6)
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
    if adj and (expected is not None or adj["value"] == 0):
        expected = _adjusted_half_life(expected, adj["value"])
        out["adjustment"] = adj
    out["consistent"] = _same_half_life(expected, model_min, rel=1e-4)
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


_EXCLUDED_RNA_TYPES = None


def ppgpp_expected(src: Sources, sim_data) -> dict:
    """Each ppGpp-regulated gene's log2 fold change, rebuilt the way transcription.py
    ``_build_ppgpp_regulation`` makes it: the direction is the sum of ppgpp_regulation.tsv's
    ppGpp and DksA-ppGpp columns over the gene's rows (zero: dropped); the value is ppgpp_fc.tsv's
    '1+2+ 5 min' when its category is A-D and agrees in sign, else a default -- for repressed genes
    the fold change fitted with ppGpp's Km (``_fit_ppgpp_fc``), for activated ones the mean of the
    positive values used. ``{cistron id: {value, kind, regulation, data, consistent}}``."""
    from v2ecoli.processes.parca.reconstruction.ecoli.dataclasses.process.transcription import EXCLUDED_RNA_TYPES
    tr = sim_data.process.transcription
    gene_to_rna = {g["symbol"]: g["rna_ids"][0] for g in src.table("genes") if g.get("rna_ids")}
    rna_type = {r["id"]: r["type"] for r in src.table("rnas")}
    val = lambda d, k: 0 if d.get(k) in ("", None) else d.get(k)
    # the rows as the loader merges them: _removed rows (matched on every column they give) dropped,
    # _added rows appended
    gone = [{k: v for k, v in r.items() if not k.startswith("_")} for r in src.table("ppgpp_regulation_removed")]
    merged = [("ppgpp_regulation", r) for r in src.table("ppgpp_regulation")
              if not any(all(r.get(k) == v for k, v in g.items()) for g in gone)]
    merged += [("ppgpp_regulation_added", r) for r in src.table("ppgpp_regulation_added")]
    regulation, reg_rows = {}, {}
    for key, r in merged:
        rna = gene_to_rna.get(r["Gene"])
        if rna is None or rna_type.get(rna) in EXCLUDED_RNA_TYPES:
            continue
        if r["Gene"] != r["Curated Gene"]:
            gene_to_rna[r["Curated Gene"]] = rna
        regulation[rna] = regulation.get(rna, 0) + val(r, "ppGpp") + val(r, "DksA-ppGpp")
        reg_rows.setdefault(rna, []).append(src.ref(key, r["_line"]))
    col = "1+2+ 5 min"
    fcs = {}
    for r in src.table("ppgpp_fc"):
        rna = gene_to_rna.get(r["Gene"])
        if rna is None or r.get(f"{col} Category") not in {"A", "B", "C", "D"}:
            continue
        fcs[rna] = (r[col], src.ref("ppgpp_fc", r["_line"]), r.get(f"{col} Category"))
    out, pos = {}, []
    for rna in sorted(regulation):
        d = regulation[rna]
        if d == 0:
            continue
        fc = fcs.get(rna)
        v = fc[0] if fc else 0
        kind = "measured"
        if fc is None:
            kind = "no usable measurement"
        elif d * v < 0:
            v, kind = 0, "measurement disagrees with the annotated direction"
        out[rna] = {"value": float(v), "kind": kind, "direction": int(np.sign(d)), "regulation": reg_rows[rna],
                    "data": {"log2fc": fc[0], "category": fc[2], "source": fc[1]} if fc else None}
        if v > 0:
            pos.append(float(v))
    mean_pos = float(np.mean(pos)) if pos else None
    fit_neg = float(getattr(tr, "_fit_ppgpp_fc", np.nan))
    model = dict(zip(map(str, getattr(tr, "ppgpp_regulated_genes", [])), map(float, getattr(tr, "ppgpp_fold_changes", []))))
    for rna, g in out.items():
        if g["value"] == 0:
            if g["direction"] < 0:
                g["value"], g["default"] = fit_neg, "repressed genes' default: the fold change fitted with ppGpp's Km (_fit_ppgpp_fc)"
            else:
                g["value"], g["default"] = mean_pos, "activated genes' default: the mean of the measured positive fold changes"
        g["model"] = model.get(rna)
        g["consistent"] = g["model"] is not None and _close(g["value"], g["model"], rel=1e-9)
    return out


def ppgpp(src: Sources, symbols: list[str], model_fold: float | None, used: dict, rebuilt: dict | None = None) -> dict:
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
        rb = (rebuilt or {}).get(sym)
        if rb is not None:
            g["rebuilt"] = {k: rb.get(k) for k in ("value", "kind", "default", "consistent", "direction")}
            g["regulation"] = rb["regulation"]            # including rows from ppgpp_regulation_added
        genes.append(g)
    checked = [g["rebuilt"]["consistent"] for g in genes if "rebuilt" in g]
    return {"what": "ppGpp response", "model": model_fold, "kind": "fitted by ParCa", "genes": genes,
            "source": src.ref("ppgpp_regulation"), "consistent": (all(checked) if checked else None)}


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
    by_enzyme: dict = {}
    for r in src.table("metabolism_kinetics"):
        by_file_id.setdefault(str(r.get("reactionID")), []).append(r)
        by_enzyme.setdefault(str(r.get("enzymeID")), []).append(r)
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
        out[rid].update(what="kinetics", id=rid)
        if j is not None and j < len(kcats):
            out[rid]["rebuild"] = _kcat_rebuild(m, rid, by_enzyme, kcats[j], src)
            out[rid]["consistent"] = out[rid]["rebuild"]["consistent"]
    return out


# metabolism.py match_reaction: kinetics ids for members of a molecule class in the reactions file
_CLASS_METS = {"RED-THIOREDOXIN-MONOMER": "Red-Thioredoxin", "RED-THIOREDOXIN2-MONOMER": "Red-Thioredoxin",
               "RED-GLUTAREDOXIN": "Red-Glutaredoxins", "GRXB-MONOMER": "Red-Glutaredoxins",
               "GRXC-MONOMER": "Red-Glutaredoxins", "OX-FLAVODOXIN1": "Oxidized-flavodoxins",
               "OX-FLAVODOXIN2": "Oxidized-flavodoxins"}


def _kcat_rebuild(m, rid, by_enzyme, model_kcats, src) -> dict:
    """FBA's kcat target for one reaction, rebuilt from metabolism_kinetics.tsv (metabolism.py
    ``extract_kinetic_constraints``): the rows for the reaction's enzyme whose reaction id is part of
    the model's and whose substrates (less inhibitors) are all reactants of it, each kcat adjusted
    to 37 °C (x 2^((37 - T) / 10), T = 25 when not given), then min, mean and max
    (``_lambdify_constraints``). Rows with a custom rate equation take their kcat from custom
    parameters, which aren't rebuilt here."""
    rev = rid.endswith(" (reverse)")
    core = rid[: -len(" (reverse)")] if rev else rid
    base = core.split("__")[0]
    enzymes = [core.split("__", 1)[1]] if "__" in core else \
        [str(e).rsplit("[", 1)[0] for e in (getattr(m, "reaction_catalysts", {}) or {}).get(rid, [])]
    reac = {k[:-3] for k, v in ((getattr(m, "reaction_stoich", {}) or {}).get(rid) or {}).items() if v < 0}
    used, custom = [], False
    for e in enzymes:
        for r in by_enzyme.get(e, []):
            rn = str(r.get("reactionID"))
            if not (rn == base or rn in base):
                continue
            subs = r.get("substrateIDs") or []
            n_ki = len(r.get("kI (units.umol/units.L)") or [])
            if not all(_CLASS_METS.get(x, x) in reac for x in subs[: len(subs) - n_ki]):
                continue
            if r.get("rateEquationType") == "custom":
                custom = True
                continue
            t = r.get("Temp") if isinstance(r.get("Temp"), (int, float)) else 25
            used.append({"kcat": list(r.get("kcat (1/units.s)") or []), "temp_c": t,
                         "kcat_37": [2 ** ((37.0 - t) / 10.0) * k for k in (r.get("kcat (1/units.s)") or [])],
                         "source": src.ref("metabolism_kinetics", r["_line"])})
    ks = [k for u in used for k in u["kcat_37"]]
    rebuilt = [float(min(ks)), float(np.mean(ks)), float(max(ks))] if ks else None
    ok = rebuilt is not None and all(_close(a, float(b), rel=1e-9) for a, b in zip(rebuilt, model_kcats))
    return {"rows": used, "rebuilt": rebuilt, "custom": custom,
            "consistent": True if ok else None,      # not matched row by row here; not a mismatch
            "note": None if ok else ("its kcat comes from a custom rate equation's parameters" if custom
                                     else "ParCa's row matching for this reaction isn't reproduced here")}


# --------------------------------------------------------------------------- #
# everything for the regulation table
# --------------------------------------------------------------------------- #

def rna_expression(src: Sources, sim_data) -> dict:
    """Each cistron's basal expression, from its RNA-seq row to the model (transcription.py
    ``resolve_basal_seq_data`` and ``_build_cistron_data``): the gene's TPM in the tier and
    condition the build recorded (``sim_data.rnaseq_provenance``), divided by the sum over all
    cistrons -- after ``_apply_rnaseq_correction`` gives short operon mRNAs the data shows at zero a
    value from their operon. Then, labelled as ParCa's: the transcription units carrying it (step 2
    multiplies by ``rna_expression_adjustments`` there), the step 3 fit, and the units' basal
    synthesis probability and the promoter fit's ``basal_prob``.

    ``{cistron id: record}``; ``{}`` when the build's tier isn't the reference wide table (the
    experimental tier's rows aren't followed here)."""
    tr = sim_data.process.transcription
    prov = getattr(sim_data, "rnaseq_provenance", None) or {}
    if prov.get("source", "reference") != "reference":
        return {}
    key = prov.get("canonical_key") or "rna_seq_data__rnaseq_rsem_tpm_mean"
    cond = prov.get("basal_expression_condition") or "M9 Glucose minus AAs"
    rows = {r["Gene"]: r for r in src.table(key)}
    gene_of = {g["rna_ids"][0]: g["id"] for g in src.table("genes") if g.get("rna_ids")}
    ids = [str(x) for x in tr.cistron_data["id"]]
    ce = np.asarray(tr.cistron_expression["basal"], dtype=float)
    tpm = np.array([float(rows[gene_of[c]][cond]) if gene_of.get(c) in rows and _is_num(rows[gene_of[c]][cond]) else 0.0
                    for c in ids])
    measured = tpm > 0
    # one factor for every measured cistron: 1 / (the sum after the operon corrections)
    k = ce[measured] / tpm[measured]
    factor = float(np.median(k)) if k.size else None
    shared = bool(k.size) and float(np.ptp(k)) <= 1e-9 * abs(factor)
    fit = tr.fit_cistron_expression.get("basal") if isinstance(tr.fit_cistron_expression, dict) else None
    rna_ids = [str(x) for x in tr.rna_data["id"]]
    rexp = np.asarray(tr.rna_expression["basal"], dtype=float)
    synth = np.asarray(tr.rna_synth_prob["basal"], dtype=float)
    bprob = getattr(sim_data.process.transcription_regulation, "basal_prob", None)
    adj = {r["name"]: r for r in src.table("adjustments__rna_expression_adjustments")}
    # how step 3 reshares expression among RNA classes (the data covers mRNAs only)
    classes = {}
    for cls in ("is_mRNA", "is_rRNA", "is_tRNA"):
        m = np.asarray(tr.cistron_data[cls], dtype=bool)
        classes[cls[3:]] = {"data": float(ce[m].sum()), "fitted": float(fit[m].sum()) if fit is not None else None}
    out = {}
    for i, c in enumerate(ids):
        g = gene_of.get(c)
        row = rows.get(g)
        rec = {"what": "RNA expression", "cistron": c, "gene_id": g, "unit": "TPM", "tier": prov.get("source", "reference"),
               "condition": cond, "model": float(ce[i]), "factor_sum": (1.0 / factor) if factor else None}
        if row is not None and tpm[i] > 0:
            rec.update(kind="measured", raw=float(tpm[i]), source=src.ref(key, row["_line"]))
            rec["consistent"] = bool(shared and _close(tpm[i] * factor, float(ce[i]), rel=1e-9))
        elif row is not None:
            rec.update(kind="zero in the data", raw=0.0, source=src.ref(key, row["_line"]))
            if ce[i] > 0:
                rec["kind"] = "zero in the data; set from its operon"
                rec["note"] = ("an mRNA shorter than any gene the RNA-seq detects, covered by the data but at zero: "
                               "ParCa gives it the expression its operon's other genes imply (_apply_rnaseq_correction)")
                rec["consistent"] = None          # fitted from the operon, not from this row
            else:
                rec["consistent"] = float(ce[i]) == 0.0
        else:
            rec.update(kind="not in the RNA-seq data", raw=None, source=src.ref(key),
                       note="no row for this gene, so ParCa starts it at zero")
            rec["consistent"] = True if ce[i] == 0 else None
        if fit is not None:
            rec["fitted"] = float(fit[i])
            rec["classes"] = classes
        tus = []
        for j in tr.cistron_id_to_rna_indexes(c):
            j = int(j)
            tus.append({"id": rna_ids[j].rsplit("[", 1)[0], "expression": float(rexp[j]), "synth_prob": float(synth[j]),
                        "basal_prob": float(bprob[j]) if bprob is not None else None})
        rec["tus"] = tus
        if c in adj:
            a = adj[c]
            rec["adjustment"] = {"value": a["value"], "note": a.get("_comments") or None,
                                 "source": src.ref("adjustments__rna_expression_adjustments", a["_line"])}
        out[c] = rec
    return out


def _is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def complex_stoichiometry(src: Sources, sim_data) -> dict:
    """Each complexation reaction's stoichiometry, from its rows to the model's matrix
    (knowledge_base_raw: ``_removed`` rows dropped, ``_added`` rows appended, then ``_modified``
    rows overwrite the columns they give; complexation.py ``Complexation.__init__``: a miscRNA
    subunit with its own transcription unit becomes that unit, every molecule gets its compartment
    tag, and a coefficient given as null becomes -1, flagged unknown).

    ``{reaction id: record}`` for every reaction in the model, with ``consistent`` the rebuilt
    stoichiometry equal to the model's column."""
    cx = sim_data.process.complexation
    getter = sim_data.getter
    rows: dict = {}
    for key, status in (("complexation_reactions", "original"), ("complexation_reactions_added", "added")):
        for r in src.table(key):
            rows[str(r["id"])] = [{"status": status, "row": r, "source": src.ref(key, r["_line"])}]
    removed = {str(r["id"]): src.ref("complexation_reactions_removed", r["_line"])
               for r in src.table("complexation_reactions_removed")}
    for r in src.table("complexation_reactions_modified"):
        if str(r["id"]) in rows:
            rows[str(r["id"])].append({"status": "modified", "row": r, "source": src.ref("complexation_reactions_modified", r["_line"])})
    singleton = set(getter.get_miscrnas_with_singleton_tus())
    names = list(cx.molecule_names)
    S = cx.stoich_matrix()
    unknown = list(cx.reaction_stoichiometry_unknown)
    masses = cx.mass_matrix() if hasattr(cx, "mass_matrix") else None
    out = {}
    for j, rid in enumerate(cx.ids_reactions):
        rid = str(rid)
        rs = rows.get(rid) or []
        stoich = {}
        common = None
        for x in rs:                              # later rows overwrite the columns they give
            if "stoichiometry" in x["row"]:
                stoich = dict(x["row"]["stoichiometry"])
            common = x["row"].get("common_name") or common
        rebuilt, replaced, null = {}, [], []
        for mol, coeff in stoich.items():
            m = mol
            if m in singleton:
                m = getter.get_singleton_tu_id(m)
                replaced.append([mol, m])
            tagged = f"{m}[{getter.get_compartment(m)[0]}]"
            if coeff is None:
                null.append(tagged)
                coeff = -1
            rebuilt[tagged] = rebuilt.get(tagged, 0) + int(coeff)
        col = S[:, j]
        model = {names[i]: int(col[i]) for i in np.nonzero(col)[0]}
        rec = {"what": "complex stoichiometry", "id": rid, "name": common, "model": model, "rebuilt": rebuilt,
               "rows": [{"status": x["status"], "source": x["source"], "note": x["row"].get("_comments") or None} for x in rs],
               "source": rs[-1]["source"] if rs else None, "replaced": replaced, "unknown": bool(unknown[j]),
               "null": null, "removed": removed.get(rid)}
        if masses is not None:
            rec["mass_balance"] = float(np.sum(col * masses[:, j]))
        rec["consistent"] = bool(rs) and rebuilt == model
        out[rid] = rec
    return out


MASS_PARTS = [("protein", "proteinMassFraction"), ("rna", "rnaMassFraction"), ("lipid", "lipidMassFraction"),
              ("lps", "lpsMassFraction"), ("murein", "mureinMassFraction"), ("glycogen", "glycogenMassFraction"),
              ("solublePool", "solublePoolMassFraction"), ("inorganicIon", "inorganicIonMassFraction")]
MASS_LABEL = {"protein": "protein", "rna": "RNA", "dna": "DNA", "lipid": "lipid", "lps": "LPS", "murein": "murein",
              "glycogen": "glycogen", "solublePool": "soluble pool (metabolites)", "inorganicIon": "inorganic ions"}


def mass_fractions(src: Sources, sim_data) -> list:
    """The dry-mass fractions at the model's doubling time, rebuilt the way growth_rate_dependent_
    parameters.py ``Mass.get_mass_fractions`` makes them: for each component a spline through
    dry_mass_composition.tsv's rows against doubling time (``_getFitParameters``), evaluated at the
    doubling time (clipped to the table's range); DNA from the genome's mass and the C and D periods
    (``_calculateGrowthRateDependentDnaMass``) over the average dry mass; then every non-DNA fraction
    divided by the sum of all of them."""
    from scipy import interpolate
    mass = sim_data.mass
    model = getattr(mass, "mass_fractions", None) or {}
    tau = sim_data.doubling_time
    tau_min = float(tau.asNumber(__import__("v2ecoli.processes.parca.wholecell.utils.units", fromlist=["units"]).min))
    rows = src.table("dry_mass_composition")
    dts = np.array([float(r["doublingTime (units.min)"]) for r in rows])
    t = float(np.clip(tau_min, dts.min(), dts.max()))
    raw = {}
    for k, col in MASS_PARTS:
        y = np.array([float(r[col]) for r in rows])
        raw[k] = float(interpolate.splev(t, interpolate.splrep(dts[::-1], y[::-1])))
    dna = float(model.get("dna")) if "dna" in model else None
    total = sum(raw.values()) + (dna or 0.0)
    out = []
    for k in ["protein", "rna", "dna"] + [k for k, _ in MASS_PARTS[2:]]:
        rec = {"what": "mass fraction", "id": k, "label": MASS_LABEL[k], "model": float(model[k]) if k in model else None,
               "doubling_min": tau_min, "source": src.ref("dry_mass_composition"),
               "table": [{"doubling_min": float(r["doublingTime (units.min)"]),
                          "value": float(r[dict(MASS_PARTS).get(k)]) if k != "dna" else float(r["dnaMassFraction"]),
                          "source": src.ref("dry_mass_composition", r["_line"])} for r in rows]}
        if k == "dna":
            # chromosome mass x copies the C and D periods imply, over the dry mass from a linear fit of
            # 1/averageDryMass against doubling time (_build_submasses)
            from scipy import stats
            u = __import__("v2ecoli.processes.parca.wholecell.utils.units", fromlist=["units"])
            C = float(sim_data.constants.c_period.asNumber(u.min))
            D = float(sim_data.constants.d_period.asNumber(u.min))
            fit = stats.linregress(dts, 1.0 / np.array([float(r["averageDryMass (units.fg)"]) for r in rows]))
            dry_fg = 1.0 / (fit.slope * tau_min + fit.intercept)
            chrom_fg = float(mass.chromosome_sequence_mass.asNumber(u.fg))
            copies = 1 + sum(m * max(0.0, C + D - m * tau_min) / C for m in (1, 2, 4))
            rec.update(kind="from the genome's mass and the C and D periods", rebuilt=float(chrom_fg * copies / dry_fg),
                       dna={"chromosome_fg": chrom_fg, "c_min": C, "d_min": D, "copies": float(copies), "dry_mass_fg": float(dry_fg)},
                       note="the table's DNA column isn't used: DNA mass is the chromosome's mass times the copies "
                            "the C and D periods imply at this doubling time, over the average dry mass")
            rec["consistent"] = rec["model"] is not None and _close(rec["rebuilt"], rec["model"], rel=1e-6)
        else:
            rec.update(kind="spline through the table at the doubling time", at_tau=raw[k], sum_before=total,
                       rebuilt=raw[k] / total,
                       starts=[f"raw:dry_mass_composition[{dict(MASS_PARTS)[k]}]"])   # its column, as the code reads it
            rec["consistent"] = rec["model"] is not None and _close(rec["rebuilt"], rec["model"], rel=1e-9)
        out.append(rec)
    return out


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
    for cid, rec in rna_expression(src, sim_data).items():
        cistrons.setdefault(cid, {})["expression"] = rec
    # measured TF fold changes ParCa kept (per cistron RNA id), by gene symbol
    tf_used = getattr(sim_data, "tf_to_fold_change", {}) or {}
    cis_sym = {c["id"]: sym_of.get(c["gene_id"]) for c in reg["cistrons"]}
    # the names a fold-change row's Target can have, as simulation_data.py reads them: a gene's symbol, then the names
    # translation_efficiency.tsv gives its genes (older symbols: yhjJ for bipP), a later one replacing an earlier
    gene_of_name = {str(g.get("symbol")): str(g["id"]) for g in src.table("genes") if g.get("symbol")}
    gene_of_name.update({str(r["name"]): str(r["geneId"]) for r in src.table("translation_efficiency")
                         if r.get("geneId") not in (None, "#N/A") and r.get("name")})
    names_of_gene: dict = {}
    for n, g in gene_of_name.items():
        names_of_gene.setdefault(g, []).append(n)
    cis_names = {c["id"]: names_of_gene.get(str(c["gene_id"]), []) for c in reg["cistrons"]}
    ppgpp_used = {}
    for rna, fc in zip(getattr(tr, "ppgpp_regulated_genes", []), getattr(tr, "ppgpp_fold_changes", [])):
        s = cis_sym.get(str(rna))
        if s:
            ppgpp_used[s] = float(fc)
    ppgpp_rebuilt = {cis_sym.get(rna): g for rna, g in ppgpp_expected(src, sim_data).items() if cis_sym.get(rna)}
    tus = {}
    for u, t in enumerate(reg["tus"]):
        syms = [cis_sym.get(reg["cistrons"][c]["id"]) for c in t["cistrons"]]
        syms = [s for s in syms if s]
        entry = {}
        if t["tfs"]:
            entry["tfs"] = {}
            for x in t["tfs"]:
                tf = reg["tfs"][x["tf"]]
                names = [n for c in t["cistrons"] for n in cis_names.get(reg["cistrons"][c]["id"], [])]
                used = {n: v for k, v in (tf_used.get(tf["id"]) or {}).items() for n in cis_names.get(k, [])}
                entry["tfs"][tf["id"]] = tf_fold(src, tf["gene"], names, x["fold_bound"], used)
        if t["ppgpp_fold"] is not None and any(s in ppgpp_used for s in syms):
            entry["ppgpp"] = ppgpp(src, syms, t["ppgpp_fold"], ppgpp_used, ppgpp_rebuilt)
        if entry:
            tus[str(u)] = entry
    return {"monomers": monomers, "cistrons": cistrons, "tus": tus,
            "kinetics": kinetics(src, sim_data), "binding": binding_rates(src, sim_data),
            # where ParCa fits a value no data file gives (a link to the line of its code)
            "fits": {"basal_prob": code_ref("v2ecoli/processes/parca/steps/step_07_adjust_promoters.py",
                                            "transcription_regulation.basal_prob = basal_prob"),
                     "attenuation": code_ref("v2ecoli/processes/parca/reconstruction/ecoli/dataclasses/process/transcription.py",
                                             "self.attenuation_basal_prob_adjustments ="),
                     "ppgpp": code_ref("v2ecoli/processes/parca/reconstruction/ecoli/dataclasses/process/transcription.py",
                                       "def set_ppgpp_expression")},
            "reactions": reaction_sources(src, sim_data),
            "parameters": parameters(src, sim_data), "growth_rate": growth_rate_table(src),
            "metabolite_targets": metabolite_targets(src, sim_data),
            "stoichiometry": complex_stoichiometry(src, sim_data),
            "mass_fractions": mass_fractions(src, sim_data),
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
    rev_med = float(np.median([float(r["reverse_rate"]) for r in rows.values()])) if rows else None
    # step 7 (promoter_fitting.fitLigandConcentrations) refits the reverse rate of each one-component
    # TF's ligand binding, so the TF is bound as often as the promoter fit needs
    tr_reg = sim_data.process.transcription_regulation
    refit_bound = {f"{tr_reg.active_to_bound[tf]}[c]" for tf, kind in (getattr(tr_reg, "tf_to_tf_type", {}) or {}).items()
                   if kind == "1CS" and tf in (getattr(tr_reg, "active_to_bound", {}) or {})}
    for j, rid in enumerate(map(str, eq.rxn_ids)):
        col = S[:, j]
        reac = [names[i] for i in np.flatnonzero(col < 0)]
        prod = [names[i] for i in np.flatnonzero(col > 0)]
        row = rows.get(rid)
        kf, kr = float(eq.rates_fwd[j]), float(eq.rates_rev[j])
        out[rid] = _rate_record(kf, kr, reac, prod,
                                "integrated over each step" if mask[j] else "solved to equilibrium each step")
        out[rid]["source"] = src.ref("equilibrium_reaction_rates", row["_line"] if row else None)
        if row is None:
            out[rid]["note"] = f"not in the file; ParCa uses the median rates (forward {fwd_med:g})"
        out[rid]["integrated"] = bool(mask[j])
        # rebuilt: the file's rates, else the file's medians; then step 7's refit, if it applies
        ef = float(row["forward_rate"]) if row else fwd_med
        er = float(row["reverse_rate"]) if row else rev_med
        out[rid].update(what="binding rates", id=rid, file_kf=ef, file_kr=er, model=kf)
        fwd_ok = _close(ef, kf, rel=1e-9)
        if fwd_ok and _close(er, kr, rel=1e-9):
            out[rid]["consistent"] = True
        elif fwd_ok and any(p in refit_bound for p in prod):
            out[rid]["consistent"] = None
            out[rid]["refit"] = {"step": 7, "file_K": er / ef if ef else None,
                                 "why": "step 7 refits a one-component TF's ligand binding (fitLigandConcentrations): "
                                        "k_rev is set so the TF is bound as often as the fitted promoter data needs"}
        else:
            out[rid]["consistent"] = False
    tcs = sim_data.process.two_component_system
    tmpl = src.table("two_component_system_templates")
    St = tcs.stoich_matrix()
    St = St.toarray() if hasattr(St, "toarray") else np.asarray(St)
    tnames = [str(x) for x in tcs.molecule_names]
    for j, rid in enumerate(map(str, tcs.rxn_ids)):
        orient, step = rid.split("-", 1)[0], rid.rsplit("-", 1)[-1]
        # the model names a reaction by filling in its template (two_component_system.get_reaction_name):
        # HK -> the histidine kinase, LIGAND -> the ligand, so "-BOUND-" marks the ligand-bound template
        bound = "-BOUND-" in rid
        row = next((r for r in tmpl if str(r.get("id", "")).startswith(orient + "-")
                    and str(r.get("id", "")).endswith("-" + step)
                    and ("-LIGAND-BOUND-" in str(r.get("id", ""))) == bound), None)
        col = St[:, j]
        out[rid] = _rate_record(float(tcs.rates_fwd[j]), float(tcs.rates_rev[j]),
                                [tnames[i] for i in np.flatnonzero(col < 0)],
                                [tnames[i] for i in np.flatnonzero(col > 0)], "integrated over each step")
        out[rid]["source"] = src.ref("two_component_system_templates", row["_line"] if row else None)
        if row is not None:
            out[rid]["template"] = row.get("id")
        out[rid].update(what="binding rates", id=rid, model=float(tcs.rates_fwd[j]),
                        file_kf=float(row["forward_rate"]) if row else None, file_kr=float(row["reverse_rate"]) if row else None)
        out[rid]["consistent"] = bool(row) and _close(float(row["forward_rate"]), float(tcs.rates_fwd[j]), rel=1e-9) \
            and _close(float(row["reverse_rate"]), float(tcs.rates_rev[j]), rel=1e-9)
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
    proc = getattr(sim_data, "process", None)          # then each process' part: a number one process keeps for itself
    homes += [(f"process.{k}", v) for k, v in sorted(vars(proc).items())] if proc is not None and hasattr(proc, "__dict__") else []

    def find(name):
        """Where ``name`` is on sim_data: an attribute of one of its parts, as written or without the leading underscore
        ParCa's tables give some names, or a key of a dict of named numbers a part keeps (``new_gene_expression_baselines``)."""
        for label, home in homes:
            if home is None:
                continue
            for n in dict.fromkeys((name, name.lstrip("_"))):
                if hasattr(home, n):
                    return getattr(home, n), f"sim_data.{label}.{n}"
        for label, home in homes:
            for k, d in sorted((vars(home) if hasattr(home, "__dict__") else {}).items()):
                if isinstance(d, dict) and name in d:
                    return d[name], f"sim_data.{label}.{k}[{name!r}]"
        return None, None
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
            v, at = find(name)
            if at is not None:
                try:
                    model = float(v.asNumber(u)) if (u is not None and hasattr(v, "asNumber")) else \
                        float(v.asNumber()) if hasattr(v, "asNumber") else float(v)
                    where = at
                except Exception:
                    model = None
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



_METABOLISM_PY = "v2ecoli/processes/parca/reconstruction/ecoli/dataclasses/process/metabolism.py"


def _metabolism_source() -> "Path | None":
    """ParCa's metabolism code for the model the builders run on: v2ecoli's ParCa when the model's folder
    holds it, else the ParCa package the model's environment has (vEcoli's own, ``reconstruction``, in a
    checkout of it or installed); None when neither is there."""
    own = _REPO_ROOT / _METABOLISM_PY
    if own.exists():
        return own
    import importlib.util
    try:
        spec = importlib.util.find_spec("reconstruction.ecoli.dataclasses.process.metabolism")
    except (ImportError, ValueError):
        spec = None
    return Path(spec.origin) if spec is not None and spec.origin else None


def _target_studies() -> tuple[list, dict]:
    """The studies ParCa averages for a target and the ones it leaves out per metabolite, with the
    reason the code gives (the comment on each line), read from the ParCa code itself. None of either
    when the model's ParCa code cannot be found (the page then lists no studies, rather than another's)."""
    import ast
    import io
    import tokenize
    path = _metabolism_source()
    if path is None:
        return [], {}
    text = path.read_text(encoding="utf-8")
    comments = {}
    for tok in tokenize.generate_tokens(io.StringIO(text).readline):
        if tok.type == tokenize.COMMENT:
            comments[tok.start[0]] = tok.string.lstrip("# ").strip()
    studies, excluded = [], {}
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name == "concentration_sources" and isinstance(node.value, ast.List):
                studies = [ast.literal_eval(e) for e in node.value.elts]
            elif name == "excluded" and isinstance(node.value, ast.Dict) and not excluded:
                for k, v in zip(node.value.keys, node.value.values):
                    excluded[ast.literal_eval(k)] = {ast.literal_eval(e): comments.get(e.lineno, "")
                                                     for e in getattr(v, "elts", [])}
    return studies, excluded


def metabolite_targets(src: Sources, sim_data) -> list:
    """FBA's homeostatic target concentrations (sim_data.process.metabolism.conc_dict, mol/L, in
    minimal medium) and the route each one takes there, rebuilt from the data the way ParCa builds
    it (Metabolism._build_biomass, ConcentrationUpdates.concentrations_based_on_nutrients):

    measured   the mean of the studies in ``concentration_sources`` (less ``excluded``) in
               metabolite_concentrations.tsv (rows removed / added by the _removed / _added files)
    rule       CYS and selenocysteine: the smallest measured amino acid; dGTP: the smallest dNTP;
               H+: from the pH; PPi and Pi: the PPi constant
    biomass    a biomass component at the doubling time (mass_fractions/*.tsv)
    then       the medium: a relative change, or an amount set because the medium supplies it;
               a linked metabolite follows its lead at a fixed ratio

    ``consistent`` says whether that rebuild gives the model's value."""
    from v2ecoli.processes.parca.wholecell.utils import units as U
    m = sim_data.process.metabolism
    cu = m.concentration_updates
    molar = U.mol / U.L
    studies, excluded = _target_studies()
    code = code_ref(_METABOLISM_PY, "concentration_sources = [")
    if code:
        code["where"] = "v2ecoli ParCa"

    # metabolite_concentrations as ParCa sees it: removed rows dropped, added rows appended
    removed = {r.get("Metabolite") for r in src.table("metabolite_concentrations_removed")}
    rows = {}
    for key in ("metabolite_concentrations", "metabolite_concentrations_added"):
        for r in src.table(key):
            if key == "metabolite_concentrations" and r.get("Metabolite") in removed:
                continue
            rows[str(r.get("Metabolite"))] = (key, r)

    def col(study):
        return f"{study} (units.mol/units.L)"

    def measured_mean(b):
        hit = rows.get(b)
        if not hit:
            return None
        r = hit[1]
        used, left = [], []
        for st in studies:
            x = r.get(col(st))
            if not isinstance(x, (int, float)) or x != x:
                continue
            name = st.replace(" Concentration", "")
            if b in excluded.get(st, {}):
                left.append({"study": name, "value": float(x), "reason": excluded[st][b]})
            else:
                used.append({"study": name, "value": float(x)})
        mean = float(np.mean([u["value"] for u in used])) if used else None
        return {"mean": mean, "averaged": used, "excluded": left, "source": src.ref(hit[0], r["_line"]),
                "all": {k.split(" Concentration")[0]: float(v) for k, v in r.items()
                        if k.endswith("(units.mol/units.L)") and isinstance(v, (int, float)) and v == v}}

    # the biomass components, by group, with their file rows
    biomass = {}
    try:
        bio = sim_data.mass.getBiomassAsConcentrations(sim_data.doubling_time)
    except Exception:                    # noqa: BLE001 -- no biomass route known: left out
        bio = {}
    for group in ("glycogen", "murein", "LPS", "lipid", "ion", "soluble"):
        key = f"mass_fractions__{group}_fractions"
        try:
            for r in src.table(key):
                biomass[str(r.get("metaboliteId"))] = (group, key, r)
        except Exception:                # noqa: BLE001 -- a group without a file
            continue

    aa = [x for x in sim_data.amino_acid_code_to_id_ordered.values()]
    dntps = list(sim_data.molecule_groups.dntps)
    proton, ppi = sim_data.molecule_ids.proton, sim_data.molecule_ids.ppi
    imports = cu.exchange_fluxes.get("minimal", set())
    rel = (cu.relative_changes or {}).get("minimal", {})

    def default_route(sp):
        """The value before the medium, and how ParCa got it."""
        b = sp.rsplit("[", 1)[0]
        if sp in bio and sp in biomass:
            group, key, r = biomass[sp]
            return float(bio[sp].asNumber(molar)), {
                "route": "biomass", "label": f"biomass component ({group})",
                "how": f"{num_txt(r.get('massFraction'))} of the cell's {group} mass at a {sim_data.doubling_time.asNumber(U.min):g} min doubling time, as a concentration",
                "source": src.ref(key, r["_line"])}
        if sp == "WATER[c]" and sp in bio:
            wr = next((r for r in src.table("mass_parameters") if r.get("name") == "cell_water_mass_fraction"), None)
            return float(bio[sp].asNumber(molar)), {
                "route": "biomass", "label": "the cell's water content",
                "how": f"the cell's water ({num_txt((wr or {}).get('value'))} of its mass) at a {sim_data.doubling_time.asNumber(U.min):g} min doubling time, as a concentration",
                "source": src.ref("mass_parameters", wr["_line"]) if wr else None}
        if sp in ("CYS[c]", "L-SELENOCYSTEINE[c]") or sp == "DGTP[c]":
            pool = aa if sp != "DGTP[c]" else dntps
            vals = {x: measured_mean(x.rsplit("[", 1)[0]) for x in pool if x not in ("CYS[c]", "L-SELENOCYSTEINE[c]", "DGTP[c]")}
            vals = {x: v["mean"] for x, v in vals.items() if v and v["mean"] is not None}
            if not vals:
                return None, {"route": "rule", "label": "set by a rule"}
            low = min(vals, key=vals.get)
            what = "amino acid" if sp != "DGTP[c]" else "dNTP"
            return vals[low], {"route": "rule", "label": f"the smallest measured {what}",
                               "how": f"set to the smallest measured {what} target, {low}", "from": low, "source": code}
        if sp == proton:
            return 10 ** (-float(sim_data.constants.pH)), {"route": "rule", "label": "from the pH",
                                                           "how": f"10^−pH, pH {sim_data.constants.pH:g}", "source": code}
        if sp in (ppi, "Pi[c]"):
            return float(sim_data.constants.ppi_concentration.asNumber(molar)), {
                "route": "rule", "label": "the PPi constant", "how": "set to the PPi concentration constant (Pi gets the same value)",
                "source": code}
        mm = measured_mean(b)
        if mm and mm["mean"] is not None:
            names = [u["study"] for u in mm["averaged"]]
            return mm["mean"], {"route": "measured",
                                "label": f"mean of {', '.join(names)}" if len(names) > 1 else f"{names[0]}'s measurement",
                                "how": "the mean of the studies ParCa uses" if len(names) > 1 else "the one study ParCa uses that measured it",
                                "averaged": mm["averaged"], "excluded": mm["excluded"], "measured": mm["all"],
                                "source": mm["source"]}
        return None, {"route": "unknown", "label": "not found in the data"}

    out = []
    for sp, v in (getattr(m, "conc_dict", {}) or {}).items():
        try:
            val = float(v.asNumber(molar)) if hasattr(v, "asNumber") else float(v)
        except Exception:                # noqa: BLE001 -- not a concentration
            continue
        base, rec = default_route(str(sp))
        expect, steps = base, []
        # the medium (concentrations_based_on_nutrients, minimal): a relative change, then set amounts
        if sp in rel and expect is not None:
            expect *= float(rel[sp])
            steps.append(f"× {float(rel[sp]):g} in this medium (relative_metabolite_concentrations)")
        sf = cu.molecule_scale_factors
        if sp in cu.molecule_set_amounts and (
                (sp in imports and (sp[:-3] + "[c]" not in sf or sp == "L-SELENOCYSTEINE[c]"))
                or (sp in sf and sp[:-3] + "[p]" in imports)):
            amt = float(cu.molecule_set_amounts[sp].asNumber(molar))
            if sp in sf:
                steps.append(f"× {sf[sp]:g} because the medium supplies it")
                rec.setdefault("source", code)
            else:
                steps.append(f"set to {amt * 1e3:g} mM because the medium supplies it")
                if base is None:
                    rec = {"route": "medium", "label": "set by the medium", "source": code}
            expect = amt
        link = cu.linked_metabolites.get(sp)
        if link:
            lead = cu.concentrations_based_on_nutrients("minimal")[link["lead"]].asNumber(molar)
            expect = float(lead) * float(link["ratio"])
            lr = next((r for r in src.table("linked_metabolites") if r.get("Linked metabolite") == sp), None)
            rec["linked"] = {"lead": link["lead"], "ratio": float(link["ratio"]), "note": (lr or {}).get("_notes"),
                             "source": src.ref("linked_metabolites", lr["_line"]) if lr else None}
            steps.append(f"kept at {float(link['ratio']):.3g} × {link['lead']} (linked)")
        rec.update({"what": "metabolite target", "species": str(sp), "id": str(sp).rsplit("[", 1)[0],
                    "value": val, "model": val, "unit": "M", "default": base, "medium_steps": steps,
                    "consistent": None if expect is None else _close(expect, val, rel=1e-6)})
        # what the running cell does with it each tick (Metabolism.update)
        if rec["route"] == "biomass":
            rec["run"] = "Each tick, metabolism recomputes the biomass targets from the doubling time (or from the RNA/protein ratio when ppGpp is not a target), so this one moves with growth."
        elif str(sp) in aa and str(sp) != "L-SELENOCYSTEINE[c]":
            rec["run"] = "With tRNA charging on (the default), metabolism replaces this target at the first tick with the cell's own count and then moves it each tick by the net amino acid made or used; the value here is the starting point."
        elif link:
            rec["run"] = f"Each tick it follows {link['lead']}'s target at the same ratio."
        out.append(rec)
    return out


def num_txt(x) -> str:
    try:
        return f"{float(x):.3g}"
    except (TypeError, ValueError):
        return str(x)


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
    # the charging constants (transcription.py): a synthetase's Km is the mean of metabolism_kinetics.tsv's rows for it,
    # or the scalar default when there are none; RelA's KD and SpoT's KI are a scalar times the amino acid's tRNA share
    scalar_line = {str(r.get("name")): r["_line"] for r in _safe_table(src, "parameters")}
    scalar = lambda n: src.ref("parameters", scalar_line[n]) if n in scalar_line else None  # noqa: E731
    default_trna = _num(sim_data.constants.Km_synthetase_uncharged_trna.asNumber(umol)) \
        if hasattr(sim_data.constants, "Km_synthetase_uncharged_trna") else None
    kinetics_file = src.ref("metabolism_kinetics") if _safe_table(src, "metabolism_kinetics") else None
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
            "trna_km_default": bool(trna_km is not None and default_trna is not None
                                    and _close(float(trna_km[i]), default_trna, rel=1e-9)),
            "kms_file": kinetics_file,
            "default_sources": {"synthetase_km": scalar("Km_synthetase_amino_acid"),
                                "trna_km": scalar("Km_synthetase_uncharged_trna"),
                                "kd_rela": scalar("KD_RelA_ribosome"), "ki_spot": scalar("KI_SpoT_ppGpp_degradation")},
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
