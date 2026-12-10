"""Provenance holds for any value of ParCa's step-2 adjustments, 0 included.

ParCa (step 2, ``step_02_input_adjustments``) applies four per-molecule adjustments; the Explorer
rebuilds each affected value from the input files and checks it against the model's:

* protein / RNA degradation rates (``adjust_protein_deg_rates`` / ``adjust_rna_deg_rates``): the rate
  is multiplied, so the half-life is divided, and 0 removes degradation;
* translation efficiencies (``adjust_translation_efficiencies``): multiplied;
* RNA expression (``adjust_rna_expression``): multiplied on the transcription units, after the
  per-cistron expression the Explorer checks against the RNA-seq rows.

These tests build the model side the way ParCa and the Explorer's index do and check the rebuild
agrees for every adjustment, and still flags a wrong model value. No ParCa cache needed: the input
files are a small synthetic set (``SyntheticSources``).
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from viva_wholecell_explorer_builders.v2ecoli import provenance as pv
from viva_wholecell_explorer_builders.v2ecoli.regulation import _half_life_min

# A non-monotone set of file half-lives (min) and adjustments, so no test passes by
# an ordering accident: 0 removes degradation, the rest scale it down and up.
FILE_HALF_LIVES = {"MEASURED-A": 37.0, "MEASURED-B": 2.5, "MEASURED-C": 610.0}
N_END_HALF_LIVES = {"M": 600.0, "R": 2.0, "L": 120.0}
ADJUSTMENTS = (0.0, 0.35, 7.0, 1.6)
SECONDS_PER_MIN = 60.0


class SyntheticSources:
    """The two methods provenance reads: ``table(key)`` rows and ``ref(key, line)``."""

    def __init__(self, tables: dict):
        self._tables = {k: [dict(r, _line=i + 2) for i, r in enumerate(rows)] for k, rows in tables.items()}

    def table(self, key):
        return self._tables.get(key, [])

    def ref(self, key, line=None):
        return {"file": key, "line": line}


def model_half_life(file_min: float, factor: float):
    """The model's half-life (min) for a file value and adjustment, as ParCa makes the
    rate and the Explorer's index reads it back."""
    rate_per_s = math.log(2) / (file_min * SECONDS_PER_MIN) * factor
    return _half_life_min(rate_per_s)


def protein_sources(monomer, full_id, factor, *, measured=True):
    tables = {
        "protein_half_lives_n_end_rule": [{"aa_code": aa, "half life (units.min)": hl}
                                          for aa, hl in N_END_HALF_LIVES.items()],
        "adjustments__protein_deg_rates_adjustments": [{"name": full_id, "value": factor}],
    }
    if measured:
        tables["protein_half_lives_measured"] = [{"id": m, "half life (units.min)": hl}
                                                 for m, hl in FILE_HALF_LIVES.items()]
    return SyntheticSources(tables)


@pytest.mark.parametrize("factor", ADJUSTMENTS)
@pytest.mark.parametrize("monomer", sorted(FILE_HALF_LIVES))
def test_measured_protein_half_life_matches_the_model_for_any_adjustment(monomer, factor):
    full_id = f"{monomer}[c]"
    model = model_half_life(FILE_HALF_LIVES[monomer], factor)
    rec = pv.protein_half_life(protein_sources(monomer, full_id, factor), monomer, full_id, model)
    assert rec["consistent"] is True, rec
    assert rec["adjustment"]["value"] == factor


@pytest.mark.parametrize("factor", ADJUSTMENTS)
@pytest.mark.parametrize("residue", sorted(N_END_HALF_LIVES))
def test_n_end_rule_protein_half_life_matches_the_model_for_any_adjustment(residue, factor):
    full_id = "UNMEASURED[c]"
    model = model_half_life(N_END_HALF_LIVES[residue], factor)
    rec = pv.protein_half_life(protein_sources("UNMEASURED", full_id, factor, measured=False),
                               "UNMEASURED", full_id, model)
    assert rec["consistent"] is True, rec
    if factor:
        assert rec["note"].endswith(residue), rec          # the residue is read off the model value
    else:
        assert rec["raw"] is None, rec                     # any residue gives no degradation


@pytest.mark.parametrize("factor", ADJUSTMENTS)
@pytest.mark.parametrize("gene", sorted(FILE_HALF_LIVES))
def test_mrna_half_life_matches_the_model_for_any_adjustment(gene, factor):
    cistron = f"{gene}_RNA"
    src = SyntheticSources({
        "rna_half_lives": [{"id": g, "half_life (units.min)": hl} for g, hl in FILE_HALF_LIVES.items()],
        "adjustments__rna_deg_rates_adjustments": [{"name": cistron, "value": factor}],
    })
    average = sum(FILE_HALF_LIVES.values()) / len(FILE_HALF_LIVES)
    model = model_half_life(FILE_HALF_LIVES[gene], factor)
    rec = pv.mrna_half_life(src, gene, cistron, model, average)
    assert rec["consistent"] is True, rec


def test_a_wrong_model_value_is_still_flagged():
    """Handling 0 must not hide a real mismatch, in either direction."""
    monomer, full_id = "MEASURED-A", "MEASURED-A[c]"
    hl = FILE_HALF_LIVES[monomer]
    scaled = ADJUSTMENTS[1]
    # adjustment 0, but the model still degrades the protein
    rec = pv.protein_half_life(protein_sources(monomer, full_id, 0.0), monomer, full_id,
                               model_half_life(hl, scaled))
    assert rec["consistent"] is False, rec
    # a non-zero adjustment, but the model does not degrade it
    rec = pv.protein_half_life(protein_sources(monomer, full_id, scaled), monomer, full_id, None)
    assert rec["consistent"] is False, rec
    # a non-zero adjustment, the model degrades it at another rate
    rec = pv.protein_half_life(protein_sources(monomer, full_id, scaled), monomer, full_id,
                               model_half_life(hl, ADJUSTMENTS[2]))
    assert rec["consistent"] is False, rec


# --- translation efficiency: multiplied by its adjustment, then averaged within balanced groups ----

TE_FILE = {"GENE-A": 1.7, "GENE-B": 0.21, "GENE-C": 3.4}       # geneId -> translationEfficiency
TE_MEAN = sum(TE_FILE.values()) / len(TE_FILE)


def te_sources(monomer, full_id, factor, *, balanced=()):
    return SyntheticSources({
        "translation_efficiency": [{"geneId": g, "translationEfficiency": te} for g, te in TE_FILE.items()],
        "adjustments__translation_efficiencies_adjustments": [{"name": full_id, "value": factor}],
        "adjustments__balanced_translation_efficiencies": [{"proteins": list(balanced)}] if balanced else [],
    })


@pytest.mark.parametrize("factor", ADJUSTMENTS)
@pytest.mark.parametrize("gene", sorted(TE_FILE) + ["GENE-UNLISTED"])
def test_translation_efficiency_matches_the_model_for_any_adjustment(gene, factor):
    """A listed gene's file value, or the mean for an unlisted one, times the adjustment."""
    monomer, full_id = f"{gene}-MONOMER", f"{gene}-MONOMER[c]"
    model = TE_FILE.get(gene, TE_MEAN) * factor                # adjust_translation_efficiencies
    rec = pv.translation_efficiency(te_sources(monomer, full_id, factor), gene, monomer, full_id, model, TE_MEAN)
    assert rec["consistent"] is True, rec
    assert rec["adjustment"]["value"] == factor


@pytest.mark.parametrize("factor", ADJUSTMENTS)
def test_a_balanced_translation_efficiency_is_not_judged_from_one_row(factor):
    """Averaged over its group, a protein's efficiency is not reproducible from its own row, whatever
    its adjustment: the rebuild says so (None) rather than calling it a mismatch."""
    gene = sorted(TE_FILE)[1]
    monomer, full_id = f"{gene}-MONOMER", f"{gene}-MONOMER[c]"
    rec = pv.translation_efficiency(te_sources(monomer, full_id, factor, balanced=[monomer, "OTHER-MONOMER"]),
                                    gene, monomer, full_id, TE_MEAN, TE_MEAN)
    assert rec["consistent"] is None and rec["balanced"]["n"] == 2, rec


def test_a_wrong_translation_efficiency_is_still_flagged():
    gene = sorted(TE_FILE)[0]
    monomer, full_id = f"{gene}-MONOMER", f"{gene}-MONOMER[c]"
    for factor, other in ((0.0, ADJUSTMENTS[1]), (ADJUSTMENTS[2], 0.0)):
        rec = pv.translation_efficiency(te_sources(monomer, full_id, factor), gene, monomer, full_id,
                                        TE_FILE[gene] * other, TE_MEAN)
        assert rec["consistent"] is False, (factor, other, rec)


# --- RNA expression: the per-cistron value comes from RNA-seq; the adjustment acts on the units ----

CONDITION = "M9 Glucose minus AAs"
SEQ_KEY = "rna_seq_data__rnaseq_rsem_tpm_mean"
# gene -> TPM; GENE-Z is in the data at zero, GENE-ABSENT has no row (both start at zero in ParCa)
TPM = {"GENE-P": 12.0, "GENE-Q": 0.4, "GENE-R": 230.0, "GENE-S": 7.5, "GENE-Z": 0.0}
GENES = sorted(TPM) + ["GENE-ABSENT"]


def expression_case(factors: dict):
    """Synthetic input rows and a sim_data whose expression is what ParCa makes of them: each
    cistron's basal expression its TPM over the sum (``resolve_basal_seq_data``); each cistron on
    its own unit, whose expression is the cistron's times its adjustment (``adjust_rna_expression``)."""
    from types import SimpleNamespace as NS
    cistrons = [f"{g}_RNA" for g in GENES]
    tpm = np.array([TPM.get(g, 0.0) for g in GENES])
    ce = tpm / tpm.sum()
    tu = np.array([ce[i] * factors.get(c, 1.0) for i, c in enumerate(cistrons)])
    flags = np.ones(len(cistrons), dtype=bool)
    tr = NS(cistron_data={"id": np.array(cistrons), "is_mRNA": flags, "is_rRNA": ~flags, "is_tRNA": ~flags},
            cistron_expression={"basal": ce}, fit_cistron_expression={},
            rna_data={"id": np.array([f"TU-{c}[c]" for c in cistrons])},
            rna_expression={"basal": tu}, rna_synth_prob={"basal": tu / max(tu.sum(), 1e-300)},
            cistron_id_to_rna_indexes=lambda c: [cistrons.index(c)])
    sim_data = NS(process=NS(transcription=tr, transcription_regulation=NS(basal_prob=None)),
                  rnaseq_provenance={})
    src = SyntheticSources({
        SEQ_KEY: [{"Gene": g, CONDITION: t} for g, t in TPM.items()],
        "genes": [{"id": g, "rna_ids": [f"{g}_RNA"]} for g in GENES],
        "adjustments__rna_expression_adjustments": [{"name": c, "value": f} for c, f in factors.items()],
    })
    return src, sim_data, dict(zip(cistrons, tu))


@pytest.mark.parametrize("factor", ADJUSTMENTS)
def test_rna_expression_matches_the_model_for_any_adjustment(factor):
    """Adjusting one measured cistron (0 switches its unit off) leaves every cistron's rebuild
    consistent: the adjustment acts on the units, after the per-cistron value checked here."""
    target = "GENE-R_RNA"
    src, sim_data, tu = expression_case({target: factor})
    recs = pv.rna_expression(src, sim_data)
    assert set(recs) == {f"{g}_RNA" for g in GENES}
    for c, rec in recs.items():
        assert rec["consistent"] is True, (c, rec)
        assert rec["tus"][0]["expression"] == pytest.approx(tu[c]), (c, rec)
    assert recs[target]["adjustment"]["value"] == factor


def test_a_wrong_rna_expression_is_still_flagged():
    src, sim_data, _ = expression_case({"GENE-R_RNA": 0.0})
    ce = sim_data.process.transcription.cistron_expression["basal"]
    wrong = GENES.index("GENE-Q")
    ce[wrong] *= ADJUSTMENTS[2]
    recs = pv.rna_expression(src, sim_data)
    assert recs["GENE-Q_RNA"]["consistent"] is False, recs["GENE-Q_RNA"]
