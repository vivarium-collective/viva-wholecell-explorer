"""Each reason the Explorer gives for a measurement reading zero rests on a setting (a feature or an
output off by default); this checks each setting is still as the reason says (measurements.ZERO_WHY).

A reason is shown only when a run's values are all zero, so a fix that fills a field needs no
change here. What this catches is a reason going stale: supercoiling switched on, attenuation made
a default feature, the DnaA steps put in the baseline. Then the field's zero (if it still reads
zero) has some other cause, and the page would give the old one. If a check fails, update or
remove that entry in ZERO_WHY, and its check here.
"""
from __future__ import annotations

import inspect

import pytest

from ecoli_explorer.measurements import ZERO_WHY


def _supercoiling():
    from v2ecoli.library.sim_data import LoadSimData
    assert inspect.signature(LoadSimData.__init__).parameters["superhelical_density"].default is False


def _dnaa_steps():
    from v2ecoli.composites.ecoli_baseline import FLOW_ORDER
    dnaa = [s for s in FLOW_ORDER if "dnaa" in s.lower()]
    assert dnaa == [], f"DnaA steps are in the baseline model now: {dnaa}"


def _attenuation():
    from v2ecoli.composites.ecoli_baseline import DEFAULT_FEATURES
    assert "trna_attenuation" not in DEFAULT_FEATURES


def _poisson():
    from v2ecoli.composites.ecoli_baseline import _build_batch_document
    from v2ecoli.processes.polypeptide_initiation import PolypeptideInitiation
    from v2ecoli.processes.transcript_initiation import TranscriptInitiation
    for cls in (TranscriptInitiation, PolypeptideInitiation):
        assert cls.config_schema["pdmp_initiation_mode"]["_default"] != "poisson", cls.__name__
    params = inspect.signature(_build_batch_document).parameters
    for p in ("transcript_initiation_mode", "polypeptide_initiation_mode"):
        assert params[p].default != "poisson", p


def _debug_matrix():
    from v2ecoli.processes.tf_binding import TfBinding
    assert TfBinding.config_schema["emit_n_bound_TF_per_TU"]["_default"] is False


def _from_debug_matrix():
    _debug_matrix()
    from v2ecoli.steps.derivers.rna_synth_prob import RnaSynthProb
    assert 'states["rna_synth_prob"]["n_bound_TF_per_TU"]' in inspect.getsource(RnaSynthProb.update)


def _per_rna_off():
    from v2ecoli.processes.rna_degradation import RnaDegradation
    assert RnaDegradation.config_schema["emit_per_rna_degradation_counts"]["_default"] is False


PREMISES = {
    "supercoiling": _supercoiling, "dnaa_steps": _dnaa_steps, "attenuation": _attenuation,
    "poisson": _poisson, "debug_matrix": _debug_matrix, "from_debug_matrix": _from_debug_matrix,
    "per_rna_off": _per_rna_off,
}


def test_every_reason_has_a_premise_check():
    names = {name for name, *_ in ZERO_WHY}
    assert names == set(PREMISES), f"no check for {names - set(PREMISES)}; no reason for {set(PREMISES) - names}"


@pytest.mark.parametrize("name", sorted(PREMISES))
def test_the_reason_still_holds(name):
    PREMISES[name]()
