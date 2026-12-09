"""Why a measurement reads zero all run, where that rests on a setting of this model's code.

Each reason names a feature or an output that is off by default; each has a check of that setting
(PREMISES), run here with the model's own code. A reason is given only while its check holds: a
branch that turns attenuation on by default gives no "attenuation is off" reason. Built into the
process catalog's view (``zero_reasons``); the viewer shows one only when a run's values are in
fact all zero.
"""
from __future__ import annotations

import inspect

# Why a field reads 0 (or an empty list) all run, where that rests on a setting: a feature or an
# output that is off by default. Shown in place of "constant 0" only when the run's values are in
# fact all zero/empty. Only settings: a claim about what the model does, or why, goes stale when
# the model changes and is the reader's to draw from the run.
_DNAA = ("written by steps not in this model",
         "Written by the DnaA-box binding steps, which are not in this model's step order "
         "(composites/ecoli_baseline.py FLOW_ORDER). A run with those steps fills it.")
_LIK = ("zero unless initiation runs in Poisson mode",
        "Computed only when transcript or polypeptide initiation runs in Poisson mode "
        "(pdmp_initiation_mode); the default is not Poisson.")
# (name, pattern on the column, short reason, the setting behind it). Every name has a check of its
# setting below (PREMISES), run with the model's own code: a reason is given only while it holds.
ZERO_WHY = [
    ("supercoiling", r"__unique_molecule_counts__chromosomal_segment$", "none: supercoiling is off",
     "Chromosomal segments are made only by the optional supercoiling model, off by default "
     "(superhelical_density=False)."),
    ("dnaa_steps", r"^listeners__dnaA_binding__", *_DNAA),
    ("dnaa_steps", r"^listeners__replication_data__(chromosomal_high_bound|oriC_(high|low)|promoter_high)_", *_DNAA),
    ("dnaa_steps", r"^listeners__replication_data__dnaa_box_bound_form$", *_DNAA),
    ("attenuation", r"^listeners__transcript_elongation_listener__(attenuation_probability|counts_attenuated)$",
     "tRNA attenuation is off (an optional feature)",
     "tRNA attenuation is an optional feature, off by default (composites/ecoli_baseline.py "
     "DEFAULT_FEATURES). With it off, transcript elongation writes zeros."),
    ("poisson", r"__log_likelihood$", *_LIK),
    ("poisson", r"^listeners__likelihood__", *_LIK),
    ("debug_matrix", r"^listeners__rna_synth_prob__n_bound_TF_per_TU$", "off: a heavy debug matrix",
     "Bound copies of each transcription factor on each transcription unit (about 900 KB a tick). Off by "
     "default; tf_binding's emit_n_bound_TF_per_TU turns it on."),
    ("from_debug_matrix", r"^listeners__rna_synth_prob__n_bound_TF_per_cistron$", "needs the debug matrix (off)",
     "Computed from n_bound_TF_per_TU, which tf_binding's emit_n_bound_TF_per_TU (off by default) turns on."),
    ("per_rna_off", r"^listeners__rna_degradation_listener__count_rna_degraded$",
     "off: per-RNA counts (about 50 KB a tick)",
     "Copies of each RNA degraded per tick. Off by default; RNA degradation's "
     "emit_per_rna_degradation_counts turns it on."),
]


# --- each reason's setting, checked with the model's own code ---------------------------------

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


def applicable() -> dict:
    """{"reasons": [{name, pattern, short, detail}] whose setting holds in this code,
    "not_given": {name: why}} -- a reason whose check fails or cannot run is left out, and said so."""
    reasons, not_given = [], {}
    for name, pat, short, detail in ZERO_WHY:
        check = PREMISES.get(name)
        try:
            if check is None:
                raise LookupError("no check of its setting")
            check()
        except Exception as e:                # noqa: BLE001 -- the setting is not as the reason says
            not_given[name] = f"{type(e).__name__}: {e}"[:300]
            continue
        reasons.append({"name": name, "pattern": pat, "short": short, "detail": detail})
    return {"reasons": reasons, "not_given": not_given}
