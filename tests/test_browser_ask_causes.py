"""What caused a change, as the chat may say it: only what a replay's record shows (changed_by: which
processes made and used a molecule over a window) or what the model's regulation says (regulated_by).
Synthetic record and model throughout; every expected value is computed from them here."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from viva_wholecell_explorer import ask, regulation

SPECIES = "SPECIES-A[c]"                       # made up
INITIAL = 10
TIMES = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
WRITERS = [{"label": "made-up process X", "path": "agents/0/proc_x"},
           {"label": "made-up process Y", "path": "agents/0/proc_y"}]
# (tick index, writer, delta): X makes and uses, Y only uses; not monotone
ROWS = [(0, 0, 5), (1, 1, -2), (1, 0, 3), (2, 1, -4), (3, 0, 6), (3, 1, -1), (4, 0, -3), (5, 1, -2), (5, 0, 4)]


def _replay():
    tick, writer, delta = (np.array(c) for c in zip(*ROWS))
    return SimpleNamespace(name="replay-x", meta={"generation": 1}, dir="/nowhere", species_index={SPECIES: 0},
                           offsets=np.array([0, len(ROWS)]), tick=tick, writer=writer, delta=delta,
                           times=TIMES, writers=WRITERS, initial=np.array([INITIAL]))


def expected(k0=0, k1=len(TIMES) - 1):
    """Per process made / used / net over ticks k0..k1, and the count before and after."""
    per = {}
    for t, w, d in ROWS:
        if k0 <= t <= k1:
            p = per.setdefault(WRITERS[w]["label"], [0, 0])
            p[0 if d > 0 else 1] += abs(d)
    before = INITIAL + sum(d for t, _, d in ROWS if t < k0)
    after = INITIAL + sum(d for t, _, d in ROWS if t <= k1)
    return per, before, after


def test_changed_by_totals_each_process_and_the_nets_add_up():
    s = ask.changed_by(_replay(), ask.Refs(None), f"bulk:{SPECIES}")
    per, before, after = expected()
    got = {r["process"]: [r["made"], r["used"]] for r in s["processes"]}
    assert got == per
    assert s["count_at_start"] == before and s["count_at_end"] == after and s["change"] == after - before
    assert s["accounts_for_change"] and sum(r["net"] for r in s["processes"]) == after - before
    assert s["cite"]["ref"].startswith("[ref:")


def test_changed_by_over_a_window():
    k0, k1 = 1, 3
    s = ask.changed_by(_replay(), ask.Refs(None), SPECIES, TIMES[k0], TIMES[k1])
    per, before, after = expected(k0, k1)
    assert {r["process"]: [r["made"], r["used"]] for r in s["processes"]} == per
    assert (s["count_at_start"], s["count_at_end"]) == (before, after) and s["ticks_in_window"] == k1 - k0 + 1


def test_changed_by_refuses_rather_than_guess():
    refs = ask.Refs(None)
    plain = SimpleNamespace(name="recorded:lin:1", meta={"generation": 1})          # a run's own output
    r = ask.changed_by(plain, refs, SPECIES, replays=["replay-x"])
    assert "replay" in r["refused"] and r["replays_of_this_generation"] == ["replay-x"]
    assert "not a molecule" in ask.changed_by(_replay(), refs, "NOPE[c]")["refused"]
    assert "window" in ask.changed_by(_replay(), refs, SPECIES, TIMES[3], TIMES[1])["refused"]
    late = TIMES[-1] + 1
    assert "no verified tick" in ask.changed_by(_replay(), refs, SPECIES, late, late + 1)["refused"]


def test_a_changed_by_answer_is_checked_against_the_record():
    refs, run = ask.Refs(None), _replay()
    s = ask.changed_by(run, refs, SPECIES)
    top, ref = s["processes"][0], s["cite"]["ref"]

    def recompute(rec):
        return ask.changed_by(run, refs, rec["column"], rec["t0"], rec["t1"])
    good = ask.check_answer(f"Process X made {top['made']} {ref} and it ended at {s['count_at_end']} {ref}.",
                            refs, recompute)
    wrong = top["made"] + sum(abs(d) for _, _, d in ROWS) + 1                    # not a value in the record
    bad = ask.check_answer(f"Process X made {wrong} {ref}.", refs, recompute)
    assert good["ok"] and good["matched"] == 2
    assert bad["mismatches"] == 1


def _model():
    """A made-up regulation table: one gene on one unit, an activator and a repressor acting on it."""
    up, down = 2.5, 0.4                                    # made-up folds, one above 1 and one below
    tus = [{"id": "TU-X", "cistrons": [0], "basal_prob": 0.01, "ppgpp_fold": 0.5, "autoreg": None,
            "tfs": [{"tf": 0, "delta": 0.0, "fold_bound": up}, {"tf": 1, "delta": 0.0, "fold_bound": down}]}]
    return {"monomers": {"PROT-X": {"cistron": 0}}, "tu_index": {"TU-X": 0}, "cistron_index": {"RNA-X": 0},
            "complexes": {}, "cistrons": [{"id": "RNA-X", "gene_id": "geneX", "tus": [0]}], "tus": tus,
            "tfs": [{"id": "TF-UP", "bound_id": "TF-UP-bound", "gene": "tfu", "type": "0CS", "index": 0},
                    {"id": "TF-DOWN", "bound_id": "TF-DOWN-bound", "gene": "tfd", "type": "1CS", "index": 1}]}, up, down


def test_regulated_by_says_what_the_model_says():
    reg, up, down = _model()
    run = SimpleNamespace(name="run-x", meta={})
    r = ask.regulated_by(run, ask.Refs(None), reg, "PROT-X[c]", regulation._resolve)
    (unit,) = r["units"]
    effects = {t["tf"]: (t["effect"], t["fold_when_bound"]) for t in unit["transcription_factors"]}
    assert effects == {"TF-UP": ("activates", up), "TF-DOWN": ("represses", down)}
    assert unit["genes"] == ["geneX"] and r["cite"]["ref"].startswith("[ref:")
    miss = ask.regulated_by(run, ask.Refs(None), reg, "NOPE", regulation._resolve,
                            search=lambda q: [{"id": "PROT-X", "name": "made-up protein"}])
    assert "not a gene" in miss["refused"] and miss["candidates"][0]["id"] == "PROT-X"
    assert "not available" in ask.regulated_by(run, ask.Refs(None), None, "PROT-X", regulation._resolve)["refused"]
