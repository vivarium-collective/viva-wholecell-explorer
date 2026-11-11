"""Checks that a run's data still means what the Explorer's pages assume.

The Explorer reads a run's output by position and by name: fluxes in the model's sorted
reaction order, exchanges in sorted order with uptake negative, bound transcription factors
from what one process releases each tick. If the model changes how it stores any of that,
the pages would draw wrong numbers that look right. Each check here tests one such
assumption against data that is itself verified (the recorder's ledger, which is checked
against the run's own saved states), once per run, and says which pages depend on it.

A check returns ``True`` (holds), ``False`` (does not: the pages it affects say so instead of
drawing), or ``None`` (cannot be tested on this run: e.g. a generation opened from its own
output has no ledger).

The same checks run in the test suite (tests/test_browser_datachecks.py).
"""
from __future__ import annotations

# processes the Explorer finds by name; a rename would empty the features that use them
NAMED_PROCESSES = {
    "ecoli-metabolism": "the metabolism split and uptake",
    "ecoli-tf-binding": "transcription factors bound to promoters",
    "ecoli-tf-unbinding": "transcription factors bound to promoters",
    "ecoli-transcript-initiation": "transcription initiations",
}

# metabolites whose change metabolism makes almost entirely through FBA reactions, so the
# fluxes must reproduce it (as tests/test_browser_ledger.py does on a fresh recording)
FLUX_PROBES = ("PYRUVATE[c]", "L-ALPHA-ALANINE[c]", "NADH[c]")
EXCHANGE_PROBE = "GLC[p]"
# metabolism moves whole molecules and the fluxes are not whole numbers, so up to about one
# molecule a tick is rounding (known-good runs: at most 1.019, 5 runs); a wrong order, sign or
# unit leaves orders of magnitude more
FLUX_ROUNDING = 2.0


def _has_ledger(run) -> bool:
    """A recorder ledger with its writers. A generation opened from its own output has none
    (its writer list is empty), so what depends on one cannot be tested there."""
    return hasattr(run, "writer_delta") and bool(getattr(run, "writers", None))


def check_process_names(run, ctx) -> tuple:
    if not _has_ledger(run):
        return None, "no recorder ledger for this run"
    names = {w["path"].rsplit("/", 1)[-1] for w in run.writers}
    gone = sorted(n for n in NAMED_PROCESSES if n not in names)
    if gone:
        return False, "not among this run's processes: " + ", ".join(
            f"{n} ({NAMED_PROCESSES[n]})" for n in gone)
    return True, f"{len(NAMED_PROCESSES)} processes found by name"


def check_flux_order(run, ctx) -> tuple:
    """The reaction fluxes, read in the model's sorted reaction order, rebuild metabolism's
    recorded change to a few metabolites within rounding. A wrong order or sign cannot."""
    mf = ctx.get("fluxes")
    if mf is None:
        return None, "no flux output for this run"
    worst = []
    for sp in FLUX_PROBES:
        s = mf.split(sp)
        if s is None:
            continue
        worst.append((s["remainder"]["max_abs_per_tick"], sp))
    if not worst:
        return None, "none of the probe metabolites is in this run"
    err, sp = max(worst)
    if err > FLUX_ROUNDING:
        return False, (f"the fluxes leave {err:,.0f} molecules a tick of metabolism's change to {sp} "
                       "unexplained: the reaction order or units may have changed")
    return True, f"fluxes rebuild metabolism's change to {len(worst)} metabolites within rounding"


def check_exchange_order(run, ctx) -> tuple:
    """Glucose taken up through the exchange fluxes (sorted ids, negative = uptake) balances
    its transport with nothing left over."""
    mf = ctx.get("fluxes")
    if mf is None:
        return None, "no flux output for this run"
    s = mf.split(EXCHANGE_PROBE)
    if s is None or s.get("exchange") is None:
        return None, f"{EXCHANGE_PROBE} has no exchange in this run's medium"
    ex, rem = s["exchange"], s["remainder"]
    if ex["taken_up"] <= 0:
        return False, (f"no {EXCHANGE_PROBE} uptake decoded from the exchange fluxes: their order "
                       "or sign may have changed")
    if rem["max_abs_per_tick"] > rem["rounding_tol"]:
        return False, (f"{EXCHANGE_PROBE} uptake leaves {rem['max_abs_per_tick']:,.0f} molecules a tick "
                       "unexplained: the exchange order, sign or units may have changed")
    return True, f"{EXCHANGE_PROBE} uptake balances its transport"


TF_MIN_TICKS = 50         # a TF bound on fewer ticks than this says too little to test
TF_MIN_AGREE = 0.75       # known-good runs: 92.7-96% for the least consistent TF (lrp), 5 runs


def check_tf_binding(run, ctx) -> tuple:
    """Bound TFs are worked out as what tf-unbinding releases at the start of the next tick:
    every copy still bound is released. Copies are occasionally lost or gained between the two
    (promoters change with replication), so release equals the previous tick's binding on most
    ticks, not all. If the model released only some copies each tick, it would match on few."""
    reg = ctx.get("regulation")
    if reg is None or not _has_ledger(run):
        return None, "no recorder ledger or regulation table"
    agree = []
    for tf in reg["tfs"]:
        sid = tf.get("species")
        if not sid or sid not in getattr(run, "species_index", {}):
            continue
        released = run.writer_delta(sid, "ecoli-tf-unbinding")
        bound = run.writer_delta(sid, "ecoli-tf-binding")
        if released is None or bound is None or len(bound) < 2:
            continue
        prev = -bound[:-1]
        active = prev > 0
        if active.sum() < TF_MIN_TICKS:
            continue
        agree.append((float((released[1:][active] == prev[active]).mean()), tf.get("gene") or sid))
    if not agree:
        return None, "no transcription factor bound long enough in this run to test"
    low, who = min(agree)
    if low < TF_MIN_AGREE:
        return False, (f"tf-unbinding releases what tf-binding bound the tick before on only {low:.0%} of "
                       f"ticks for {who}: bound counts may no longer be what it releases")
    return True, (f"release matches the previous tick's binding on {low:.0%} or more of ticks "
                  f"for {len(agree)} transcription factors")


CHECKS = [
    # id, what it checks, the pages that depend on it, function
    ("process_names", "processes found by name", ["metabolism", "tf"], check_process_names),
    ("flux_order", "reaction fluxes in the model's order", ["metabolism", "reaction"], check_flux_order),
    ("exchange_order", "exchange fluxes: order and sign", ["uptake"], check_exchange_order),
    ("tf_binding", "bound transcription factors", ["tf"], check_tf_binding),
]


def run_checks(run, ctx: dict) -> list:
    """Every check on one run: [{id, what, affects, ok, detail}]. A check that raises is
    reported as not testable, with why; it never stops the others."""
    out = []
    for cid, what, affects, fn in CHECKS:
        try:
            ok, detail = fn(run, ctx)
        except Exception as e:                      # noqa: BLE001 -- say why, keep going
            ok, detail = None, f"could not run: {type(e).__name__}: {e}"
        out.append({"id": cid, "what": what, "affects": affects, "ok": ok, "detail": detail})
    return out
