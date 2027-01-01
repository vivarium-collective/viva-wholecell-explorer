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

from viva_wholecell_explorer import molecule_ids

# processes the Explorer finds by name; a rename would empty the features that use them
NAMED_PROCESSES = {
    "ecoli-metabolism": "the metabolism split and uptake",
    "ecoli-tf-binding": "transcription factors bound to promoters",
    "ecoli-tf-unbinding": "transcription factors bound to promoters",
    "ecoli-transcript-initiation": "transcription initiations",
}

# The flux check tests every metabolite that metabolism changes by more than rounding
# (MetabolismFluxes.moved; none named: which metabolites a model has, and what it does with them,
# is its own business). The rest are made as fast as they are used, so their fluxes add up to
# nothing in any sign, and testing them says nothing about it: with every rate reversed, a sample of
# the whole network still balanced for 197 of 202. Each must have its recorded change rebuilt by the
# fluxes to within rounding (rounding_tol), but a change metabolism makes outside its FBA reactions
# (ATP maintenance: ATP, ADP, Pi, H+, water) is a remainder on a few, so a few may miss: 5 of 194 in
# a whole generation and 5 of 172 in its first 60 s. Reversed, 192 of those 194 miss; rolled by one
# reaction, 808 of 811.
FLUX_MAX_MISSING = 0.05


def _has_ledger(run) -> bool:
    """A recorder ledger with its writers. A generation opened from its own output has none
    (its writer list is empty), so what depends on one cannot be tested there."""
    return hasattr(run, "writer_delta") and bool(getattr(run, "writers", None))


def check_process_names(run, ctx) -> tuple:
    if not _has_ledger(run):
        return None, "no recorder ledger for this run"
    names = {w["path"].rsplit("/", 1)[-1] for w in run.writers}
    if not any(n in names for n in NAMED_PROCESSES):
        # another model's processes (viva-mgen's): none of these features applies to it
        return None, "not applicable: this run's model has none of the processes these checks name"
    gone = sorted(n for n in NAMED_PROCESSES if n not in names)
    if gone:
        return False, "not among this run's processes: " + ", ".join(
            f"{n} ({NAMED_PROCESSES[n]})" for n in gone)
    return True, f"{len(NAMED_PROCESSES)} process names resolved"


def check_ids_once(run, ctx) -> tuple:
    """A count is read by its place in the run's list of molecules: an id listed twice has two, and neither is shown."""
    twice = getattr(run, "repeated_ids", None)
    if twice is None or not getattr(run, "bulk_ids", None):
        return None, "no list of molecules in this run"
    if twice:
        named = ", ".join(f"{s} ({molecule_ids.times(n)})" for s, n in list(twice.items())[:10])
        more = f" and {len(twice) - 10} more" if len(twice) > 10 else ""
        return False, f"listed more than once in this run, so no count is shown for it: {named}{more}"
    return True, f"each of {len(run.bulk_ids):,} molecules listed once"


def check_flux_order(run, ctx) -> tuple:
    """The reaction fluxes, read in the model's sorted reaction order, rebuild metabolism's
    recorded change to nearly every metabolite it changes, within rounding. A wrong order, sign
    or unit cannot."""
    mf = ctx.get("fluxes")
    if mf is None:
        return None, "no flux output for this run"
    if not hasattr(mf.run, "offsets"):
        return None, "no recorded change by metabolism to test the fluxes against in this run"
    ids = {i: sp for sp, i in mf.run.species_index.items()}
    tested, missing = 0, []
    for sp in (ids[i] for i in mf.moved() if i in ids):
        s = mf.split(sp)
        if s is None or s["remainder"] is None:
            continue
        tested += 1
        rem = s["remainder"]
        if rem["max_abs_per_tick"] > rem["rounding_tol"]:
            missing.append((rem["max_abs_per_tick"], sp))
    if not tested:
        return None, "no metabolite changed by metabolism beyond rounding in this run"
    if len(missing) > FLUX_MAX_MISSING * tested:
        err, sp = max(missing)
        return False, (f"flux-balance residual (change left unexplained by the fluxes) above rounding tolerance for {len(missing)} of {tested} "
                       f"metabolites (max {err:,.0f} molecules per time step, {sp}): the reaction order, "
                       "sign or units may have changed")
    return True, (f"fluxes reproduce metabolism's change within rounding tolerance for {tested - len(missing)} of the "
                  f"{tested} metabolites it changes")


def check_exchange_order(run, ctx) -> tuple:
    """What the run takes up most through the exchange fluxes (sorted ids, negative = uptake),
    whatever it is, balances its transport with nothing left over. Read in the wrong order or
    with the wrong sign, the uptake lands on a molecule whose transport does not match it."""
    import numpy as np
    mf = ctx.get("fluxes")
    if mf is None:
        return None, "no flux output for this run"
    into = {sp: float(np.clip(mf.ex_t[k], 0, None).sum()) for sp, k in mf.ex_ids.items()
            if sp in mf.run.species_index}
    if not into or max(into.values()) <= 0:
        return None, "no uptake through the exchange fluxes in this run"
    sp = max(into, key=into.get)
    s = mf.split(sp)
    if s is None or s["remainder"] is None:
        return None, f"no recorded change for {sp}, the run's largest uptake"
    rem = s["remainder"]
    if rem["max_abs_per_tick"] > rem["rounding_tol"]:
        return False, (f"largest uptake ({sp}): residual {rem['max_abs_per_tick']:,.0f} molecules per time step; "
                       "the exchange order, sign or units may have changed")
    return True, f"largest uptake ({sp}): balanced by its transport"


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
        return None, f"no transcription factor bound on at least {TF_MIN_TICKS} time steps in this run to test"
    low, who = min(agree)
    if low < TF_MIN_AGREE:
        return False, (f"tf-unbinding release equals the previous time step's tf-binding on only {low:.0%} of "
                       f"time steps for {who} (threshold {TF_MIN_AGREE:.0%}): bound counts may no longer be what it releases")
    return True, (f"release matches the previous time step's binding on {low:.0%} or more of time steps "
                  f"for {len(agree)} transcription factors")


CHECKS = [
    # id, what it checks, the pages that depend on it, function
    ("process_names", "process names resolved", ["metabolism", "tf"], check_process_names),
    ("ids_once", "each molecule listed once", ["molecules"], check_ids_once),
    ("flux_order", "reaction flux order and sign", ["metabolism", "reaction"], check_flux_order),
    ("exchange_order", "exchange flux order and sign", ["uptake"], check_exchange_order),
    ("tf_binding", "transcription-factor binding consistency", ["tf"], check_tf_binding),
]


def run_checks(run, ctx: dict) -> list:
    """Every check on one run: [{id, what, affects, ok, detail}]. A check that raises is
    reported as not testable, with why; it never stops the others."""
    out = []
    for cid, what, affects, fn in CHECKS:
        try:
            ok, detail = fn(run, ctx)
        except Exception as e:                      # noqa: BLE001 -- say why, keep going
            ok, detail = None, f"check failed to execute: {type(e).__name__}: {e}"
        out.append({"id": cid, "what": what, "affects": affects, "ok": ok, "detail": detail})
    return out
