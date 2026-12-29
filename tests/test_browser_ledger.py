"""Per-process ledger: recorded deltas must reproduce the simulated counts exactly.

Runs a short simulation (needs a ParCa cache: ``V2ECOLI_CACHE_DIR``, default
``out/cache``; skipped when absent).
"""
import json
import os
from pathlib import Path

import numpy as np
import pytest

from viva_wholecell_explorer.ledger import writer_label

CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))


def test_writer_label():
    assert writer_label(("agents", "0", "ecoli-polypeptide-elongation_evolver")) == "polypeptide elongation"
    assert writer_label(("agents", "0", "ecoli-metabolism")) == "metabolism"
    assert writer_label(("agents", "0", "unique_update_3")) == "unique update 3"


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory):
    if not (CACHE / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {CACHE} (set V2ECOLI_CACHE_DIR)")
    from viva_wholecell_explorer.ledger import record_run
    out = tmp_path_factory.mktemp("ledger") / "run"
    record_run(CACHE, out, duration=40, chunk=20, parquet=True, log=lambda *_: None)
    return out


def test_recorded_deltas_reproduce_every_checkpoint(run_dir):
    meta = json.loads((run_dir / "meta.json").read_text())
    assert meta["closure"]["verified"]
    assert len(meta["closure"]["checkpoints"]) == 2
    assert meta["non_integral_deltas"] == 0
    assert meta["unparsed_update_items"] == 0


def test_writers_are_named_by_path_not_class(run_dir):
    meta = json.loads((run_dir / "meta.json").read_text())
    labels = [w["label"] for w in meta["writers"]]
    # three different processes share the Evolver class; each keeps its own name
    for name in ("polypeptide elongation", "transcript elongation", "rna degradation"):
        assert name in labels
    assert len(set(w["path"] for w in meta["writers"])) == len(meta["writers"])


def test_served_series_end_on_the_verified_state(run_dir):
    from viva_wholecell_explorer.run_view import RunLedger
    r = RunLedger(run_dir)
    last = np.load(run_dir / "ledger.npz")["checkpoint_counts"][-1]
    for sp in ("ATP[c]", "APORNAP-CPLX[c]", "PD03831[c]"):
        v = r.species(sp)
        assert v["final"] == last[r.species_index[sp]]
        assert v["count"][-1] == v["final"]
        assert sum(w["net"] for w in v["writers"]) == v["net"]
        binned = sum(sum(s["values"]) for s in v["bins"]["series"])
        assert binned == v["net"]


def test_each_writer_is_split_into_made_and_used(run_dir):
    """A species' change per writer is reported gross (made, used), not only net, and the writers
    account for the whole change. Checked on the species the most processes write in this run
    (which processes make or use it is the model's business)."""
    from viva_wholecell_explorer.run_view import RunLedger
    r = RunLedger(run_dir)
    writers_of = {sp: len(np.unique(r.writer[int(r.offsets[i]):int(r.offsets[i + 1])]))
                  for sp, i in r.species_index.items()}
    sp = max(writers_of, key=writers_of.get)
    v = r.species(sp)
    assert len(v["writers"]) == writers_of[sp] >= 2, sp
    for w in v["writers"]:
        assert w["made"] >= 0 and w["used"] >= 0 and w["net"] == w["made"] - w["used"], (sp, w)
    assert sum(w["made"] for w in v["writers"]) - sum(w["used"] for w in v["writers"]) == v["count"][-1] - v["count"][0]


# --------------------------------------------------------------------------- #
# order within a tick (ledger v2)
# --------------------------------------------------------------------------- #

def test_every_update_batch_matches_the_recorded_deltas(run_dir):
    meta = json.loads((run_dir / "meta.json").read_text())
    b = meta["batches"]
    assert b["n"] > 0 and b["verified"] == b["n"]
    assert b["unassigned_rows"] == 0


def test_partition_order_is_request_then_allocate_then_use(run_dir):
    from viva_wholecell_explorer.run_view import RunLedger
    steps = [s["path"].rsplit("/", 1)[-1] for s in RunLedger(run_dir).order()["steps"]]
    for proc in ("ecoli-polypeptide-elongation", "ecoli-transcript-elongation"):
        req, evo = steps.index(proc + "_requester"), steps.index(proc + "_evolver")
        alloc = [i for i, s in enumerate(steps) if s.startswith("allocator") and req < i < evo]
        assert alloc, f"no allocator between {proc} requester and evolver"


def test_partition_totals_are_the_ticks_and_the_writers(run_dir):
    """Requested, granted and used per partitioned process, for the species requested most often
    in this run, agree with the tick-by-tick trace and with the species' own writer rows. (How
    much the allocator grants against a request is the model's business, not checked here.)"""
    from viva_wholecell_explorer.run_view import RunLedger
    r = RunLedger(run_dir)
    i = int(np.diff(r.req_offsets).argmax())
    sp = next(s for s, k in r.species_index.items() if k == i)
    parts = r.partition(sp)
    assert parts, sp
    requested, granted = {}, {}
    for tick in range(len(r.times)):
        for st in r.tick_trace(sp, tick)["steps"]:
            name = r.writers[st["writer"]]["path"].rsplit("/", 1)[-1]
            if st["requested"] is not None:
                requested[name] = requested.get(name, 0) + st["requested"]
            if st["granted"] is not None:
                granted[name] = granted.get(name, 0) + st["granted"]
    used = {w["writer"]: w["used"] for w in r.species(sp)["writers"]}
    for p in parts:
        assert min(p["requested"], p["granted"], p["used"]) >= 0, (sp, p)
        if p["requester"] is not None:
            assert p["requested"] == requested.get(r.writers[p["requester"]]["path"].rsplit("/", 1)[-1], 0), (sp, p)
        if p["evolver"] is not None:
            assert p["granted"] == granted.get(r.writers[p["evolver"]]["path"].rsplit("/", 1)[-1], 0), (sp, p)
            assert p["used"] == used.get(p["evolver"], 0), (sp, p)


def test_tick_trace_steps_add_up(run_dir):
    from viva_wholecell_explorer.run_view import RunLedger
    r = RunLedger(run_dir)
    v = r.species("ATP[c]")
    for tick in (1, 10, 25):
        tr = r.tick_trace("ATP[c]", tick)
        assert tr["after"] == tr["before"] + sum(s["delta"] for s in tr["steps"])
        assert tr["after"] == v["count"][tick + 1]      # count[0] is the initial value


# --------------------------------------------------------------------------- #
# metabolism split by reaction
# --------------------------------------------------------------------------- #

def test_metabolism_split_accounts_for_the_recorded_change(run_dir):
    """For every species metabolism changes: listed reactions + exchange + remainder = metabolism's
    recorded change, and the remainder is rounding except on the species of metabolism's one term
    outside its FBA reactions, ATP maintenance (sim_data's maintenance_reaction: ATP + water ->
    ADP + Pi + H+), which carry it in that reaction's proportions. The page reports it; a wrong
    reaction order, sign or unit leaves one on other species."""
    import pickle
    from viva_wholecell_explorer.run_view import MetabolismFluxes, RunLedger
    with open(CACHE / "simData.cPickle", "rb") as fh:
        maintenance = dict(pickle.load(fh).process.metabolism.maintenance_reaction)
    mf = MetabolismFluxes(RunLedger(run_dir))
    n, beyond, tol = 0, {}, 0.0
    for sp in mf.run.species_index:
        s = mf.split(sp)
        if s is None or s["remainder"] is None:
            continue
        n += 1
        rem, ex = s["remainder"], s["exchange"] or {"net": 0.0}
        scale = max(1.0, abs(s["listed_net"]) + abs(ex["net"]) + abs(rem["net"]))
        assert abs(s["listed_net"] + ex["net"] + rem["net"] - s["recorded_net"]) < 1e-6 * scale, sp
        if rem["max_abs_per_tick"] > rem["rounding_tol"]:
            beyond[sp] = rem["net"]
            tol = max(tol, rem["rounding_tol"])
    assert n > 0
    assert set(beyond) <= set(maintenance), sorted(set(beyond) - set(maintenance))
    # one amount of the reaction, times each species' coefficient (to per-tick rounding)
    if beyond:
        amount = [net / maintenance[sp] for sp, net in beyond.items()]
        assert max(amount) - min(amount) <= 2 * tol * len(mf.run.times), dict(zip(beyond, amount))


def test_exchange_is_split_into_uptake_and_release(run_dir):
    """A molecule's exchange with the medium comes from fba_results.external_exchange_fluxes (SORTED
    ids), split into taken up and released, and with the listed reactions it must account for
    metabolism's recorded change with no remainder.

    Checked on every molecule the run exchanges, and the direction on whatever it exchanges most each
    way, never on named molecules: what the cell takes up or releases is the model's business (a model
    change moves it), and this tests only that the Explorer reads and splits it right."""
    from viva_wholecell_explorer.run_view import MetabolismFluxes, RunLedger
    mf = MetabolismFluxes(RunLedger(run_dir))
    into = {sp: float(mf.ex_t[k][mf.ex_t[k] > 0].sum()) for sp, k in mf.ex_ids.items()}
    out = {sp: float(-mf.ex_t[k][mf.ex_t[k] < 0].sum()) for sp, k in mf.ex_ids.items()}
    most_in, most_out = max(into, key=into.get), max(out, key=out.get)
    assert into[most_in] > 0 and out[most_out] > 0, "nothing exchanged in one direction: no split to check"
    assert mf.split(most_in)["exchange"]["taken_up"] == pytest.approx(into[most_in], rel=1e-6), most_in
    assert mf.split(most_out)["exchange"]["released"] == pytest.approx(out[most_out], rel=1e-6), most_out
    for sp in mf.ex_ids:                    # every molecule the run exchanges
        s = mf.split(sp)
        if s is None:                       # not in the run's species (no count to split)
            continue
        ex = s["exchange"]
        assert ex["taken_up"] >= 0 and ex["released"] >= 0, (sp, ex)
        assert ex["taken_up"] - ex["released"] == pytest.approx(ex["net"], rel=1e-6, abs=1e-3), (sp, ex)
        flow = max(ex["taken_up"] + ex["released"], 1.0)
        assert s["remainder"]["max_abs_per_tick"] <= s["remainder"]["rounding_tol"], (sp, s["remainder"])
        assert abs(s["listed_net"] + ex["net"] + s["remainder"]["net"] - s["recorded_net"]) < 1e-3 * flow, sp
    # a molecule metabolism changes but never exchanges has no exchange line
    never = next(sp for sp in mf.run.species_index if sp not in mf.ex_ids and (mf.split(sp) or {}).get("n_reactions"))
    assert mf.split(never)["exchange"] is None, never
    # a homeostatic target is flagged as one, and only it
    assert mf.targets, "no homeostatic targets read for the run's medium"
    target = next(iter(mf.targets))
    if target in mf.run.species_index and mf.split(target) is not None:
        assert mf.split(target)["has_target"] is True, target
    assert mf.split(most_in)["has_target"] is (most_in in mf.targets)


def test_what_metabolism_leaves_unchanged_it_made_as_much_of_as_it_used(run_dir):
    """The page shows metabolism acting on a molecule whose count it never changed: its step is the split's
    ``writer``, and over the run the molecule's reactions, exchange and remainder come to no net change."""
    from viva_wholecell_explorer.run_view import MetabolismFluxes, RunLedger
    mf = MetabolismFluxes(RunLedger(run_dir))
    run, n = mf.run, 0
    for sp, i in run.species_index.items():
        s = mf.split(sp)
        if s is None:
            continue
        assert run.writers[s["writer"]]["path"].endswith("metabolism"), sp
        if s["writer"] in set(run.writer[int(run.offsets[i]):int(run.offsets[i + 1])].tolist()):
            continue
        ex = s["exchange"] or {"taken_up": 0.0, "released": 0.0}
        made, used = (sum(r[k] for r in s["reactions"]) + s["others"][k] + s["remainder"][k] + ex[e] for k, e in (("made", "taken_up"), ("used", "released")))
        n += made > 0
        assert abs(made - used) <= 1.0 + 1e-4 * max(made, used), (sp, made, used)
    assert n > 0, "no molecule passes through metabolism unchanged: nothing checked"


def test_a_remainder_is_reported_not_apportioned(run_dir):
    """What the FBA reactions do not explain is reported as a remainder, not spread over the
    reactions: the reaction rows (shown and folded into "others") add up to the listed net alone.
    Checked on the species with the largest remainder in this run."""
    from viva_wholecell_explorer.run_view import MetabolismFluxes, RunLedger
    mf = MetabolismFluxes(RunLedger(run_dir))
    splits = [s for s in (mf.split(sp) for sp in mf.run.species_index) if s and s["remainder"]]
    s = max(splits, key=lambda x: x["remainder"]["made"] + x["remainder"]["used"])
    rows = s["reactions"]
    assert len(rows) + s["others"]["n"] == s["n_reactions"]
    shown = sum(r["net"] for r in rows) + s["others"]["net"]
    assert abs(shown - s["listed_net"]) <= 1e-6 * max(1.0, sum(r["made"] + r["used"] for r in rows) + s["others"]["made"] + s["others"]["used"])
    for r in rows:
        assert r["made"] >= 0 and r["used"] >= 0 and abs(r["net"] - (r["made"] - r["used"])) <= 1e-6 * max(1.0, r["made"] + r["used"])
    rem = s["remainder"]
    assert rem["made"] >= 0 and rem["used"] >= 0
    assert abs(rem["net"] - (rem["made"] - rem["used"])) <= 1e-6 * max(1.0, rem["made"] + rem["used"])


# --------------------------------------------------------------------------- #
# unique molecules (ledger v3)
# --------------------------------------------------------------------------- #

def test_unique_records_reproduce_every_checkpoint(run_dir):
    meta = json.loads((run_dir / "meta.json").read_text())
    assert meta["unique_closure"]["verified"], meta["unique_closure"]
    assert "active_ribosome" in meta["unique_types"]


def test_unique_series_ends_on_the_checkpoint(run_dir):
    from viva_wholecell_explorer.run_view import RunLedger
    r = RunLedger(run_dir)
    last = np.load(run_dir / "ledger.npz")["uniq_checkpoint_counts"][-1]
    for t in ("active_ribosome", "active_RNAP", "RNA"):
        v = r.unique(t)
        assert v["final"] == last[r.unique_types.index(t)]
        assert sum(w["net"] for w in v["writers"]) == v["net"]


def test_unique_and_bulk_ledgers_agree(run_dir):
    """Each active RNAP / ribosome created consumes one bulk core / 30S subunit."""
    from viva_wholecell_explorer.run_view import RunLedger
    r = RunLedger(run_dir)
    for bulk_sp, utype, creator in (("APORNAP-CPLX[c]", "active_RNAP", "transcript initiation"),
                                    ("CPLX0-3953[c]", "active_ribosome", "polypeptide initiation")):
        used = {w["label"]: w["used"] for w in r.species(bulk_sp)["writers"]}[creator]
        created = {w["label"]: w["made"] for w in r.unique(utype)["writers"]}[creator]
        assert used == created > 0, (bulk_sp, used, created)


def test_every_tick_is_checked(run_dir):
    """Ledger v4: after every tick the cell's bulk and unique counts equal the initial counts plus
    every recorded change; the served window is every tick that passed."""
    from viva_wholecell_explorer.run_view import RunLedger
    meta = json.loads((run_dir / "meta.json").read_text())
    tc = meta["tick_checks"]
    assert meta["ledger_version"] >= 4
    assert tc["n"] == meta["n_ticks"] and tc["bulk_failed"] == 0 and tc["unique_failed"] == 0
    r = RunLedger(run_dir)
    assert r.checked_every_tick and r.verified_until == r.last_recorded == r.unique_verified_until


def test_a_failed_tick_stops_the_window_before_it(run_dir, tmp_path):
    """A tick that fails its check ends what is served at the tick before, even when a later
    snapshot passed."""
    import shutil
    from viva_wholecell_explorer.run_view import RunLedger
    bad = tmp_path / "run"
    shutil.copytree(run_dir, bad)
    z = dict(np.load(bad / "ledger.npz"))
    k = int(np.flatnonzero(z["tick_check_tick"] == 10)[0])
    z["tick_check_unique"][k] = 0
    np.savez_compressed(bad / "ledger.npz", **z)
    r = RunLedger(bad)
    times = z["times"]
    assert r.unique_verified_until == float(times[9]) < r.verified_until == float(times[-1])
    assert r.unique("active_ribosome")["time"][-1] == float(times[9])


def test_a_shorter_unique_window_keeps_the_cell_series_aligned(run_dir, tmp_path):
    """Unique molecules checked over fewer ticks than bulk ones: the whole-cell series stay one
    length. Past their window the unique ones are the model's own recorded count, where it is the ledger's at every tick
    checked, else not checked (NaN, null on the page)."""
    import copy
    import shutil
    from viva_wholecell_explorer.run_view import CellSeries, RunLedger
    short = tmp_path / "run"
    shutil.copytree(run_dir, short)
    z = dict(np.load(short / "ledger.npz"))
    k = int(np.flatnonzero(z["tick_check_tick"] == 10)[0])
    z["tick_check_unique"][k] = 0
    np.savez_compressed(short / "ledger.npz", **z)
    r = RunLedger(short)
    assert r.n_unique_ticks < len(r.times)
    from viva_wholecell_explorer_builders import whole_cell
    spec = whole_cell("v2ecoli")
    whole = CellSeries(RunLedger(run_dir), spec)                   # every tick checked
    bare = copy.deepcopy(spec)                                     # nothing recorded to go by
    for q in CellSeries.quantities(bare):
        q.pop("recorded", None)
    wrong = copy.deepcopy(bare)                                    # a recorded column that is not the ledger's count
    next(q for q in CellSeries.quantities(wrong) if q.get("unique"))["recorded"] = "listeners__unique_molecule_counts__promoter"
    filled = 0
    for sp in (spec, bare, wrong):
        cs = CellSeries(r, sp)
        for name, v in cs.series.items():
            assert len(v) == len(cs.time), name
        for q in [q for q in CellSeries.quantities(sp) if q.get("unique") and q["key"] in cs.series]:
            v, past = cs.series[q["key"]], cs.time > r.unique_verified_until
            assert past.any() and np.isfinite(v[~past]).all(), q["key"]
            if sp is spec and q.get("recorded") and np.isfinite(v[past]).any():
                filled += 1
                assert np.array_equal(v, whole.series[q["key"]]), q["key"]
            else:
                assert np.isnan(v[past]).all(), q["key"]
    assert filled, "no unique molecule's recorded count was read past the window"
