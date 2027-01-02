"""What the pages say about a run: counts, who made and used what, rates and times, each worked out by hand on one small
made-up recording of six time steps. Needs no model."""
from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace as NS

import numpy as np
import pytest

from viva_wholecell_explorer import regulation, run_view

ASK, DO, MET, Q = 0, 1, 2, 3                                          # the four steps that change or ask for molecules
STEPS = ["agents/0/p_requester", "agents/0/p_evolver", "agents/0/ecoli-metabolism", "agents/0/q"]
#: molecule -> (time step, who, change), in time order
CHANGES = {"A[c]": [(0, MET, 10), (1, DO, -4), (2, Q, -1), (4, DO, -2), (5, MET, 3)],
           "B[c]": [(0, MET, 1), (1, DO, 4), (3, Q, -3), (4, DO, 2), (5, MET, 1)],
           "C[c]": [(5, Q, 7)]}
START = {"A[c]": 20, "B[c]": 5, "C[c]": 0}


def _run(tmp_path, meta=None, dtype=np.int64, name="rec", **files):
    """The recording on disk, opened; ``meta`` and ``files`` replace or add to what it holds (None: left out)."""
    d = tmp_path / name
    d.mkdir()
    rows = [r for c in CHANGES.values() for r in c]
    tick, writer, delta = (np.array(x) for x in zip(*rows))
    called = [(t, w) for t in range(6) for w in (ASK, DO, MET, Q)]
    z = {"offsets": np.cumsum([0] + [len(c) for c in CHANGES.values()]), "tick": tick, "writer": writer, "delta": delta.astype(dtype),
         "times": np.arange(1.0, 7.0), "initial": np.array(list(START.values())),
         "batch": np.array([0]), "batch_verified": np.ones(6, bool), "batch_tick": np.arange(6),
         "invoke_tick": np.array([t for t, _ in called]), "invoke_writer": np.array([w for _, w in called]), "invoke_seq": np.arange(24),
         # p asks for A twice, 6 then 3, and is given 5 then 2; it uses 4 then 2
         "req_offsets": np.array([0, 2, 2, 2]), "req_tick": np.array([1, 4]), "req_writer": np.array([ASK, ASK]), "req_amount": np.array([6, 3]),
         "grant_offsets": np.array([0, 2, 2, 2]), "grant_tick": np.array([1, 4]), "grant_writer": np.array([ASK, ASK]),
         "grant_proc": np.array([0, 0]), "grant_amount": np.array([5, 2]),
         # the X: p makes 2, q removes 1 and makes 1
         "uniq_tick": np.array([1, 3, 5]), "uniq_writer": np.array([DO, Q, Q]), "uniq_type": np.zeros(3, int),
         "uniq_added": np.array([2, 0, 1]), "uniq_removed": np.array([0, 1, 0]), "uniq_initial": np.array([4])} | files
    np.savez(d / "ledger.npz", **{k: v for k, v in z.items() if v is not None})
    m = {"closure": {"checkpoints": [{"time": 6.0}], "verified": True}, "bulk_ids": list(CHANGES), "unique_types": ["X"], "grant_procs": ["p"],
         "writers": [{"path": p, "label": p.rsplit("/", 1)[-1]} for p in STEPS], "ledger_version": 4, "batches": {"unassigned_rows": 0}} | (meta or {})
    (d / "meta.json").write_text(json.dumps(m))
    return run_view.RunLedger(d)


def _checked_until(time):
    return {"closure": {"checkpoints": [{"time": time}], "verified": True}}


# ---- how much of a run is shown: only what was checked ---------------------------------------------------------

def _ticks(bulk, unique=None):
    return {"tick_check_tick": np.arange(len(bulk)), "tick_check_bulk": np.array(bulk), "tick_check_unique": np.array(unique or bulk)}


def test_a_run_is_shown_up_to_its_last_checked_step_even_past_its_last_snapshot(tmp_path):
    r = _run(tmp_path, _checked_until(2.0), batch_tick=np.array([], int), batch_verified=np.array([], bool), **_ticks([1] * 5))
    assert r.times.tolist() == [1, 2, 3, 4, 5] and r.unique_verified_until == 5


def test_a_run_is_shown_up_to_the_first_step_that_failed_its_check(tmp_path):
    r = _run(tmp_path, _checked_until(1.0), **_ticks([1, 1, 0, 1, 0, 1]))
    assert r.times.tolist() == [1, 2]


def test_a_run_whose_every_step_check_is_empty_is_shown_up_to_its_last_snapshot(tmp_path):
    r = _run(tmp_path, _checked_until(3.0), batch_tick=np.array([], int), batch_verified=np.array([], bool), **_ticks([]))
    assert r.times.tolist() == [1, 2, 3] and not r.checked_every_tick


def test_the_step_a_cell_divided_in_is_shown_when_its_updates_were_checked(tmp_path):
    r = _run(tmp_path, _checked_until(2.0), **_ticks([1] * 5))              # the sixth step never finished: no step check
    assert r.times.tolist() == [1, 2, 3, 4, 5, 6] and r.n_unique_ticks == 5
    bad = _run(tmp_path, _checked_until(2.0), name="bad", batch_verified=np.array([1, 1, 1, 1, 0, 1], bool))
    assert bad.times.tolist() == [1, 2, 3, 4]


def test_unique_molecules_are_counted_up_to_their_own_last_check(tmp_path):
    r = _run(tmp_path)
    assert r.n_unique_ticks == 6 and r.unique_counts("X").tolist() == [4, 6, 6, 5, 5, 6]


def _with_own_counts(tmp_path, counts, column="n_X", **files):
    """A recording whose sixth step the recorder could not check, and the model's own count of X after each step."""
    out = tmp_path / "own.npz"
    np.savez(out, columns=np.array(["global_time", column]), values=np.column_stack([np.arange(1.0, 7.0), counts]))
    return _run(tmp_path, _checked_until(2.0) | {"measurements": str(out)}, **({**_ticks([1] * 5), **files}))


@pytest.mark.parametrize("counts, column, checked", [
    ([4, 6, 6, 5, 5, 6], "n_X", 6),                                 # the model counted the same at every step
    ([4, 6, 6, 5, 5, 7], "n_X", 5),                                 # not at the last one
    ([4, 7, 6, 5, 5, 6], "n_X", 5),                                 # not at an earlier one: its count is of something else
    ([4, 6, 6, 5, 5, 6], "other", 5)])                              # it did not record it
def test_the_step_a_cell_divided_in_counts_when_the_models_own_counts_confirm_it(tmp_path, monkeypatch, counts, column, checked):
    monkeypatch.setattr(run_view, "declared", lambda run: {"totals": {"machinery": "n_{}"}})
    r = _with_own_counts(tmp_path, counts, column)
    assert r.n_unique_ticks == checked and r.unique_counts("X").tolist() == [4, 6, 6, 5, 5, 6][:checked]
    assert r.unique("X")["time"][-1] == checked


def test_two_pages_asking_at_once_get_the_same_last_step(tmp_path, monkeypatch):
    monkeypatch.setattr(run_view, "declared", lambda run: {"totals": {"machinery": "n_{}"}})
    r = _with_own_counts(tmp_path, [4, 6, 6, 5, 5, 6])
    asked, read = [], r._model_confirms_last_step

    def while_another_asks():
        if not asked:                                               # a second page asks before the first has its answer
            asked.append(None)
            with ThreadPoolExecutor(1) as other:
                asked[0] = other.submit(lambda: r.n_unique_ticks).result(timeout=20)
        return read()

    monkeypatch.setattr(r, "_model_confirms_last_step", while_another_asks)
    assert r.n_unique_ticks == 6 and asked == [6]


def test_a_step_that_failed_its_check_is_never_confirmed_afterwards(tmp_path, monkeypatch):
    monkeypatch.setattr(run_view, "declared", lambda run: {"totals": {"machinery": "n_{}"}})
    r = _with_own_counts(tmp_path, [4, 6, 6, 5, 5, 6], **_ticks([1] * 5, [1, 1, 1, 1, 0]))
    assert r.n_unique_ticks == 4


def _series(run, **reg):
    s = regulation.ExpressionSeries.__new__(regulation.ExpressionSeries)
    s.run, s.reg, s.times = run, {"membership": {}, "machinery": {}, "tf_parts": {}, "tfs": []} | reg, np.asarray(run.times, float)
    return s


@pytest.mark.parametrize("confirmed", [True, False])
def test_a_proteins_last_total_is_the_runs_last_or_says_how_long_before_it(tmp_path, monkeypatch, confirmed):
    monkeypatch.setattr(run_view, "declared", lambda run: {"totals": {"machinery": "n_{}"}} if confirmed else {})
    r = _with_own_counts(tmp_path, [4, 6, 6, 5, 5, 6])
    got = _series(r, membership={"A": [["A[c]", 1.0]]}, machinery={"A": {"X": 2.0}}).protein("A", 2)
    total = r.bulk_counts("A[c]") + 2 * np.array([4, 6, 6, 5, 5, 6])
    assert (got["last"], got["ends_before_s"]) == ((total[5], 0.0) if confirmed else (total[4], 1.0))


@pytest.mark.parametrize("freed_at", [2, 3])                        # an earlier step, and the last
def test_copies_a_fork_frees_from_promoters_are_not_counted_as_bound(monkeypatch, freed_at):
    bound, freed = np.array([5, 4, 6, 7]), np.zeros(4)
    freed[freed_at] = 2
    left = bound - freed                                            # what each next step releases
    of = {"ecoli-tf-binding": -bound, "ecoli-tf-unbinding": np.append(0, left[:-1]), "fork": freed}
    monkeypatch.setattr(run_view, "declared", lambda run: {"promoter_moves": {"processes": [*of, "absent"]}})
    s = _series(NS(times=np.arange(4), writers=[{}], bulk_counts=lambda sid: np.arange(4), writer_delta=lambda sid, w: of.get(w)), tfs=[{"id": "T", "species": "T[c]"}])
    assert s.bound_per_tick(0).tolist() == left.tolist()


def test_whole_molecules_stay_whole_and_real_amounts_real(tmp_path):
    whole, real = _run(tmp_path), _run(tmp_path, name="real", dtype=float)
    assert not whole.continuous and real.continuous
    assert [type(x.species("A[c]")["final"]) for x in (whole, real)] == [int, float]


@pytest.mark.parametrize("version, order, unique", [(1, False, False), (2, True, False), (3, True, True)])
def test_each_version_of_a_recording_offers_what_it_holds(tmp_path, version, order, unique):
    r = _run(tmp_path, {"ledger_version": version})
    assert (r.has_order, r.has_unique) == (order, unique)


# ---- one molecule, one process ---------------------------------------------------------------------------------

def test_a_molecules_page_says_who_made_and_used_it_and_when(tmp_path):
    s = _run(tmp_path).species("A[c]", n_bins=4, top=2)
    assert (s["initial"], s["final"], s["net"]) == (20, 26, 6)
    assert s["time"] == [0, 1, 2, 3, 4, 5, 6] and s["count"] == [20, 30, 26, 25, 25, 23, 26]
    assert [(w["label"], w["made"], w["used"], w["net"], w["active_ticks"]) for w in s["writers"]] == [
        ("ecoli-metabolism", 13, 0, 13, 2), ("p_evolver", 0, 6, -6, 2), ("q", 0, 1, -1, 1)]
    # two steps a bin
    assert (s["bins"]["t0"], s["bins"]["t1"]) == ([0, 2, 4], [2, 4, 6])
    assert {x["label"]: x["values"] for x in s["bins"]["series"]} == {"ecoli-metabolism": [10, 0, 3], "p_evolver": [-4, 0, -2], "other processes": [0, -1, 0]}


def test_one_processs_change_to_a_molecule_is_its_own(tmp_path):
    r = _run(tmp_path)
    assert r.writer_delta("A[c]", "p_evolver").tolist() == [0, -4, 0, 0, -2, 0]
    assert r.writer_delta("A[c]", "none") is None


def test_what_was_asked_for_granted_and_used(tmp_path):
    r = _run(tmp_path)
    (a,) = r.partition("A[c]")
    assert (a["requested"], a["granted"], a["used"]) == (9, 7, 6)
    p = r.process("agents/0/p_evolver")["partition"]
    assert (p["requested"], p["granted"], p["used"], p["n_molecules"]) == (9, 7, 6, 1)
    row = [{"species": "A[c]", "requested": 9, "granted": 7, "used": 6}]
    assert p["short"] == p["unused"] == p["top"] == row
    assert r.process("agents/0/q")["partition"] is None                    # not a process that asks


def test_the_unique_molecules_each_process_made_and_removed(tmp_path):
    assert _run(tmp_path).writer_unique() == {DO: {"X": [2, 0]}, Q: {"X": [1, 1]}}


# ---- the process map -------------------------------------------------------------------------------------------

def _links(m):
    return {(x["from"], x["to"]): x for x in m["links"]}


def test_the_map_shares_what_is_made_among_its_users_in_proportion(tmp_path):
    m = _run(tmp_path).process_map()
    got = _links(m)
    # A: metabolism makes all 13. p uses 6, q 1. B: metabolism makes 2 and p 6 of its 8; q uses 3
    assert {k: x["per_tick"] for k, x in got.items()} == pytest.approx({(MET, DO): 6 / 6, (MET, Q): (1 + 2 / 8 * 3) / 6, (DO, Q): 6 / 8 * 3 / 6})
    assert {s["species"]: s["amount"] for s in got[(MET, Q)]["species"]} == {"A[c]": 1, "B[c]": 0.75}
    assert got[(DO, Q)]["unique"] == [{"type": "X", "amount": pytest.approx(2 / 3), "per_tick": pytest.approx(1 / 9)}]
    assert {n["label"]: n["made"] * 6 for n in m["nodes"]} == pytest.approx({"p_requester": 0, "p_evolver": 6, "ecoli-metabolism": 15, "q": 7})
    assert {n["label"]: n["used"] * 6 for n in m["nodes"]} == pytest.approx({"p_requester": 0, "p_evolver": 6, "ecoli-metabolism": 0, "q": 4})


def test_the_map_leaves_out_what_was_not_checked(tmp_path):
    r = _run(tmp_path, _checked_until(1.0), **_ticks([1, 1, 1, 1, 1, 0]))  # the last step, where q makes 7 C, failed
    m = r.process_map()
    assert m["n_ticks"] == 5 and {n["label"]: n["made"] * 5 for n in m["nodes"]} == pytest.approx(
        {"p_requester": 0, "p_evolver": 6, "ecoli-metabolism": 11, "q": 0})


# ---- metabolism ------------------------------------------------------------------------------------------------

L = "listeners__"
#: R turns A into B, forward 1 and back 0.5 at the first step, forward 0.5 at the last; A also comes in from outside.
#: One row more than the run: a step the check left out.
FLUX = {"R": [1, 0, 0, 0, 0, .5, 99], "R (reverse)": [.5, 0, 0, 0, 0, 0, 99], "S": [0] * 7}
STOICH = {"R": {"A[c]": -1, "B[c]": 1, "not counted": 1}, "R (reverse)": {"A[c]": 1, "B[c]": -1}, "S": {"not counted": 1}}


def _history(monkeypatch, leave_out=()):
    import pyarrow as pa
    col = lambda rows: [list(map(float, r)) for r in rows]                                                      # noqa: E731
    t = pa.table({k: v for k, v in {
        "global_time": np.arange(1.0, 8.0), L + "fba_results__reaction_fluxes": col(zip(*FLUX.values())),
        L + "enzyme_kinetics__counts_to_molar": [0.5] * 7,
        # what goes in is negative for the FBA; coefficient / 3600 / counts to molar is 1 here
        L + "fba_results__external_exchange_fluxes": col([[-11, 0], [0, 0], [0, 2], [0, 0], [0, 0], [-4, 0], [99, 99]]),
        L + "fba_results__coefficient": [1800.0] * 7, L + "fba_results__media_id": ["rich", None, "minimal"] + ["minimal"] * 4,
        L + "enzyme_kinetics__target_fluxes": col([[1]] * 7), L + "enzyme_kinetics__actual_fluxes": col([[1], [0], [0], [0], [0], [.5], [99]]),
        L + "enzyme_kinetics__target_fluxes_lower": col([[.5]] * 7), L + "enzyme_kinetics__target_fluxes_upper": col([[2]] * 7),
        L + "fba_results__kinetic_objective_values": col([[0], [3], [3], [0], [0], [0], [99]]),
        L + "fba_results__reduced_costs": col([[6, 0, 3]] + [[0, 0, 3]] * 5 + [[99, 99, 99]])}.items() if k not in leave_out})
    monkeypatch.setattr(run_view, "history_table", lambda run, cols: t.select([c for c in dict.fromkeys(cols) if c in t.column_names]))
    monkeypatch.setattr(run_view, "history_schema", lambda run: t.schema)
    monkeypatch.setattr(run_view, "model_facts", lambda run: {"metabolism": {
        "reaction_stoich": STOICH, "exchange_molecules": ["A[c]", "Z[e]"], "homeostatic_targets": {"rich": ["B[c]"]}}})


def test_metabolisms_change_is_split_into_its_reactions_and_the_exchange(tmp_path, monkeypatch):
    _history(monkeypatch)
    mf = run_view.MetabolismFluxes(_run(tmp_path))
    a, b = mf.split("A[c]"), mf.split("B[c]")
    # 1 mole of flux is 2 molecules: R takes 2 A and gives 1 back at the first step, takes 1 at the last
    assert a["reactions"] == [{"reaction": "R", "made": 0, "used": 2, "net": -2}]
    assert b["reactions"] == [{"reaction": "R", "made": 2, "used": 0, "net": 2}]
    assert a["exchange"] == {"taken_up": 15, "released": 0, "net": 15} and b["exchange"] is None
    assert (a["recorded_net"], b["recorded_net"]) == (13, 2)               # the ledger's own, for the two of them
    assert a["remainder"]["max_abs_per_tick"] == b["remainder"]["max_abs_per_tick"] == 0
    assert (a["has_target"], b["has_target"]) == (False, True)
    assert mf.split("C[c]") is None                                        # metabolism has nothing to do with C


def test_a_reactions_mean_rate_target_and_reduced_cost(tmp_path, monkeypatch):
    _history(monkeypatch)
    got = run_view.ReactionRates(_run(tmp_path), ["R"]).of("R")
    assert (got["forward"], got["reverse"], got["net"]) == pytest.approx((3 / 6, 1 / 6, 2 / 6))
    assert got["kinetic"] == {"target": 2, "actual": 0.5, "lower": 1, "upper": 4, "objective": 1, "objective_ticks": 2, "of_ticks": 6, "direction": "forward"}
    assert got["reduced_cost"] == {"forward": 1, "reverse": 0}


def test_a_target_without_recorded_bounds_is_given_without_them(tmp_path, monkeypatch):
    _history(monkeypatch, leave_out=[L + "enzyme_kinetics__target_fluxes_lower", L + "enzyme_kinetics__target_fluxes_upper",
                                     L + "fba_results__kinetic_objective_values", L + "fba_results__reduced_costs"])
    got = run_view.ReactionRates(_run(tmp_path), ["R"]).of("R")
    assert got["kinetic"] == {"target": 2, "actual": 0.5, "of_ticks": 6, "direction": "forward"} and "reduced_cost" not in got


def test_the_exchange_with_the_medium_over_the_run(tmp_path, monkeypatch):
    _history(monkeypatch)
    e = run_view.ExchangeFluxes(_run(tmp_path), ["A[c]", "Z[e]"])
    assert e.mean.tolist() == pytest.approx([-15 / 6, 2 / 6]) and e.lo.tolist() == [-11, 0] and e.hi.tolist() == [0, 2]
    assert e.media_ids == ["minimal", "rich"]
    with pytest.raises(ValueError, match="differs from the number of exchange molecules"):
        run_view.ExchangeFluxes(_run(tmp_path, name="again"), ["A[c]"])


# ---- a cell's figures and the run's own columns ----------------------------------------------------------------

def test_a_run_of_two_recorded_moments_has_a_length():
    c = run_view.CellSeries.__new__(run_view.CellSeries)
    c.__dict__.update(time=np.array([60.0, 240.0]), units={}, series={})
    assert c.summary()["duration_min"] == 3


def _columns(monkeypatch, **cols):
    import pyarrow as pa
    t = pa.table(cols)
    monkeypatch.setattr(run_view, "history_table", lambda run, want: t.select([c for c in dict.fromkeys(want) if c in t.column_names]))
    monkeypatch.setattr(run_view, "history_schema", lambda run: t.schema)


def test_a_recorded_column_is_drawn_from_its_first_step_to_its_last(monkeypatch):
    _columns(monkeypatch, global_time=[0.0, 1.0, 2.0, 3.0, 4.0], listeners__m__v=[7.0, 1.0, 2.0, 9.0, 5.0])
    for most, shown in ((None, [0, 1, 2, 3, 4]), (2, [0, 3, 4])):
        got = run_view.recorded_columns(NS(), max_points=most)
        (c,) = got["groups"][0]["columns"]
        assert got["time"] == shown and c["values"] == [[7, 1, 2, 9, 5][k] for k in shown]
        assert (c["first"], c["last"], c["min"], c["max"]) == (7, 5, 1, 9) and (got["n_ticks"], got["n_drawn"]) == (5, len(shown))


def test_an_initiation_is_marked_at_the_step_the_origins_rise(tmp_path, monkeypatch):
    (tmp_path / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"a": "A[c]"}}))
    _columns(monkeypatch, global_time=[0.0, 10.0, 20.0, 30.0], a=[1, 2, 3, 4], listeners__replication_data__number_of_oric=[2, 2, 4, 4])
    got = run_view.entity_series(NS(lineage=tmp_path), "A", NS(entries={"A": {"short": "A"}}))
    assert got["events"] == [{"kind": "initiation", "t": 20}] and got["panels"][0]["series"][0]["values"] == [1, 2, 3, 4]


@pytest.mark.parametrize("lengths, want", [([[2] * 10] * 2 + [[5] * 10], (2, 5)),      # only the last file differs
                                           ([[3] * 9 + [1]], (3, 3)),                  # nine of ten: a fixed length
                                           ([[3] * 8 + [1] * 2], (1, 3)), ([[0] * 4], (0, 0))])
def test_a_lists_length_is_fixed_when_nearly_every_step_has_it(tmp_path, lengths, want):
    import pyarrow as pa
    import pyarrow.parquet as pq
    files = []
    for k, ns in enumerate(lengths):
        files.append(tmp_path / f"{k}.pq")
        pq.write_table(pa.table({"v": pa.array([[1.0] * n for n in ns], pa.list_(pa.float64()))}), files[-1])
    assert run_view.vector_lengths(NS(kept="history", _files=lambda: files), ["v"], n_files=2) == {"v": want}


# ---- generation after generation -------------------------------------------------------------------------------

def _lineage(d, gens):
    """gens: {number: (the followed cell, its values)}, a value a minute. Beside each cell, its sister's first moment."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    d.mkdir()
    rows = [(60.0 * k, g, a, v) for g, (a, vs) in gens.items() for k, v in enumerate(vs)] + [(0.0, g, "9", 999.0) for g in gens]
    t, g, a, v = zip(*rows)
    pq.write_table(pa.table({"global_time": t, "generation": g, "agent_id": a, "x": v}), d / "distilled.pq")
    (d / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": d.name, "seed": 0}, "gens": [
        {"gen": g, "agent_id": a, "divided": True} for g, (a, _) in gens.items()]}))
    return d


def test_a_lineage_follows_one_cell_and_lays_its_generations_end_to_end(tmp_path):
    s = run_view.lineage_series(_lineage(tmp_path / "a", {1: ("0", [1, 2, 3]), 2: ("01", [4, 5])}), "x")
    assert s["values"] == [1, 2, 3, 4, 5] and s["time"] == [0, 60, 120, 121, 181] and s["divisions"] == [121]
    assert [(g["gen"], g["start_t"], g["end_t"], g["first"], g["last"], g["mean"]) for g in s["generations"]] == [(1, 0, 120, 1, 3, 2), (2, 121, 181, 4, 5, 4.5)]


def test_a_resumed_lineage_goes_on_where_the_first_part_stopped(tmp_path):
    first = _lineage(tmp_path / "a", {1: ("0", [1, 2, 3]), 2: ("01", [4, 5])})
    then = _lineage(tmp_path / "b", {2: ("01", [4, 5]), 3: ("010", [6, 7, 8]), 4: ("0101", [9, 10])})    # generation 2 recorded again
    s = run_view.chain_series([first, then], "x")
    assert s["values"] == [1, 2, 3, 4, 5, 6, 7, 8, 9, 10] and s["time"] == [0, 60, 120, 121, 181, 182, 242, 302, 303, 363]
    assert [(g["gen"], g["start_t"], g["end_t"]) for g in s["generations"]] == [(1, 0, 120), (2, 121, 181), (3, 182, 302), (4, 303, 363)]
    assert s["segments"] == [182] and s["divisions"] == [121, 182, 303]


# ---- numbers keep the precision they were recorded in -----------------------------------------------------------

@pytest.mark.parametrize("v", [0.0281744138, 1.23456789e-7, 20_123_456_789, -3.5, 0])
def test_a_number_is_sent_as_recorded_however_small_or_large(v):
    assert run_view.sent(np.float64(v)) == v


def _fluxes(tmp_path, monkeypatch, forward, reverse, **meta):
    """A recording with one reaction and its reverse, their recorded fluxes, and what the model says of them."""
    import pyarrow as pa
    r = _run(tmp_path, {"parquet_dir": str(tmp_path), **meta})
    n = len(forward)
    col = "listeners__fba_results__"
    t = pa.table({"global_time": r.times, col + "reaction_fluxes": [list(x) for x in zip(forward, reverse)],
                  "listeners__enzyme_kinetics__counts_to_molar": np.ones(n), col + "external_exchange_fluxes": [[0.0]] * n,
                  col + "coefficient": np.ones(n), col + "media_id": ["m"] * n})
    monkeypatch.setattr(run_view, "history_table", lambda run, columns: t)
    monkeypatch.setattr(run_view, "model_facts", lambda run: {"metabolism": {
        "reaction_stoich": {"R": {"A[c]": 1}, "R (reverse)": {"A[c]": -1}}, "exchange_molecules": ["A[c]"]}})
    return r


FORWARD = np.array([1 / 3, 2 / 3, 1.1, 1.7, 0.1, 0.0])
REVERSE = FORWARD - np.array([1e-9, 2e-9, 0.0, 3e-9, 1e-10, 0.0])          # nearly cancels: lost in single precision


def test_a_reaction_and_its_reverse_that_nearly_cancel_leave_the_recorded_difference(tmp_path, monkeypatch):
    r = _fluxes(tmp_path, monkeypatch, FORWARD, REVERSE)
    assert run_view.ReactionRates(r).series("R")["rate"] == (FORWARD - REVERSE).tolist()


@pytest.mark.parametrize("output_kept", [True, False])
def test_rates_kept_in_single_precision_are_read_again_where_the_output_is_there(tmp_path, monkeypatch, output_kept):
    r = _fluxes(tmp_path, monkeypatch, FORWARD, REVERSE)
    f = r.dir / run_view.MetabolismFluxes.FILE
    run_view.MetabolismFluxes(r)
    with np.load(f) as z:
        old = {k: z[k] for k in z.files if k != "version"}
    np.savez(f, **old | {"flux_t": old["flux_t"].astype(np.float32)})
    if not output_kept:
        r.meta["parquet_dir"] = str(tmp_path / "gone")
    got = run_view.MetabolismFluxes(r).flux_t
    want = np.array([FORWARD, REVERSE])
    assert np.array_equal(got, want if output_kept else want.astype(np.float32))
