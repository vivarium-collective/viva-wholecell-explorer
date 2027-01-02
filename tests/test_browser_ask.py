"""The Explorer's small, cited answers for a chat (viva_wholecell_explorer/ask.py): they refuse rather than
guess, say what each value means, cite every number, and never return a whole series."""
from __future__ import annotations

import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import ask, measurements as measurements_mod, recorded, run_view

OUT = "listeners__mass__dry_mass"
ORIC = "listeners__replication_data__number_of_oric"
GAPPY = "listeners__abcX_binding__free_AbcX_nM"
LIST = "listeners__abcX_binding__fork_domains"
NOUNIT = "listeners__rna_synth_prob__synth_prob_total"

# Synthetic series, made up for these tests (no model or run values). SERIES goes up and down, so its
# min and max are not its first and last tick; GAPS has ticks with no value. Every expected number in
# these tests is computed from them, never typed in.
TIME = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
SERIES = [5.0, 7.5, 6.0, 9.0, 8.5, 12.0]
GAPS = [1.0, None, 3.0, None, 5.0, 6.0]


def expected(series, t0=None, t1=None, time=TIME):
    """What a summary of ``series`` over [t0, t1] must say, worked out here from the series itself."""
    win = [(t, v) for t, v in zip(time, series) if (t0 is None or t >= t0) and (t1 is None or t <= t1)]
    have = [(t, v) for t, v in win if v is not None]
    lo, hi = min(have, key=lambda x: x[1]), max(have, key=lambda x: x[1])
    return {"window_s": [win[0][0], win[-1][0]], "ticks": len(win), "empty": len(win) - len(have),
            "first": {"t_s": have[0][0], "value": have[0][1]}, "last": {"t_s": have[-1][0], "value": have[-1][1]},
            "min": {"t_s": lo[0], "value": lo[1]}, "max": {"t_s": hi[0], "value": hi[1]},
            "mean": sum(v for _, v in have) / len(have), "change": have[-1][1] - have[0][1]}


def _lineage(tmp_path, name="lin", sha=None, cols=None):
    d = tmp_path / name
    d.mkdir()
    n = len(TIME)
    base = {"global_time": TIME, "generation": [1] * n, "agent_id": ["0"] * n,
            OUT: SERIES,
            ORIC: [1, 1, 2, 2, 2, 4],
            GAPPY: GAPS,
            LIST: [[1], [1, 2], [1, 2], [1], [1], [1]],
            NOUNIT: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]}
    base.update(cols or {})
    pq.write_table(pa.table(base), d / "distilled.pq")
    (d / f"{name}_summary.json").write_text(json.dumps({
        "generations_completed": 1,
        "run_config": {"experiment_id": name, "seed": 3, "cache_dir": "", "max_min": 200.0},
        "gens": [{"gen": 1, "agent_id": "0", "duration_min": 2.0, "divided": True}]}))
    r = recorded.RecordedRun(d, 1, tmp_path / "derived" / name)
    r.meta["sim_data_sha256"] = sha
    return r


def _meas(run, declared=()):
    rec = run_view.recorded_columns(run)
    cat = {"listener_fields": [{"listener": c.split("__")[1], "column": c, "array": False} for c in declared],
           "processes": {}}
    return measurements_mod.measurements(cat, rec)


@pytest.fixture
def refs(tmp_path):
    return ask.Refs(tmp_path / "refs.json")


def _lists(obj, path="$"):
    """Every list in a response, with its path and length."""
    if isinstance(obj, list):
        yield path, len(obj)
        for i, x in enumerate(obj):
            yield from _lists(x, f"{path}[{i}]")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            yield from _lists(v, f"{path}.{k}")


def test_summary_is_a_few_numbers_with_their_times_and_a_citation(tmp_path, refs, monkeypatch):
    monkeypatch.setattr(run_view, "declared", lambda run: {"column_units": {OUT: "fg"}})
    r = _lineage(tmp_path)
    t0, t1 = TIME[1], TIME[4]
    s, e = ask.summarize(r, refs, _meas(r), OUT, t0, t1), expected(SERIES, t0, t1)
    v = s["values"]
    assert s["window_s"] == e["window_s"] and s["ticks_in_window"] == e["ticks"]
    assert (v["first"], v["last"], v["min"], v["max"]) == (e["first"], e["last"], e["min"], e["max"])
    assert v["min"] != v["first"] and v["max"] != v["last"]          # the series is not monotone in the window
    assert v["mean"] == pytest.approx(e["mean"]) and v["change_last_minus_first"] == pytest.approx(e["change"])
    c = s["cite"]
    assert c["run"] == r.name and c["field_path"] == OUT and c["window_s"] == e["window_s"] and c["generation"] == 1
    assert c["emitter"] == "parquet" and c["ref"].startswith("[ref:r")
    assert s["meaning"]["unit"] == "fg" and "clock" in s["meaning"]["time"]
    assert max(n for _, n in _lists(s)) <= 2                                   # no series anywhere


def test_a_name_that_is_not_exact_gets_candidates_and_no_data(tmp_path, refs):
    r = _lineage(tmp_path)
    s = ask.summarize(r, refs, _meas(r), "abcX", 0, 5)
    assert s["refused"] == "not an exact field_path"
    assert {c["field_path"] for c in s["candidates"]} == {GAPPY, LIST}
    assert "values" not in s


def test_a_declared_field_the_run_did_not_keep_is_not_recorded_never_another(tmp_path, refs):
    r = _lineage(tmp_path)
    s = ask.summarize(r, refs, _meas(r, declared=["listeners__mass__cell_mass"]), "listeners__mass__cell_mass")
    assert s["refused"] == "not recorded" and "values" not in s


def test_a_window_with_no_tick_says_what_was_recorded(tmp_path, refs):
    r = _lineage(tmp_path)
    after = TIME[-1] + 10
    s = ask.summarize(r, refs, _meas(r), OUT, after, after + 10)
    assert "no recorded time point" in s["refused"] and f"[{TIME[0]}, {TIME[-1]}]" in s["refused"]
    assert "values" not in s
    assert "starts after it ends" in ask.summarize(r, refs, _meas(r), OUT, 4, 1)["refused"]


def test_empty_ticks_are_counted_not_filled(tmp_path, refs):
    r = _lineage(tmp_path)
    s, e = ask.summarize(r, refs, _meas(r), GAPPY), expected(GAPS)
    assert s["ticks_in_window"] == e["ticks"] and s["ticks_without_value"] == e["empty"] > 0
    assert s["values"]["mean"] == pytest.approx(e["mean"])                     # over the recorded ticks only
    filled = sum(x or 0.0 for x in GAPS) / len(GAPS)                            # what filling with 0 would give
    assert s["values"]["mean"] != pytest.approx(filled)
    assert s["values"]["min"] == e["min"]
    assert "not filled" in s["values_note"]


def test_a_window_of_only_empty_ticks_has_nothing_to_summarize(tmp_path, refs):
    r = _lineage(tmp_path)
    t = TIME[GAPS.index(None)]                                   # a tick with no value, alone in the window
    s = ask.summarize(r, refs, _meas(r), GAPPY, t, t)
    assert "no value recorded" in s["refused"] and "values" not in s


def test_a_list_per_tick_is_refused_not_reduced(tmp_path, refs):
    r = _lineage(tmp_path)
    s = ask.summarize(r, refs, _meas(r), LIST)
    assert "list per time step" in s["refused"]


def test_a_field_with_no_unit_says_so(tmp_path, refs):
    r = _lineage(tmp_path)
    s = ask.summarize(r, refs, _meas(r), NOUNIT)
    assert s["meaning"]["unit"] is None and s["meaning"]["unit_note"] == ask.NO_UNIT


def test_failed_checks_ride_along_as_caveats(tmp_path, refs):
    r = _lineage(tmp_path)
    cl = [{"id": "flux_order", "what": "fluxes in order", "affects": "metabolism", "ok": False, "detail": "x"},
          {"id": "tf", "what": "tf", "affects": "tf", "ok": None, "detail": "no ledger"},
          {"id": "names", "what": "names", "affects": "all", "ok": True, "detail": ""}]
    s = ask.summarize(r, refs, _meas(r), OUT, failed_checks=ask.failed(cl))
    assert [c["check"] for c in s["caveats"]] == ["flux_order"]
    c = ask.checks(r, refs, cl)
    assert (len(c["failed"]), c["not_testable"], c["passed"]) == (1, 1, 1)


def test_runs_from_different_model_data_are_not_subtracted(tmp_path, refs):
    a, b = _lineage(tmp_path, "a", sha="1" * 64), _lineage(tmp_path, "b", sha="2" * 64)
    out = ask.compare(a, b, refs, _meas(a), _meas(b), OUT)
    assert out["same_model"] is False and "DIFFERENT" in out["warning"]
    assert "differences_b_minus_a" not in out and "values" in out["a"] and "values" in out["b"]
    u = ask.compare(a, _lineage(tmp_path, "c", sha=None), refs, _meas(a), _meas(a), OUT)
    assert u["same_model"] is None and "unknown" in u["warning"] and "differences_b_minus_a" not in u


def test_runs_from_the_same_model_are_subtracted(tmp_path, refs):
    a = _lineage(tmp_path, "a", sha="1" * 64)
    shift = SERIES[-1] - SERIES[0]                               # any offset will do; b is a shifted by it
    b = _lineage(tmp_path, "b", sha="1" * 64, cols={OUT: [x + shift for x in SERIES]})
    out = ask.compare(a, b, refs, _meas(a), _meas(b), OUT)
    assert out["same_model"] is True and "warning" not in out
    for k in ("first", "last", "min", "max", "mean"):
        assert out["differences_b_minus_a"][k] == pytest.approx(shift), k


def test_source_names_the_listener_and_field(tmp_path, refs):
    r = _lineage(tmp_path)
    s = ask.source(r, refs, _meas(r), ORIC)
    assert s["listener"] == "replication_data" and s["listener_field"] == "number_of_oric"
    assert s["recorded_in_this_run"] is True and s["area"] == "Replication"
    # no process catalog here: the writers are unknown, not "none"
    assert s["written_by"] is None and "unknown" in s["written_by_note"]
    known = ask.source(r, refs, _meas(r, declared=[ORIC]), ORIC)
    assert known["written_by"] == [] and "written_by_note" not in known
    assert "count" in ask.source(r, refs, _meas(r), "bulk:X[c]")["meaning"]["unit"]


def test_signals_are_searchable_and_capped(tmp_path, refs):
    n_fields = ask.MAX_ITEMS * 2 + 20                              # more fields than any answer may list
    many = {f"listeners__wide__f{i:03d}": [float(i)] * len(TIME) for i in range(n_fields)}
    r = _lineage(tmp_path, cols=many)
    s = ask.signals(r, refs, _meas(r), "wide", limit=ask.MAX_ITEMS * 10)
    assert s["total"] == n_fields and s["truncated"] and len(s["fields"]) == ask.MAX_ITEMS
    assert ask.signals(r, refs, _meas(r), "oric")["fields"][0]["field_path"] == ORIC


def test_no_answer_holds_a_long_list(tmp_path, refs):
    many = {f"listeners__wide__f{i:03d}": [float(i)] * len(TIME) for i in range(ask.MAX_ITEMS * 2 + 20)}
    r = _lineage(tmp_path, cols=many)
    m = _meas(r)
    answers = [ask.signals(r, refs, m, None, limit=10_000), ask.summarize(r, refs, m, OUT),
               ask.summarize(r, refs, m, "wide"), ask.source(r, refs, m, OUT), ask.checks(r, refs, []),
               ask.compare(r, r, refs, m, m, OUT)]
    for a in answers:
        for path, n in _lists(a):
            assert n <= ask.MAX_ITEMS, path


def test_refs_are_stable_and_survive_a_restart(tmp_path):
    p = tmp_path / "refs.json"
    t0, t1 = TIME[0], TIME[-1]
    rid = ask.Refs(p).make("recorded:x:1", OUT, t0, t1)
    assert ask.Refs(p).make("recorded:x:1", OUT, t0, t1) == rid
    assert ask.Refs(p).get(rid) == {"run": "recorded:x:1", "column": OUT, "t0": t0, "t1": t1}


def _check(r, refs, text):
    m = _meas(r)
    return ask.check_answer(text, refs, lambda rec: ask.summarize(r, refs, m, rec["column"], rec["t0"], rec["t1"]))


def _not_in_data(*series):
    """A number no series, time or window here holds: what an answer that invents a value would say."""
    vals = [abs(x) for sr in series for x in sr if x is not None] + [abs(t) for t in TIME]
    return max(vals) * 10 + 7


def _fmt(x):
    return f"{x:g}"


def test_the_checker_matches_cited_numbers_and_flags_the_rest(tmp_path, refs):
    r = _lineage(tmp_path)
    t0, t1 = TIME[1], TIME[4]
    e, ref = expected(SERIES, t0, t1), ask.summarize(r, refs, _meas(r), OUT, t0, t1)["cite"]["ref"]
    first, last, mean = (_fmt(x) for x in (e["first"]["value"], e["last"]["value"], e["mean"]))
    ok = _check(r, refs, f"In generation 1, dry mass went from {first} to {last} fg (mean {mean}) {ref}.")
    assert ok["ok"] and ok["matched"] == 3 and ok["mismatches"] == 0 and ok["uncited"] == 0
    wrong, invented = _fmt(_not_in_data(SERIES)), _fmt(_not_in_data(SERIES) * 2)
    bad = _check(r, refs, f"Dry mass peaked at {wrong} fg {ref}. It then fell to {invented} fg.")
    assert not bad["ok"] and bad["mismatches"] == 1 and bad["uncited"] == 1
    # a value the answer cites elsewhere, repeated in a sentence without its own ref, is checked, not "uncited"
    again = _check(r, refs, f"Dry mass ended at {last} fg {ref}.\n- Its last value: {last} fg at t = {_fmt(e['last']['t_s'])} s")
    assert again["ok"] and again["uncited"] == 0
    assert again["sentences"][-1]["numbers"][0]["status"] == "matches data cited elsewhere in the answer"
    gone = _check(r, refs, f"Dry mass was {first} fg [ref:rdeadbeef].")
    assert gone["unknown_refs"] == ["rdeadbeef"] and not gone["ok"]


def test_the_checker_rechecks_against_the_data_not_the_old_answer(tmp_path, refs):
    r = _lineage(tmp_path)
    t0, t1 = TIME[1], TIME[4]
    ref = ask.summarize(r, refs, _meas(r), OUT, t0, t1)["cite"]["ref"]
    text = f"Dry mass was {_fmt(expected(SERIES, t0, t1)['first']['value'])} fg {ref}."
    m = _meas(r)
    # a recompute that now refuses (data gone): the number is not confirmed
    out = ask.check_answer(text, refs, lambda rec: {"refused": "this run did not keep that field"})
    assert not out["ok"] and out["sentences"][0]["refused"]
    assert ask.check_answer(text, refs,
                            lambda rec: ask.summarize(r, refs, m, rec["column"], rec["t0"], rec["t1"]))["ok"]


def test_the_checker_reads_measurements_not_digits_inside_names(tmp_path, refs):
    """Ids carry digits (made-up ones here, shaped like the model's): they are names, not numbers to check.
    A bare number is still checked however it is written: in a range, or with its unit run on."""
    r = _lineage(tmp_path)
    t0, t1 = TIME[1], TIME[4]
    e, ref = expected(SERIES, t0, t1), ask.summarize(r, refs, _meas(r), OUT, t0, t1)["cite"]["ref"]
    last = _fmt(e["last"]["value"])
    names = ("strain Q-77 (made up, named like K-12), run recorded:linx_7:3, MONOMERX0-123[c], RXNX0-4567, "
             "PDX01234[c], bx9999 and `CPLXX0-8888[c]`")
    out = _check(r, refs, f"For {names}, dry mass ended at {last} fg {ref}.")
    assert out["ok"] and out["matched"] == 1, out
    window = _check(r, refs, f"Over {_fmt(t0)}-{_fmt(t1)} s it ended at {last} fg {ref}.")
    assert window["ok"] and window["matched"] == 3                 # both ends of the range, and the value
    runon = _check(r, refs, f"It ended at {_fmt(_not_in_data(SERIES))}fg {ref}.")
    assert runon["mismatches"] == 1                                  # a unit run on does not hide a number
    signed = _check(r, refs, f"It changed by -{_fmt(_not_in_data(SERIES))} fg.")
    assert signed["uncited"] == 1                                    # a signed number is a number, not a name


def test_percent_and_fold_change_are_returned_cited_not_left_to_the_answer(tmp_path, refs):
    r = _lineage(tmp_path)
    s = ask.summarize(r, refs, _meas(r), OUT)
    e = expected(SERIES)
    first, last = e["first"]["value"], e["last"]["value"]
    assert s["values"]["change_percent"] == pytest.approx((last - first) / first * 100)
    assert s["values"]["fold_change_last_over_first"] == pytest.approx(last / first)
    pct = _fmt(round((last - first) / first * 100, 1))
    out = _check(r, refs, f"It rose {pct}% {s['cite']['ref']}.")
    assert out["ok"] and out["matched"] == 1


def test_rounding_is_allowed_only_where_a_number_is_written_rounded(tmp_path, refs):
    """674.00 is not 674.47 and N+1 is not N; a value written to fewer significant figures (2.1e3) still is."""
    r = _lineage(tmp_path)
    s = ask.summarize(r, refs, _meas(r), OUT)
    ref, last = s["cite"]["ref"], s["values"]["last"]["value"]
    assert _check(r, refs, f"It ended at {last:.1e} {ref}.")["matched"] == 1              # rounded on purpose
    off = last + max(abs(v) for v in SERIES if v is not None) * 0.001                       # inside 0.5%, not equal
    assert _check(r, refs, f"It ended at {off:.4f} {ref}.")["mismatches"] == 1



def test_a_numbered_lists_markers_are_not_numbers_but_its_values_are():
    refs = ask.Refs(None)
    rid = refs.make("made-up-run", "listeners__made_up__x", None, None, kind="plot", data={"plot_panels": [["a"]]})
    ref = f"[ref:{rid}]"
    listed = f"Added to your plots {ref}:\n1. the first panel\n2. the second panel\n3. the third panel"
    r = ask.check_answer(listed, refs, lambda rec: {"plot_panels": [["a"]]})
    assert r["ok"] and r["uncited"] == 0
    claim = "Panels:\n1. the count reached 47"            # a value inside an item is still checked
    assert ask.check_answer(claim, refs, lambda rec: {})["uncited"] == 1
