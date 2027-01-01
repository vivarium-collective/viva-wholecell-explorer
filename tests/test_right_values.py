"""Numbers, signs, units, times and names, each against a value worked out by hand on a small made-up run: what a
wrong operator, unit or order in the code would change without any error."""
from __future__ import annotations

import json
import sqlite3
import tempfile
from pathlib import Path
from types import SimpleNamespace as NS

import numpy as np
import pytest

from viva_wholecell_explorer import anomalies, ask, catalog, datachecks, network_routes, recorded, regulation, run_view, samples, stores


def _of(cls, **attrs):
    """An object of ``cls`` holding only ``attrs``: what the one method under test reads."""
    x = cls.__new__(cls)
    x.__dict__.update(attrs)
    return x


# ---- a run's own figures ---------------------------------------------------------------------------------------

def _cell(time, **series):
    return _of(run_view.CellSeries, time=np.asarray(time, float), units={}, series={k: np.asarray(v, float) for k, v in series.items()})


def test_the_doubling_time_is_the_time_the_mass_takes_to_double():
    s = _cell([0, 600, 1200, 1800], dry_mass=[100, 160, 250, 400]).summary()      # x4 in 30 min: two doublings
    assert s["duration_min"] == 30 and s["dry_mass_fold"] == 4
    assert s["doubling_min"] == pytest.approx(15)


def test_an_initiation_is_at_the_step_the_origins_rise_with_the_mass_just_before_it():
    c = _cell([0, 10, 20, 30], n_oric=[2, 2, 4, 4], dry_mass=[300, 310, 330, 350])
    ev = [e for e in c.events() if e["kind"] == "initiation"]
    assert [(e["t"], e["oric_before"], e["oric_after"]) for e in ev] == [(20.0, 2, 4)]
    assert ev[0]["dry_mass"] == 310 and ev[0]["dry_mass_per_oric"] == 155


def test_what_a_run_did_not_record_is_left_out_of_its_figures_not_made_up():
    c = _cell([0, 10, 20, 30], n_oric=[2, 2, 4, 4])                                  # no dry mass recorded
    ev = [e for e in c.events() if e["kind"] == "initiation"]
    assert len(ev) == 1 and "dry_mass_per_oric" not in ev[0]
    assert not [k for k in c.summary() if "mass" in k or "volume" in k or "doubling" in k]
    nan = float("nan")                                                               # recorded, but not at the end
    s = _cell([0, 10, 20], dry_mass=[300, 310, nan], volume=[1, 1.1, nan], protein_mass=[150, 155, nan]).summary()
    assert set(s) == {"duration_min"}


def test_the_recorded_columns_a_run_left_out_are_named():
    panels = [{"title": "Mass", "series": [{"key": "dry", "label": "dry mass", "column": "m__dry"}, {"key": "rna", "label": "RNA", "column": "m__rna"}]},
              {"title": "Volume", "series": [{"key": "vol", "label": "volume", "column": "m__vol"}]},
              {"title": "Ribosomes", "series": [{"key": "rib", "label": "active", "unique": "active_ribosome"}]}]
    assert run_view.not_kept(panels, {"dry": [1], "rna": [1], "vol": [1]}) == []
    assert run_view.not_kept(panels, {"rna": [1], "vol": [1]}) == ["dry mass (in Mass)"]        # one line of a chart
    assert run_view.not_kept(panels, {"vol": [1]}) == ["Mass"]                                  # the whole chart


def test_a_reactions_rate_is_forward_minus_reverse():
    mf = NS(_idx={"R": 0, "R (reverse)": 1, "S": 2}, flux_t=np.array([[5.0, 7.0, 1.0], [2.0, 9.0, 0.0], [3.0, 0.0, 4.0]]))
    r = _of(run_view.ReactionRates, _mf=mf, _rows=np.array([0, 1, 2]), _inv=np.array([1.0, 1.0, 10.0]), _times=np.array([0.0, 1.0, 2.0]))
    got = r.series("R")
    assert got["rate"] == [3.0, -2.0, 10.0] and got["reversible"]
    assert r.series("S")["rate"] == [3.0, 0.0, 40.0] and r.series("none") is None


@pytest.mark.parametrize("times, minutes", [([0.0, 90.0], 1.5), ([60.0, 90.0, 240.0], 3.0), ([5.0], None)])
def test_a_runs_generation_time_is_its_recorded_span(monkeypatch, times, minutes):
    import pyarrow as pa
    monkeypatch.setattr(run_view.CellSeries, "available", classmethod(lambda cls, run: True))
    monkeypatch.setattr(run_view, "history_table", lambda run, cols: pa.table({"global_time": times}))
    got = samples.run_properties(NS(), samples.settings(None), [samples.GEN_TIME])
    assert got.get(samples.GEN_TIME) == minutes and (samples.GEN_TIME + "!" in got) is (minutes is None)


def _ledger():
    """One molecule, two time steps: in the first q was granted 3, in the second p asked for 9 and was granted 6."""
    paths = ["agents/0/p_requester", "agents/0/p_evolver", "agents/0/q_evolver"]
    return _of(run_view.RunLedger, has_order=True, times=np.array([0.0, 1.0]), species_index={"A[c]": 0}, initial=np.array([20]),
               offsets=np.array([0, 4]), tick=np.array([0, 0, 1, 1]), writer=np.array([1, 2, 1, 2]), delta=np.array([-3, 2, -4, 1]),
               invoke_tick=np.array([0, 0, 0, 1, 1, 1]), invoke_writer=np.array([0, 1, 2, 0, 1, 2]),
               req_offsets=np.array([0, 2]), req_tick=np.array([0, 1]), req_writer=np.array([0, 0]), req_amount=np.array([5, 9]),
               grant_offsets=np.array([0, 2]), grant_tick=np.array([0, 1]), grant_proc=np.array([1, 0]), grant_amount=np.array([3, 6]),
               grant_procs=["p", "q"], writers=[{"path": p, "label": p.rsplit("/", 1)[-1]} for p in paths])


def test_a_time_steps_trace_shows_what_was_asked_for_and_granted_in_that_step():
    t = _ledger().tick_trace("A[c]", 1)
    assert (t["before"], t["after"]) == (19, 16)
    assert [(s["requested"], s["granted"], s["delta"], s["after"]) for s in t["steps"]] == [(9, None, 0, 19), (None, 6, -4, 15), (None, None, 1, 16)]
    assert [s["granted"] for s in _ledger().tick_trace("A[c]", 0)["steps"]] == [None, None, 3]


def test_a_protein_in_a_complex_once_is_not_called_free():
    counts = {"P[c]": np.array([4, 6]), "PQ[c]": np.array([3, 5]), "P2[c]": np.array([1, 2])}
    s = _of(regulation.ExpressionSeries, run=NS(times=[0.0, 1.0], bulk_counts=counts.get), reg={"tfs": []})
    total, parts = s._copies("P", [("P[c]", 1), ("PQ[c]", 1), ("P2[c]", 2)], {}, [])
    assert total.tolist() == [9, 15]
    assert {p["where"]: (p["kind"], p["last"]) for p in parts} == {"P[c]": ("free", 6), "PQ[c]": ("complex", 5), "P2[c]": ("complex", 4)}


# ---- the server's figures --------------------------------------------------------------------------------------

def _handler(**attrs):
    from viva_wholecell_explorer import server
    return _of(server.Handler, **attrs)


def test_an_mrnas_net_change_mean_and_time_present(monkeypatch):
    count = [3, 0, 5, 8]
    series = NS(tu_mrna=lambda pos: {"time": [0, 1, 2, 3], "count": count, "full": count})
    h = _handler(regulation=lambda: {"tus": [{"id": "TU1[c]", "is_mRNA": True, "mrna_pos": 0}]}, _expr_cache={"r": series})
    h._same_layout = lambda run: True
    monkeypatch.setattr(regulation.ExpressionSeries, "available", staticmethod(lambda run: True))
    m = h._tu_mrna(NS(name="r"), "TU1[c]")
    assert (m["initial"], m["final"], m["net"], m["mean"], m["present_frac"]) == (3, 8, 5, 4, 0.75)


def test_an_equilibrium_reactions_net_is_its_rate_over_each_steps_length(monkeypatch):
    import pyarrow as pa
    col = "listeners__equilibrium_listener__reaction_rates"
    t = pa.table({"global_time": [0.0, 1.0, 3.0], col: [[2.0, 1.0], [4.0, 1.0], [10.0, 1.0]]})
    monkeypatch.setattr(run_view, "history_table", lambda run, cols: t)
    eq = {"n_listener": 2, "reactions": {"E1": {"product": "X[c]", "shared_with": [], "listener_index": 0},
                                         "E2": {"product": "Y[c]", "shared_with": ["E3"], "listener_index": 1}}}
    h = _handler(_eq_cache={})
    h._model_of = lambda run: NS(facts=lambda: {"equilibrium": eq})
    got = h._equilibrium_rates(NS(name="r", times=np.array([0.0, 1.0, 3.0])))
    assert got["E1"]["net"] == 2 * 1 + 4 * 2 + 10 * 1                # the last step: one second, as every step is recorded
    assert got["E2"] == {"product": "Y[c]", "shared_with": ["E3"]}


def test_a_runs_volume_is_its_first_last_and_mean(monkeypatch):
    import viva_wholecell_explorer_builders as builders
    monkeypatch.setattr(builders, "whole_cell", lambda family: {"panels": []})
    monkeypatch.setattr(run_view.CellSeries, "available", classmethod(lambda cls, run: True))
    cs = _cell([0, 1, 2, 3], volume=[np.nan, 1.0, 1.5, 3.5])
    cs.units = {"volume": "fL"}
    h = _handler(_vol_cache={}, _cell_cache={"r": cs})
    h._run = lambda qs: NS(name="r")
    h._model_of = lambda run: NS(family="x")
    assert h._run_volume("r") == {"start": 1.0, "end": 3.5, "mean": 2.0, "unit": "µm³"}


def test_a_list_per_volume_keeps_its_rows_and_names_the_run_without_a_volume(monkeypatch):
    built = ([{"key": "end"}], [{"id": "A", "end": 10}], [], {"total": 1})
    monkeypatch.setattr(catalog, "per_volume", lambda b, own, other: b)
    h = _handler()
    h._run_volume = lambda name: None
    out = h._per_volume({"per": "um3"}, built, "r")
    assert out[:3] == built[:3] and len(out) == 4
    assert out[3] == {"total": 1, "per_volume_asked": True, "per_volume_missing": ["r"]}
    assert h._per_volume({}, built, "r") is built


def test_what_the_medium_lacks_is_listed_last():
    recipe = {"ZN": None, "NA": 5.0, "CU": 0.0, "AG": 0.0, "GLC": 22.0}
    h = _handler(index=NS(entries={}, meta={}))
    h.regulation = lambda: {"tfs": [], "media": {"condition": "basal", "conditions": {"basal": {"nutrients": "m"}}, "media": {"m": recipe}}}
    h._run = lambda qs: None
    out, _ = h._media({})
    assert [r["id"] for r in out["composition"]] == ["GLC", "NA", "ZN", "AG", "CU"]
    assert {r["id"]: r["unlimited"] for r in out["composition"]}["ZN"] is True


def test_a_run_is_compared_with_the_run_asked_for_and_with_main_when_none_is(monkeypatch):
    from viva_wholecell_explorer import server
    monkeypatch.setattr(server.checkout_mod, "has_build", lambda cache: False)
    a, b, asked = NS(name="a", meta={"cache_dir": "x"}), NS(name="b", meta={"cache_dir": "x"}), []
    h = _handler(runs={"a": a, "b": b}, models=NS())
    h._run = lambda qs: a
    h._code_diff = lambda run, ref=None: asked.append((run.name, ref and ref.name)) or {}
    assert h._differences({"ref": "b"})[1] == 200 and h._differences({})[1] == 200
    assert asked == [("a", "b"), ("a", None)]
    assert h._differences({"ref": "gone"}) == ({"error": "no run 'gone'"}, 404)


def test_a_measurement_the_run_lacks_is_shown_under_its_own_listener():
    from viva_wholecell_explorer import measurements
    col = "listeners__mass__dry_mass"
    area = measurements.field_area("mass", col, measurements.area_of("mass"))
    listener = lambda name: {"name": name, "label": name, "fields": [{"column": f"listeners__{name}__kept", "recorded": True}]}
    meas = {"areas": [{"area": area, "listeners": [listener("other"), listener("mass")]}]}
    h = _handler(models=NS(default=None))
    h._code_diff = lambda run: {"status": "pending", "listeners": {"missing": [col]}}
    h._measure_new_missing(NS(name="r"), meas)
    assert {L["name"]: [f["column"] for f in L["fields"]] for L in meas["areas"][0]["listeners"]} == {
        "other": ["listeners__other__kept"], "mass": ["listeners__mass__kept", col]}


def test_each_recorded_list_says_what_one_value_of_it_is():
    col = "listeners__x__per_thing"
    f = {"column": col, "array": True, "recorded": True}
    h = _handler(_list_cache={"r": ({col: (7, 7)}, set())}, index=NS(entries={}))
    h._model_facts = lambda run: {"sizes": {}, "ids": {}}
    h._describe_lists(NS(name="r"), {"areas": [{"area": "X", "listeners": [{"name": "x", "fields": [f]}]}]})
    assert f["per"]["n"] == 7 and f["per"]["all_zero"] is True


def test_a_metabolites_use_is_split_by_reaction_where_fluxes_were_recorded(monkeypatch):
    from viva_wholecell_explorer import server
    h = _handler(_flux_cache={"r": NS(split=lambda sp: {"reactions": [{"reaction": "R1", "rate": 2.0}]})}, index=NS(reactions={}))
    for have in (True, False):
        monkeypatch.setattr(server.MetabolismFluxes, "available", staticmethod(lambda run, have=have: have))
        got = h._metabolism_split(NS(name="r", meta={}), "A[c]")
        assert (got["reactions"][0]["rate"] == 2.0) if have else got is None
    # output without the fluxes: said
    assert h._metabolism_split(NS(name="r", meta={"parquet_dir": "/out"}), "A[c]") == {"error": "reaction fluxes not recorded in this run"}


@pytest.mark.parametrize("given, used", [({"seed": 7}, 7), ({"seed": "12"}, 12), ({"seed": ""}, 0), ({}, 0)])
def test_a_new_recording_is_made_with_the_seed_asked_for(monkeypatch, given, used):
    import threading
    import urllib.request
    from viva_wholecell_explorer import server
    seen = []
    jobs = NS(record=lambda cache, name, **kw: seen.append((name, kw["seed"])) or ({"ok": True}, 200))
    monkeypatch.setattr(server, "LINEAGE_ROOTS", [])
    monkeypatch.setattr(server.Handler, "_record_offer", lambda self: {"options": [], "media": []})
    srv = server.make_server(port=0, runs={}, index=NS(meta={"cache_dir": ""}, entries={}), jobs=jobs)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        req = urllib.request.Request(f"http://127.0.0.1:{srv.server_address[1]}/api/record", json.dumps({"name": "n", **given}).encode(),
                                     {"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=20) as r:
            assert r.status == 200
    finally:
        srv.shutdown()
        srv.server_close()
    assert seen == [("n", used)]


# ---- the lists -------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("key, row, want", [
    ("used_not_made", {"used": 5, "made": 0}, True), ("used_not_made", {"used": 5, "made": 2}, False), ("used_not_made", {"used": 0, "made": 0}, False),
    ("made_not_used", {"used": 0, "made": 5}, True), ("made_not_used", {"used": 2, "made": 5}, False),
    ("changed_molecules", {"made": 0, "used": 0}, False), ("changed_molecules", {"made": 0, "used": 3}, True), ("changed_molecules", {"made": 1}, True),
    ("never_present", {"start": 0, "end": 0}, True), ("never_present", {"start": 0, "end": 4}, False),
    ("never_present", {"start": None, "end": None}, False), ("never_present", {}, False),       # not recorded is not zero
])
def test_a_lists_filters_keep_what_their_label_says(key, row, want):
    assert bool(catalog._passes(row, key)) is want


def test_metabolisms_made_and_used_are_not_swapped():
    # R1: A -> 2 B, 3 a second; R2: B -> C, 1 a second
    mf = NS(rxn_ids=["R1", "R2"], s_rxn=np.array([0, 0, 1, 1]), s_species=np.array([0, 1, 1, 2]), s_coeff=np.array([-1.0, 2.0, -1.0, 1.0]))
    assert catalog.fba_turnover(mf, NS(rate={"R1": 3.0, "R2": 1.0})) == {0: (0.0, 3.0), 1: (6.0, 1.0), 2: (1.0, 0.0)}


def _reaction_index(types):
    rx = {f"R{k}": {"type": t, "catalysts": [], "reversible": False, "stoich": {}} for k, t in enumerate(types)}
    none = lambda rid: None
    return NS(reactions=rx, entries={}, meta={}, reaction_text=lambda rid: rid, moves=none, crossing=none, compartment_checks=none)


def test_the_reaction_list_filters_only_by_the_types_it_has(monkeypatch):
    monkeypatch.setattr(catalog, "_moved", lambda index, rid: [])
    keys = lambda types: {f["key"] for f in catalog.reactions(_reaction_index(types), {})[2] if f["key"].startswith("t:")}
    assert keys(["metabolic", "metabolic"]) == {"t:metabolic"}
    assert keys(["metabolic", "complexation"]) == {"t:metabolic", "t:complexation"}


def test_a_complex_names_its_scarcest_subunit_and_the_unrecorded_are_counted_once():
    def entry(i, kind):
        return {"kind": kind, "in_model": True, "short": i.lower(), "name": i, "compartments": [{"tag": "c", "species": f"{i}[c]"}]}
    index = NS(entries={**{c: entry(c, "complex") for c in ("PQ", "GONE")}, **{p: entry(p, "protein") for p in "PQ"}}, reactions={}, meta={})
    reg = {"complexes": {"PQ": [{"monomer": "P", "n": 4}, {"monomer": "Q", "n": 1}], "GONE": [{"monomer": "Q", "n": 1}]},
           "membership": {"P": [["P[c]", 1]], "Q": [["Q[c]", 1]]}}
    counts = {"PQ[c]": (0.0, 7.0), "P[c]": (9.0, 40.0), "Q[c]": (9.0, 15.0)}
    _, rows, _, summary = catalog.complexes(index, reg, NS(start_end=lambda: counts))
    got = {r["id"]: r for r in rows}
    assert got["PQ"]["limiting"] == "p (40 free)"                    # 40 for 4 a complex: fewer complexes than 15 for 1
    assert (got["PQ"]["start"], got["PQ"]["end"], got["PQ"]["net"]) == (0, 7, 7)
    assert got["GONE"]["start"] is None and summary["not_recorded"] == 1 and summary["never_present"] == 0


def test_an_amino_acids_constants_are_listed_with_their_values_and_the_missing_left_out():
    rows = catalog._aa_rows([{"id": "TRP", "kcat_fwd": 12.5, "ki": None, "export_km": 3.0}], lambda i: i.title())
    assert {r["id"]: r["value"] for r in rows} == {"TRP::kcat_fwd": 12.5, "TRP::export_km": 3.0}
    assert {r["name"] for r in rows} == {"Trp"} and all(r["units"] for r in rows)


def test_a_target_concentration_is_given_in_micromolar(monkeypatch):
    monkeypatch.setattr(catalog, "param_counts", lambda *a: {})
    index = NS(entries={"ATP": {"short": "ATP"}}, reactions={}, meta={})
    reg = {"sources": {"metabolite_targets": [{"species": "ATP[c]", "id": "ATP", "value": 0.0025, "label": "measured", "measured": {"x": 0.003}}]}}
    _, rows, _, _ = catalog.parameters(index, reg, {}, "metabolite_targets")
    assert rows[0]["value"] == pytest.approx(2500) and rows[0]["measured"] == "x 3e+03"


# ---- what the chat is given ------------------------------------------------------------------------------------

@pytest.mark.parametrize("values, change, note", [([10.0, 40.0], 300.0, False), ([0.0, 40.0], None, True)])
def test_only_a_first_value_of_zero_has_no_percent_change(monkeypatch, values, change, note):
    monkeypatch.setattr(ask, "_read", lambda run, column: (np.array([0.0, 1.0]), np.array(values)))
    monkeypatch.setattr(ask, "cite", lambda *a, **k: "ref")
    out = ask.summarize(NS(), None, None, "bulk:A[c]")
    assert out["values"]["change_percent"] == change and ("derived_note" in out) is note


@pytest.mark.parametrize("written, want", [("1,310", (1310.0, 0)), ("7", (7.0, 0)), ("0.25", (0.25, 2)), ("2.1e3", (2100.0, 1)), ("−3.5", (-3.5, 1))])
def test_a_written_number_is_read_with_the_decimals_it_shows(written, want):
    assert ask._parse(written) == want


# ---- flags and checks ------------------------------------------------------------------------------------------

def test_an_error_logged_once_has_no_count_and_one_logged_twice_does():
    one = 'Traceback (most recent call last):\n  File "x.py", line 1\nValueError: bad\n'
    text = lambda log: [f["text"] for f in anomalies.run_flags({}, log) if f["code"] == "log_error"]
    assert text(one) == ["Exception logged during the run: ValueError: bad"]
    assert text(one * 2) == ["Exception logged during the run (2×): ValueError: bad"]


@pytest.mark.parametrize("lost, ok", [(0, True), (40, False)])
def test_transcription_factor_binding_is_checked_wherever_it_was_recorded(lost, ok):
    n = 101
    bound = -np.full(n, 5)
    released = np.concatenate([[0], np.full(n - 1, 5)])
    released[1:1 + lost] = 4
    of = {"ecoli-tf-unbinding": released, "ecoli-tf-binding": bound}
    run = NS(species_index={"T[c]": 0}, writers=[1], writer_delta=lambda sid, w: of[w])
    got, said = datachecks.check_tf_binding(run, {"regulation": {"tfs": [{"species": "T[c]", "gene": "tetR"}]}})
    assert got is ok and ("60%" in said and "tetR" in said if lost else "100%" in said)


# ---- the metabolic network -------------------------------------------------------------------------------------

def _reply(**attrs):
    h = NS(**attrs)
    h._json = lambda body, code=200: (body, code)
    return h


def test_a_flux_not_recorded_at_a_step_is_blank_not_zero(monkeypatch):
    v = np.array([[1.23456, np.nan, 0.0], [np.nan, -2.0, 7.0]])
    monkeypatch.setattr(network_routes, "_spec", lambda h: {})
    monkeypatch.setattr(network_routes, "_kept", lambda run: True)
    monkeypatch.setattr(network_routes, "_network", lambda h, run, spec: {"net": {}})
    monkeypatch.setattr(network_routes, "_flux", lambda h, run, net: (["R1", "R2"], v, [0.0, 1.0, 2.0], None))
    h = _reply(_run=lambda qs: NS(name="r"))
    body, _ = network_routes.frames(h, {"i": "0", "n": "3"})
    assert body == {"i": 0, "rows": [[1.235, None], [None, -2.0], [0, 7.0]]}
    assert network_routes.frames(h, {"i": "1", "n": "1"})[0] == {"i": 1, "rows": [[None, -2.0]]}


def test_a_models_pathway_list_is_read_where_it_is_kept(tmp_path):
    spec = {"pathways": {"file": "p.json"}}
    assert network_routes._pathways(NS(index_dir=tmp_path), spec)[0] is None
    (tmp_path / "local").mkdir()
    (tmp_path / "local" / "p.json").write_text('{"glycolysis": ["R1"]}')
    assert network_routes._pathways(NS(index_dir=tmp_path), spec)[0] == {"glycolysis": ["R1"]}


def test_the_networks_layout_is_kept_in_the_index_folder_not_the_models(tmp_path):
    cache, idx = tmp_path / "cache", tmp_path / "idx"
    cache.mkdir()
    model = NS(index=NS(meta={"sim_data_sha256": "kept-where"}, entries={}, reactions={}), index_dir=str(idx), cache=str(cache),
               facts=lambda: {"metabolism": {"reaction_stoich": {"R1": {"A[c]": -1, "B[c]": 1}, "R2": {"B[c]": -1, "C[c]": 1}}}})
    h = NS(models=NS(for_run=lambda run: model), _model_name=lambda: "m")
    assert set(network_routes._network(h, None, {})["net"]) == {"R1", "R2"}
    assert _files(cache) == [] and any("network_layout_" in f for f in _files(idx))


# ---- the right run, and nothing written beside it --------------------------------------------------------------

def test_a_recorded_generation_opens_its_own_lineage_not_one_whose_name_begins_the_same(tmp_path, monkeypatch):
    monkeypatch.setattr(recorded, "RecordedRun", lambda path, gen, root: (path, gen))
    rows = [{"name": "wt_long", "path": "/long"}, {"name": "wt", "path": "/wt"}]
    assert recorded.open_recorded(recorded.run_name("wt", 2), rows, tmp_path) == ("/wt", 2)
    assert recorded.open_recorded(recorded.run_name("w", 2), rows, tmp_path) is None


def _files(d):
    return sorted(str(p.relative_to(d)) for p in Path(d).rglob("*"))


def test_opening_a_recorded_generation_writes_nothing_in_its_lineage(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    lin = tmp_path / "runs" / "lin"
    lin.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 1.0], "generation": [1, 1], "agent_id": ["0", "0"],
                             "listeners__mass__dry_mass": [300.0, 301.0]}), lin / "distilled.pq")
    (lin / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": "lin", "seed": 0},
                                                      "gens": [{"gen": 1, "agent_id": "0", "divided": True}]}))
    before = _files(tmp_path / "runs")
    r = recorded.RecordedRun(lin, 1, tmp_path / "derived")
    assert r.dir.parent == tmp_path / "derived" and _files(tmp_path / "runs") == before


def _database(d):
    d.mkdir()
    con = sqlite3.connect(d / "runs.db")
    con.execute("CREATE TABLE history (simulation_id TEXT, step INTEGER, global_time REAL, state TEXT)")
    con.executemany("INSERT INTO history VALUES ('s', ?, ?, ?)", [(k, float(k), json.dumps({"x": 1.5 * k})) for k in range(3)])
    con.commit()
    con.close()
    return d / "runs.db"


def test_a_database_is_opened_for_reading_only(tmp_path):
    db = _database(tmp_path / "study")
    con = sqlite3.connect(stores._ro_uri(db), uri=True)
    try:
        assert con.execute("SELECT count(*) FROM history").fetchone() == (3,)
        with pytest.raises(sqlite3.OperationalError, match="readonly"):
            con.execute("DELETE FROM history")
    finally:
        con.close()


def test_converting_a_database_works_only_in_the_explorers_own_folder(tmp_path, monkeypatch):
    db, made, real = _database(tmp_path / "study"), [], tempfile.mkdtemp
    monkeypatch.setattr(tempfile, "mkdtemp", lambda *a, **k: made.append(real(*a, **k)) or made[-1])
    dest = tmp_path / "converted"
    dest.mkdir()
    lin = stores.convert_sqlite_simulation(db, "s", dest)
    assert Path(lin).is_relative_to(dest) and made and all(Path(p).is_relative_to(dest) for p in made)
    assert _files(tmp_path / "study") == ["runs.db"]


@pytest.mark.parametrize("vals, kind", [([[1, 2], [3]], "int64"), ([[1, 2.5], [3]], "double"), ([[1.5], None], "double")])
def test_a_list_of_whole_and_decimal_numbers_is_kept_whole(vals, kind):
    col = stores._sqlite_column(vals)
    assert str(col.type.value_type) == kind and col.to_pylist() == vals


def test_a_small_chart_gets_the_value_of_every_recorded_step():
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries.__new__(ExpressionSeries)
    s.times = np.arange(130, dtype=float)
    vals, have = np.arange(130) / 2, np.arange(130) != 7
    got = s._bins(vals, have, 60, steps=True)["steps"]
    assert got == [None if i == 7 else i / 2 for i in range(130)]
    assert "steps" not in s._bins(vals, have, 60)
