"""What a page, a list or a recording says, where a small slip in the code would change it or break it without any
other test noticing: each against a small made-up model or run."""
from __future__ import annotations

import json
import sys
import threading
import urllib.error
import urllib.request
from types import ModuleType
from types import SimpleNamespace as NS

import numpy as np
import pytest

from viva_wholecell_explorer import (catalog, comparison_routes, ledger, metabolism_routes, network, network_routes, param_flow,
                                     player_routes, replays, run_view, samples, server)


def _of(cls, **attrs):
    """An object of ``cls`` holding only ``attrs``: what the one method under test reads."""
    x = cls.__new__(cls)
    x.__dict__.update(attrs)
    return x


def _reply(**attrs):
    return NS(_json=lambda body, code=200: (body, code), **attrs)


def _ask(path, monkeypatch, **handler):
    """The server's reply to one request, its handler answering ``handler`` for what it would look up."""
    for k, v in handler.items():
        monkeypatch.setattr(server.Handler, k, v, raising=False)
    monkeypatch.setattr(server, "LINEAGE_ROOTS", [])
    index = NS(meta={"cache_dir": ""}, entries={"A": {"in_model": True, "compartments": ["c", "p"]}}, reactions={"R": {}})
    srv = server.make_server(port=0, runs={}, index=index)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}{path}", timeout=20) as r:
            return json.load(r)
    finally:
        srv.shutdown()
        srv.server_close()


# ---- names and links -------------------------------------------------------------------------------------------

def test_a_molecule_is_named_only_where_its_name_says_more_than_its_id():
    entries = {"A": {"name": "A", "gene": {"symbol": "abcA"}}, "B": {"name": "protein B"}}
    h = NS(index=NS(entries=entries))
    assert comparison_routes._names(h, {"molecules": ["A[c]", "B[c]", "C[c]"]}) == {
        "A[c]": {"id": "A", "gene": "abcA"}, "B[c]": {"id": "B", "name": "protein B"}, "C[c]": {"id": "C"}}


def _escher():
    node = lambda x, **k: {"node_type": "metabolite", "x": x, "y": 0, **k}                                  # noqa: E731
    line = {"segments": {"s": {"from_node_id": "1", "to_node_id": "2"}}}
    return [{}, {"canvas": {}, "nodes": {"1": node(0, bigg_id="glc_c"), "2": node(9, bigg_id="g6p_c"), "3": node(5, bigg_id="atp_c")},
                 "reactions": {"1": {"bigg_id": "HEX1", "name": "hexokinase", **line}, "2": {"bigg_id": "PGI", **line}}}]


def test_a_reaction_on_the_map_has_its_name_and_its_id_only_without_one():
    assert [(r["id"], r["name"]) for r in metabolism_routes._drawing(_escher())["reactions"]] == [("HEX1", "hexokinase"), ("PGI", "PGI")]


def test_a_metabolite_on_the_map_opens_the_models_own_compounds(tmp_path, monkeypatch):
    (tmp_path / "map.json").write_text(json.dumps(_escher()))
    (tmp_path / "same.json").write_text(json.dumps({"reactions": {"R1": [["HEX1", 1]]}, "metabolites": {"GLC": "glc", "ALPHA-GLC": "glc", "G6P": "g6p", "NAD": "nad"}}))
    spec = {"dir": str(tmp_path), "mapping": "same.json", "maps": [{"file": "map.json", "title": "a map"}]}
    monkeypatch.setattr(metabolism_routes, "_spec", lambda h: spec)
    monkeypatch.setattr(run_view.MetabolismFluxes, "available", staticmethod(lambda run: True))
    mf = NS(rxn_ids=["R1"], flux_t=np.array([[1.0, 2.0]]), row_time=[0.0, 1.0], ex_ids={}, ex_t=np.zeros((0, 2)))
    body, code = metabolism_routes.get(_reply(_run=lambda qs: NS(name="r", meta={}), _flux_cache={"r": mf}), {})
    # drawn and in the model; atp is drawn only, nad is the model's only
    assert code == 200 and body["metabolites"] == {"glc": ["GLC", "ALPHA-GLC"], "g6p": ["G6P"]}


def test_groups_of_linked_reactions_are_numbered_in_their_order():
    group = lambda i, *rx: {"id": i, "name": None, "kind": "connected", "section": "x", "reactions": list(rx)}        # noqa: E731
    alone = {"id": "alone", "name": "alone", "kind": "alone", "section": "alone", "reactions": ["R9"]}
    secs = network.sections([group("a", "R1", "R2", "R3"), group("b", "R4", "R5"), alone])
    assert [(s.get("short"), s["reactions"]) for s in secs] == [("1", ["R1", "R2", "R3"]), ("2", ["R4", "R5"]), (None, ["R9"])]
    only = network.sections([group("a", "R1", "R2"), alone])
    assert all("short" not in s for s in only)                         # one group needs no number


def test_a_reactions_page_names_its_parent_and_its_other_forms():
    forms = ["R", "R (a)", "R (b)"]
    index = NS(reactions={r: {} for r in forms}, reaction_text=lambda r: r, instances_of=lambda base: forms if base == "R" else [],
               reaction=lambda r: {"id": r, "type": "transport", "base": None if r == "R" else "R", "catalysts": [{"short": f"enzyme of {r}"}]})
    h = _of(server.Handler, model=NS(index=index), index=index, catalog=None, regulation=None)
    h._rates_for, h._run, h._enrich = lambda qs, out: (None, None), lambda qs: None, lambda r, rates, run: r
    out, code = h._reaction({"id": "R (a)"})
    assert code == 200 and out["parent"] == "R"
    assert out["instances"] == [{"id": r, "catalysts": [f"enzyme of {r}"]} for r in ("R", "R (b)")]
    assert "parent" not in h._reaction({"id": "R"})[0]


# ---- what was not recorded -------------------------------------------------------------------------------------

def test_a_complex_with_a_form_the_run_did_not_record_is_followed_without_its_free_copies(monkeypatch):
    t = [0.0, 1.0, 2.0]
    counts = {"C[c]": np.array([4, 0, 7])}                             # C[p] is the model's, not in this run
    monkeypatch.setattr(run_view.CellSeries, "available", classmethod(lambda cls, run: True))
    for name, f in (("_spec", lambda h: {}), ("_series", lambda *a: NS(time=t)), ("_other_build", lambda *a: False), ("_where", lambda *a: None),
                    ("_protein", lambda *a: {"free": np.array([5.0, 2.0, 9.0]), "units": [], "factors": {}, "steps": []}), ("_FOCUS", {})):
        monkeypatch.setattr(player_routes, name, f)
    reg = {"monomers": {"P": {"cistron": 0}}, "tu_index": {}, "cistron_index": {}, "complexes": {"C": [{"monomer": "P", "n": 2}]}, "tfs": [],
           "complex_membership": {"C": [["C[c]", 1], ["C[p]", 1]]}}
    h = _reply(_run=lambda qs: NS(name="r", times=t, bulk_counts=counts.get), regulation=lambda: reg, index=NS(entries={}),
               _series_of=lambda run: NS(complex_total=lambda e: (np.array([6.0, 1.0, 8.0]), None)))
    body, code = player_routes.focus(h, {"id": "C"})
    steps = {s["key"]: s["v"] for s in body["steps"]}
    assert code == 200 and "protein_free" not in steps and "free" in body["not_recorded"] and steps["protein"] == [6, 1, 8]
    assert steps["could_make"] == [2, 1, 4]                            # two P in each


def test_a_complexation_reaction_says_its_events_only_where_they_are_known():
    h = _of(server.Handler, regulation=lambda: {"sources": {"reactions": {"complexation": {"file": "f"}}}})
    for events, want in ((None, {"file": "f"}), ({"by_id": {"other": 3}, "minutes": 2}, {"file": "f"}),
                         ({"by_id": {"RX": 3}, "minutes": 2}, {"file": "f", "events": 3, "minutes": 2})):
        h._complexation_events = lambda run, e=events: e
        assert h._enrich({"id": "RX", "type": "complexation"}, None)["complexation"] == want


def _history(tmp_path):
    """A lineage of two generations that kept its full history, the first one divided."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    lin = tmp_path / "x" / "history" / "experiment_id=x" / "variant=0" / "lineage_seed=0"
    mass = {1: [3.0, 9.0, 6.0], 2: [20.0, 10.0]}
    for g, v in mass.items():
        d = lin / f"generation={g}" / f"agent_id={'0' * g}"
        d.mkdir(parents=True)
        # written last tick first: the order is the clock's, not the file's
        pq.write_table(pa.table({"global_time": [60.0 * k for k in range(len(v))][::-1], "listeners__m__mass": v[::-1],
                                 "bulk__id": [["A[c]"]] * len(v), "bulk__count": [[1]] * len(v)}), d / "0.pq")
    return lin, mass


@pytest.mark.parametrize("at, pick", [("birth", 0), ("division", -1)])
def test_a_lineages_property_is_read_in_the_order_of_its_clock(tmp_path, at, pick):
    lin, mass = _history(tmp_path)
    s = samples.settings({"at": at, "incomplete": True})
    got = samples.lineage_properties(lin, s, ["col:listeners__m__mass"])
    assert got == {"col:listeners__m__mass": np.mean([v[pick] for v in mass.values()])}


def test_generations_with_no_counts_are_said_to_have_none(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    d = tmp_path / "lin"
    d.mkdir()
    pq.write_table(pa.table({"global_time": [0.0, 60.0], "generation": [1, 1], "agent_id": ["0", "0"], "a": [5.0, 7.0]}), d / "distilled.pq")
    (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"a": "A[c]"}}))
    (d / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": "lin", "seed": 0}, "gens": [
        {"gen": g, "agent_id": "0" * g, "divided": True} for g in (1, 2)]}))
    ids, v = samples.lineage_trajectories(d, samples.settings({"last_gen": 1}), bins=2)
    assert ids == ["A[c]"] and v.tolist() == [[5.0], [7.0]]
    with pytest.raises(samples.NotRecorded, match="no molecule counts in the generations asked for"):
        samples.lineage_trajectories(d, samples.settings({"first_gen": 2}), bins=2)


# ---- the server's own answers ----------------------------------------------------------------------------------

def test_the_network_past_the_runs_end_is_its_last_time_step(monkeypatch):
    v = np.array([[1.0, 5.0, 3.0]])
    for name, f in (("_spec", lambda h: {}), ("_kept", lambda run: True), ("_network", lambda *a: {"net": {}}),
                    ("_flux", lambda *a: (["R1"], v, [0.0, 1.0, 2.0], None))):
        monkeypatch.setattr(network_routes, name, f)
    h = _reply(_run=lambda qs: NS(name="r"))
    for asked in ("2", "99"):
        assert network_routes.frames(h, {"i": asked, "n": "1"})[0] == {"i": 2, "rows": [[3.0]]}


@pytest.mark.parametrize("processes, said", [({"a": {}, "b": {}, "c": {}}, 3), ({}, None), (None, None)])
def test_the_model_page_says_how_many_processes_there_are_or_nothing(monkeypatch, processes, said):
    cat = lambda: None if processes is None else {"processes": processes}                                   # noqa: E731
    got = _ask("/api/how", monkeypatch, _supports=lambda self: {"pipeline": True, "parca": False}, _model_name=lambda self: "m",
               _use=lambda self, model: self.__dict__.update(model=NS(pipeline=lambda: {"steps": []}), index=model.index, catalog=cat))
    assert got["n_processes"] == said and got["n_species"] == 2 and got["n_reactions"] == 1


def test_a_time_steps_trace_is_given_for_a_run_that_kept_its_order(monkeypatch):
    run = NS(name="r", has_order=True, species_index={"A[c]": 0}, tick_trace=lambda sp, tick: {"species": sp, "tick": tick})
    monkeypatch.setattr(server.Handler, "_run", lambda self, qs: run)
    assert _ask("/api/tick-trace?species=A%5Bc%5D&tick=4", monkeypatch) == {"species": "A[c]", "tick": 4}
    run.has_order = False
    with pytest.raises(urllib.error.HTTPError) as e:
        _ask("/api/tick-trace?species=A%5Bc%5D&tick=4", monkeypatch)
    assert e.value.code == 404


def test_a_mass_fraction_says_which_processes_read_it_or_that_none_does(monkeypatch):
    rows = [{"id": "protein", "src_rec": {"starts": ["col:protein"]}}, {"id": "unread", "src_rec": {"starts": ["col:unread"]}}, {"id": "no source"}]
    monkeypatch.setattr(catalog, "parameters", lambda *a: ([catalog.col("name", "Name", "text")], rows, [], {}))
    monkeypatch.setattr(param_flow, "flow", lambda graph, starts: starts)
    reads = {"col:protein": [{"label": "Growth", "path": "growth", "settings": ["s"], "via": [], "when": None}]}
    monkeypatch.setattr(param_flow, "in_cell", lambda graph, flow, procs: {"processes": reads.get(flow[0], [])})
    index = NS(meta={}, entries={})
    h = _of(server.Handler, model=NS(index=index), index=index, catalog=lambda: {"processes": {}}, regulation=lambda: {}, _catalog_cache={})
    h._rates_for, h._param_graph = lambda qs, out: (None, None), lambda: {}
    got = h._catalog_rows("parameters", {"sub": "mass_fractions"})[0][1]
    unread = "column not read by the model (see its source)"
    assert [(r["id"], r["used_text"], len(r["used"])) for r in got] == [("protein", "Growth", 1), ("unread", "", 0), ("no source", unread, 0)]


def test_the_parameters_that_differ_are_counted_once_each(monkeypatch):
    one, two, same = [k for k, *_ in catalog.PARAM_SUBS][:3]
    diff = {"model": {"inputs": [{"sub": one}, {"sub": one}], "refit": [{"sub": two}]}}
    monkeypatch.setattr(catalog, "overlay_setup", lambda built, d, kind, sub: built)
    monkeypatch.setattr(catalog, "param_counts", lambda *a: {})
    monkeypatch.setattr(server.checkout_mod, "default", lambda: None)
    monkeypatch.setattr(server.checkout_mod, "family_of", lambda checkout: None)
    monkeypatch.setattr(param_flow, "list_values", lambda family: {})
    h = _of(server.Handler, index=NS(meta={}, entries={}), catalog=lambda: {}, regulation=lambda: {}, models=NS(compared={}))
    h._supports, h._differences, h._recorded_for = lambda: {"parca": True}, lambda qs: (diff, 200), lambda qs: (None, None)
    h._catalog_rows = lambda kind, qs: (([], [], [], {"total": 0}), None)
    said, code = h._catalog({"kind": "parameters", "ref": "main", "sub": one})
    differ = {x["key"]: x["differ"] for x in said["subs"]}
    assert code == 200 and (differ[one], differ[two], differ[same]) == (2, 1, 0)


def _efficiencies(order):
    """Four measured proteins, two of them alike, and two the model gave the average; in the order asked for."""
    from viva_wholecell_explorer_builders.v2ecoli.regulation import rank_efficiencies
    te = {"low": (0.5, "measured"), "a": (2.0, "measured"), "b": (2.0, "measured"), "high": (3.0, "measured"),
          "filled": (1.875, "default (mean of measured)"), "filled too": (1.875, "default (mean of measured)")}
    reg = {"monomers": {i: {"translation_efficiency": te[i][0]} for i in order(te)},
           "sources": {"monomers": {i: {"te": {"kind": k}} for i, (_, k) in te.items()}}}
    rank_efficiencies(reg)
    return reg


@pytest.mark.parametrize("order", [list, lambda te: list(te)[::-1], sorted])
def test_an_efficiency_is_ranked_among_the_measured_ones_and_equal_ones_alike(order):
    reg = _efficiencies(order)
    assert {i: m["te_percentile"] for i, m in reg["monomers"].items()} == {
        "low": 0, "a": 0.25, "b": 0.25, "high": 0.75, "filled": None, "filled too": None}
    assert reg["te_ranked"] == 4


def test_no_efficiency_is_ranked_where_the_model_does_not_say_which_were_measured():
    from viva_wholecell_explorer_builders.v2ecoli.regulation import rank_efficiencies
    reg = {"monomers": {"a": {"translation_efficiency": 1.0}, "b": {"translation_efficiency": 2.0}}, "sources": {}}
    rank_efficiencies(reg)
    assert [m["te_percentile"] for m in reg["monomers"].values()] == [None, None] and reg["te_ranked"] == 0


def test_the_protein_list_gives_a_percentile_only_to_the_measured_ones():
    reg = _efficiencies(list)
    for k, m in enumerate(reg["monomers"].values()):
        m.update(cistron=k, half_life_min=20.0)
    reg.update(tus=[], tfs=[], cistrons=[{"tus": [], "gene_id": i} for i in reg["monomers"]])
    rows = catalog.proteins(NS(entries={}, meta={}, reactions={}), reg)[1]
    assert {r["id"]: r["te_pct"] for r in rows} == {"low": 0, "a": 25, "b": 25, "high": 75, "filled": None, "filled too": None}


# ---- recordings ------------------------------------------------------------------------------------------------

def test_a_request_for_one_molecule_is_recorded_and_one_for_none_is_not():
    kept = []
    rec = _of(ledger.LedgerRecorder, unparsed=0, requests=NS(add=lambda **k: kept.append(k)), _now=lambda: 7)
    rec._record_request(2, [(np.array([0, 1, 2]), np.array([1, 0, 5]))])
    assert [(k["tick"], k["writer"], k["idx"].tolist(), k["amount"].tolist()) for k in kept] == [(7, 2, [0, 2], [1, 5])]


@pytest.mark.parametrize("asked, overrides", [({"options": [{"key": "more"}], "config_overrides": {"p.k": 3}}, {"p.k": 3}),
                                              ({"options": [{"key": "more"}]}, {})])
def test_a_recording_says_the_options_and_settings_it_was_made_with(tmp_path, monkeypatch, asked, overrides):
    monkeypatch.setitem(sys.modules, "v2ecoli", ModuleType("v2ecoli"))
    sys.modules["v2ecoli"].build_composite = None

    class Recording:
        def __init__(self, comp, log=print): pass
        def __enter__(self): return self
        def __exit__(self, *exc): return False
        def checkpoint(self, done): return True
        def finish(self, out_dir, **kw): return kw["extra_meta"]
    monkeypatch.setattr(ledger, "Recording", Recording)
    meta = ledger.record_run(tmp_path / "cache", tmp_path / "out", duration=2.0, chunk=1.0, parquet=False,
                             build=lambda: NS(run=lambda step: None, state={"agents": {"0": {}}}), **asked)
    assert meta["record_options"] == asked["options"] and meta["config_overrides"] == overrides


@pytest.mark.parametrize("generation, again", [(1, "generation 0 again"), (2, "generations 0–1 again"), (4, "generations 0–3 again")])
def test_a_replay_of_a_sweep_says_which_generations_it_runs_again(tmp_path, monkeypatch, generation, again):
    monkeypatch.setattr(replays, "_workflow_branch", lambda config, variant, seed: {"variant_name": "baseline", "overrides": {}})
    wf = {"root": str(tmp_path), "variant": 0, "seed": 1, "branch_key": "b", "run_identity": {}, "record": {"config": {"generations": 5}}}
    plan = replays.exact_plan({"path": str(tmp_path)}, generation, workflow=wf)
    assert again in next(c["detail"] for c in plan["checks"] if c["key"] == "start")
