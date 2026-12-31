"""What the server's plots and panels say of a run: each number worked out by hand from a few made-up time steps. Needs no
model."""
from __future__ import annotations

from types import SimpleNamespace as NS

import numpy as np
import pytest
from server_parts import handler, recorded

from viva_wholecell_explorer import server

REG = {"tfs": [{"id": "CPX[c]", "gene": "trpR", "species": "CPX[c]"}, {"id": "X[c]", "gene": None, "species": "X[c]"}],
       "tus": [{"id": "TU1[c]"}, {"id": "TU2[c]"}]}


def _run(times=(1.0, 2.0), **more):
    return NS(**{"name": "r", "times": np.array(times), "meta": {}, **more})


# ---- transcription factors -------------------------------------------------------------------------------------

def test_the_factors_bound_are_named_by_their_gene_most_bound_first(monkeypatch):
    bound = {0: np.array([1, 3]), 1: np.array([5, 5]), 2: np.array([])}
    monkeypatch.setattr(server.regulation_mod, "ExpressionSeries", lambda run, reg: NS(bound_per_tick=bound.get))
    reg = dict(REG, tfs=[*REG["tfs"], {"id": "Y[c]", "species": "Y[c]"}])
    h = handler(_run=lambda qs: qs["run"], regulation=lambda: reg, index=NS(entries={"X": {"name": "factor X"}}))
    run = _run(writer_delta=1, writers=[{}])
    got, code = h._tf_bound({"run": run})
    assert code == 200 and [(t["name"], t["gene"], t["mean"], t["max"], t["series"]) for t in got["tfs"]] == [("factor X", "", 5, 5, [5, 5]), ("TrpR", "trpR", 2, 3, [1, 3])]
    for unfit in (_run(writers=[{}]), _run(writer_delta=1), _run(writer_delta=1, writers=[])):
        assert h._tf_bound({"run": unfit})[0].get("none")
    h.regulation = None
    assert h._tf_bound({"run": run})[0].get("none")


def test_where_a_factor_is_bound_is_given_by_unit_and_time(monkeypatch):
    P = "listeners__rna_synth_prob__bound_TF_"
    recorded(monkeypatch, {"global_time": [0.0, 1.0, 2.0], P + "indexes": [[], [0, 0, 1], [0]], P + "coordinates": [[], [10, 10, 7], [10]],
                           P + "domains": [[], [0, 1, 0], [2]], P + "TUs": [[], [1, 1, 0], [1]]})
    h = handler(_run=lambda qs: _run(), regulation=lambda: REG, TFPOS_BINS=2, _replichores=lambda run: [100, 100])
    listed, code = h._tf_positions({})
    assert code == 200 and [(t["name"], t["promoters"]) for t in listed["tfs"]] == [("TrpR", 1), ("X[c]", 1)]
    got, code = h._tf_positions({"tf": "0"})
    # two steps in the second half: 2 copies, then 1; on domains 0 and 1, then 2
    assert code == 200 and got["rows"] == [[10, "TU2[c]", [[1, 1.5, 0b111]]]] and got["name"] == "TrpR"


# ---- polymerases and forks -------------------------------------------------------------------------------------

P = "listeners__rnap_data__active_rnap_"


def _polymerases(monkeypatch, coordinates, **more):
    n = [list(range(len(c))) for c in coordinates]
    recorded(monkeypatch, {"global_time": [float(i) for i in range(len(coordinates))], P + "coordinates": coordinates, P + "domain_indexes": [[0] * len(c) for c in n],
                           P + "unique_indexes": n})
    return handler(_replichores=lambda run: more.get("replichores"), RNAP_BINS=(2, 4))._rnap_build(_run(times=range(len(coordinates))))


def test_a_polymerase_at_the_very_end_of_the_chromosome_is_in_its_last_stretch(monkeypatch):
    got = _polymerases(monkeypatch, [[], [100, -100], [100]], replichores=[100, 100])
    # both steps fall in the second half of the run; no step was listed in the first
    assert got["all"] == [None] * 4 + [50, 0, 0, 100] and (got["n"], got["max_cell"]) == ([2, 1], 1)


def test_without_the_chromosomes_lengths_the_furthest_polymerases_stand_for_them(monkeypatch):
    assert _polymerases(monkeypatch, [[], [100, -50]])["replichores"] == [100, 50]


def _generation(tmax, cells, stable):
    return {"nb": 2, "ny": 1, "tmax": tmax, "all": cells, "stable": stable, "domains": [1, 2], "t": [tmax], "n": [4], "n_stable": [1], "replichores": [5, 5]}


def test_a_lineages_polymerases_are_laid_end_to_end():
    runs = {1: _generation(10.0, [100, None], [50, None]), 2: _generation(10.0, [300, 200], [100, 0])}
    h = handler(_lineage_runs=lambda key: ({"label": "L", "run_name": "l"}, [(g, NS(name=str(g))) for g in runs]), _rnap_build=lambda r: runs[int(r.name)], LIN_NB=4)
    for _ in range(2):                                                     # the second time as remembered
        got, code = h._lineage_rnap("lineage:/l")
        assert code == 200 and (got["all"], got["stable"], got["max_cell"]) == ([100, None, 300, 200], [50, None, 100, 0], 3)
        assert (got["t"], got["divisions"], got["domains"]) == ([10, 20], [10], [1, 2, 1, 2])


def test_a_lineages_forks_are_laid_end_to_end():
    d = {"t": [1.0, 2.0], "c": [5, 6], "d": [0, 0], "tmax": 2.0, "replichores": [9, 9]}
    h = handler(_lineage_runs=lambda key: ({"label": "L", "run_name": "l"}, [(1, None), (2, None)]), _forks_of=lambda r: (d, 200))
    for _ in range(2):
        got, code = h._lineage_forks("lineage:/l")
        assert code == 200 and (got["t"], got["c"], got["divisions"]) == ([1, 2, 3, 4], [5, 6, 5, 6], [2])


# ---- ribosomes, growth, metabolites at a target ----------------------------------------------------------------

def test_the_ribosomes_started_are_those_of_the_checked_steps(monkeypatch, tmp_path):
    recorded(monkeypatch, {"global_time": [1.0, 2.0, 3.0, 4.0, 5.0], "listeners__ribosome_data__did_initialize": [1, 3, 5, 7, 100]})
    h = handler(_run=lambda qs: _run(times=[1.0, 2.0, 3.0, 4.0], dir=tmp_path), _series_of=lambda run: None, GROWTH_BINS=2)
    for _ in range(2):
        got, code = h._ribosomes({"run": "r"})
        assert code == 200 and got["ticks"] == 4 and got["totals"] == {"started": 16} and got["series"]["started"] == [2, 6] and got["raw"]["started"] == [1, 3, 5, 7]


def test_growth_is_read_to_the_last_checked_step_or_whole_when_none_is_known(monkeypatch):
    recorded(monkeypatch, {"global_time": [1.0, 2.0, 3.0], "listeners__growth_limits__net_charged": [[1], [2], [3]]})
    h = handler(_model_facts=lambda run: {})
    assert [h._growth_read(_run(times=t))["time"].tolist() for t in ([1.0, 2.0], [])] == [[1, 2], [1, 2, 3]]


def test_a_metabolite_at_a_target_says_only_what_was_recorded(monkeypatch):
    recorded(monkeypatch, {"global_time": [1.0, 2.0], "listeners__fba_results__target_concentrations": [[2.0], [4.0]]})
    flags = {"flags": {"metabolism_molecules": ["A[c]"], "homeostatic_molecules": ["A[c]"]}}
    got, _ = handler(_run=lambda qs: _run(), _model_of=lambda run: NS(catalog=lambda: flags, regulation=lambda: {}))._homeostatic({"id": "A"})
    assert (got["target_mean"], got["objective_mean"], got["shadow_mean"]) == (3, None, None)


# ---- transcription units ---------------------------------------------------------------------------------------

def _unit(uid, at, length, forward, cistrons, **more):
    return {"id": uid, "coordinate": at, "length": length, "forward": forward, "cistrons": cistrons, "tfs": [], **more}


def test_a_units_schematic_places_its_genes_and_says_what_each_makes():
    geo = lambda start, length, forward, kind: {"start": start, "length": length, "forward": forward, "kind": kind, "ribosomal_protein": False}       # noqa: E731
    reg = {"tu_index": {"TU1": 0, "TU2": 1}, "monomers": {"P": {"cistron": 0}}, "tfs": [], "replichores": [9, 9],
           "tus": [_unit("TU1[c]", 100, 50, True, [0, 1, 2, 3]), _unit("TU2[c]", 140, 30, False, [0], is_rRNA=True)],
           "cistrons": [{"id": "g0_RNA", "gene_id": "g0", "tus": [0, 1]}, {"id": "g1_RNA", "gene_id": "g1", "tus": [0]}, {"id": "g2_RNA", "gene_id": "g2", "tus": [0]},
                        {"id": "no place", "gene_id": "g3", "tus": [0]}]}
    roles = {"tu": {"TU1": {"type": "mixed", "unprocessed": True}}, "mature": {"g1_RNA"}, "made_from": {},
             "cistrons": {"g0_RNA": geo(100, 20, True, "mRNA"), "g1_RNA": geo(130, 10, True, "tRNA"), "g2_RNA": geo(150, 5, False, "tRNA")}}
    h = handler(regulation=lambda: reg, index=NS(entries={"P": {"short": "PrtP"}}), _rna_roles=lambda: roles, _genes=lambda: {"g0": {"symbol": "abcA"}})
    got, _ = h._tu_structure({"id": "TU1[c]"})
    assert (got["from"], got["to"], got["type"], got["unprocessed"]) == (100, 150, "mixed", True)
    assert [(g["symbol"], g["from"], g["to"], [m["name"] for m in g["makes"]]) for g in got["genes"]] == [
        ("abcA", 100, 120, ["PrtP"]), ("g1", 130, 140, ["g1_RNA"]), ("g2", 145, 150, [])]
    assert [(o["id"], o["from"], o["to"], o["shared"]) for o in got["others"]] == [("TU2", 110, 140, ["abcA"])]
    assert h._tu_structure({"id": "TU2"})[0]["type"] == "rRNA" and h._tu_structure({"id": "TU9"}) == ({"none": True}, 200)


def test_a_units_starts_are_read_where_the_run_has_them():
    reg = {"tu_index": {"TU1[c]": 4}}
    h = handler(_run=lambda qs: _run(), regulation=lambda: reg, _series_of=lambda run: NS(tu_ticks=lambda u: {"unit": u}))
    assert h._tu_ticks({"id": "TU1"}) == ({"unit": 4}, 200) and h._tu_ticks({"id": "TU9"}) == ({"none": True}, 200)
    h._series_of = lambda run: None
    assert h._tu_ticks({"id": "TU1"}) == ({"none": True}, 200)


def test_only_an_rrna_unit_has_rrna_being_made():
    reg = {"tus": [{"id": "TU1[c]", "rrna_pos": 2}, {"id": "TU2[c]", "rrna_pos": -1}, {"id": "A[c]", "rrna_pos": 0}]}
    h = handler(regulation=lambda: reg, _series_of=lambda run: NS(rrna=lambda kind, pos: {"at": pos}))
    assert [h._tu_rrna(None, x) for x in ("TU1[c]", "TU2[c]", "A[c]", "TU9[c]")] == [{"at": 2}, None, None, None]
    h.regulation = None
    assert h._tu_rrna(None, "TU1[c]") is None


# ---- reactions -------------------------------------------------------------------------------------------------

def test_a_process_reports_only_about_a_run():
    p = {"path": "p", "writes_listeners": ["mass"]}
    assert handler()._reports_of(None, p) == [] == handler()._reports_of(_run(), {"path": "p"})


def test_rates_are_given_only_for_a_run_of_this_very_model(monkeypatch):
    monkeypatch.setattr(server.MetabolismFluxes, "available", staticmethod(lambda run: True))
    monkeypatch.setattr(server, "ReactionRates", lambda run, kinetic: "rates")
    runs = {"same": _run(name="same", meta={"sim_data_sha256": "1"}), "other": _run(name="other", meta={"sim_data_sha256": "2"})}
    h = handler(runs=runs, index=NS(meta={"sim_data_sha256": "1"}), catalog=lambda: {})
    assert [h._rates_for({"run": r}, {}) for r in ("same", "other", "")] == [("rates", runs["same"]), (None, runs["other"]), (None, None)]


def test_an_equilibrium_reactions_net_change_is_its_rate_times_each_steps_length(monkeypatch):
    recorded(monkeypatch, {"global_time": [1.0, 3.0, 4.0, 9.0], "listeners__equilibrium_listener__reaction_rates": [[1.0, 5.0], [2.0, 5.0], [-1.0, 5.0], [50.0, 5.0]]})
    eq = {"n_listener": 2, "reactions": {"R": {"product": "AB", "shared_with": [], "listener_index": 0}, "S": {"product": "C", "shared_with": ["T"], "listener_index": 1}}}
    ask = lambda e: handler(_model_of=lambda run: NS(facts=lambda: {"equilibrium": e}))._equilibrium_rates(_run(times=[1.0, 3.0, 4.0]))           # noqa: E731
    # steps of 2, 1 and 1 s: 1 x 2 + 2 x 1 - 1 x 1
    assert ask(eq) == {"R": {"product": "AB", "net": 3, "minutes": 3 / 60}, "S": {"product": "C", "shared_with": ["T"]}}
    assert ask(dict(eq, n_listener=3)) is None                             # another build's reactions: not read


def test_import_limits_are_those_at_the_runs_end(monkeypatch):
    F = "listeners__fba_results__"
    recorded(monkeypatch, {"global_time": [1.0, 2.0], F + "unconstrained_molecules": [[True, False, False]] * 2, F + "constrained_molecules": [[False, True, False]] * 2,
                           F + "uptake_constraints": [[0.0, 9.0, 0.0], [0.0, 7.0, 0.0]]})
    h = handler(_model_facts=lambda run: {"ids": {"exchange (native)": ["A", "B", "C"]}})
    assert h._import_limits(_run()) == {"by_id": {"A": "unlimited", "B": 7, "C": "none"}, "changed": True}
    recorded(monkeypatch, {"global_time": [1.0, 2.0]})
    assert h._import_limits(_run(name="kept none")) == {}


def test_a_reaction_parca_removed_twice_is_listed_once():
    removed = {"A": [{"id": "R1"}, {"id": "R2"}, {"id": "R1"}]}
    h = handler(index=NS(reactions_of=lambda eid: []), _rates_for=lambda qs, out: (None, None), regulation=lambda: {"sources": {"reactions": {"removed": removed}}}, catalog=None)
    assert [x["id"] for x in h._reactions("A", {})["removed"]] == ["R1", "R2"]


def test_a_reactions_page_counts_the_steps_it_ran_and_lists_twenty_of_its_forms():
    r = {"id": "R", "type": "metabolic", "left": [], "right": [], "catalysts": []}
    index = NS(reaction=lambda rid: dict(r), reaction_text=lambda rid: rid, reactions={}, instances_of=lambda base: [f"R{i}" for i in range(25)])
    rates = NS(series=lambda rid: {"rate": [0.0, 0.5, 2.0, -4.0]}, of=lambda rid: None)
    got, _ = handler(index=index, _rates_for=lambda qs, out: (rates, None), regulation=None, catalog=None, _enrich=lambda *a: None)._reaction({"id": "R"})
    assert len(got["instances"]) == 20
    assert got["stats"] == {"mean": -0.375, "peak": -4, "turnovers": 6.5, "net": -1.5, "active_frac": 0.5, "n_ticks": 4}      # at least one event a step


def test_an_enzymes_capacity_is_its_kcat_times_its_copies():
    k = {"R": {"kcat_range": [1.0, 10.0], "used_in_fba": True}}
    h = handler(regulation=lambda: {"sources": {"kinetics": k}})
    run = _run(bulk_counts=lambda sp: np.array([2, 4]))
    (e,) = h._reaction_enzymes(run, {"id": "R", "catalysts": [{"species": "E[c]", "id": "E", "short": "e"}]}, {"rate": [10.0, 10.0]})
    assert (e["kcat"], e["capacity_mean"], e["used_frac"]) == (10, 30, 0.375)                                                    # 10 of 20, then of 40


# ---- genes and expression --------------------------------------------------------------------------------------

def test_a_gene_opens_its_protein_when_it_has_one():
    g = {"id": "G", "symbol": "abcA"}
    entries = {"RNA1": {"kind": "mRNA", "gene": g}, "PROT": {"kind": "protein", "gene": g}, "RNA2": {"kind": "tRNA", "gene": {"id": "H"}}, "MET": {"kind": "metabolite"}}
    h = handler(index=NS(entries=entries))
    assert {k: (v["symbol"], v["entity"]) for k, v in h._genes().items()} == {"G": ("abcA", "PROT"), "H": ("H", "RNA2")}
    assert h._genes()["G"]["entity"] == "PROT"


def test_a_runs_series_are_read_only_with_a_model_that_fits_it(monkeypatch):
    class Series:
        available = staticmethod(lambda run: True)

        def __init__(self, run, reg, counts_only): pass
    monkeypatch.setattr(server.regulation_mod, "ExpressionSeries", Series)
    h = handler(regulation=lambda: {}, _same_layout=lambda run: run.fits)
    assert isinstance(h._any_series(_run(name="a", fits=True))[0], Series)
    assert h._any_series(_run(name="b", fits=False)) == h._any_series(None) == (None, None)


def test_a_protein_counted_twice_by_the_listener_is_said_with_what_it_is_made_into(monkeypatch):
    view = {"tus": [], "cistrons": [], "tf": None, "subunits": None, "monomer": {"id": "P"}}
    monkeypatch.setattr(server.regulation_mod, "expression_view", lambda *a, **k: dict(view))
    reg = {"membership": {"P": [("P[c]", 1), ("PP[c]", 2)]},
           "not_unpacked": [{"reaction": "R", "stoich": {"P[c]": -1, "P*[c]": 1, "PP[c]": 1}}, {"reaction": "other", "stoich": {"Q[c]": -1, "P[c]": 1}}]}
    h = handler(index=NS(entries={"P": {}}), regulation=lambda: reg, catalog=None, _any_series=lambda run: (None, None))
    got, _ = h._expression({"id": "P"})
    assert got["listener_overcount"] == ["R"] and got["listener_overcount_products"] == ["P*[c]"]


def test_a_store_most_processes_share_is_set_apart():
    def process(n, store):
        return {"label": n, "kind": "process", "inputs": {"i": store}, "outputs": {}}

    def shared(n, store="bulk", mine="bulk"):
        procs = {"me": process("me", mine), **{str(i): process(str(i), store) for i in range(n)}}
        got = server._shared_stores({"processes": procs}, "me")
        return [len(got[k][0]["other_readers"]) if got[k] else None for k in ("channels", "common")]
    assert shared(8) == [8, None] and shared(9) == [None, 9]
    assert shared(1, "bulk/x") == shared(1, "bulk", "bulk/x") == [1, None] and shared(1, "bulky") == [0, None]          # one store inside the other
