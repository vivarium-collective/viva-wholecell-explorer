"""A request about a named run is answered about that run, or not at all -- never another run's.

The lookup used to fall back to the first run when the named one was not loaded: every page could
show one run's data under another run's name (found when a fork chart for a DnaA run drew main's).
Also: the fork positions a Replication page draws.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
import pyarrow as pa

from viva_wholecell_explorer.server import Handler


class Runs(dict):
    def __init__(self, runs, openable=None):
        super().__init__(runs)
        self.openable = openable or {}

    def open_recorded(self, name):
        if name in self.openable:
            self[name] = self.openable[name]
        return self.get(name)


def _me(runs):
    return SimpleNamespace(runs=runs)


def test_no_run_named_is_no_run():
    """A request naming no run gets the model's own values, never a recording nobody asked for (the
    first one may be weeks old, of another model)."""
    a = SimpleNamespace(name="a")
    assert Handler._run(_me(Runs({"a": a})), {}) is None


def test_a_named_run_is_that_run_opened_if_need_be():
    a, g = SimpleNamespace(name="a"), SimpleNamespace(name="recorded:x:2")
    runs = Runs({"a": a}, openable={"recorded:x:2": g})
    assert Handler._run(_me(runs), {"run": "recorded:x:2"}) is g
    assert "recorded:x:2" in runs                             # opened once, then listed


def test_a_run_that_cannot_be_found_is_none_not_another_run():
    a = SimpleNamespace(name="a")
    assert Handler._run(_me(Runs({"a": a})), {"run": "no_such_run"}) is None
    msg, code = Handler._no_run(_me(Runs({})), {"run": "no_such_run"})
    assert code == 404 and "no_such_run" in msg["error"]
    assert Handler._no_run(_me(Runs({})), {})[0]["error"] == "no recorded runs"


def test_fork_positions_come_from_the_runs_own_output():
    table = pa.table({"global_time": [0.0, 1.0, 2.0, 3.0],
                      "listeners__replication_data__fork_coordinates": [[100, -100], [150, -150], [], [10, -10, 10, -10]],
                      "listeners__replication_data__fork_domains": [[0, 0], [0, 0], [], [1, 1, 2, 2]]})
    run = SimpleNamespace(name="r", times=[0.0, 1.0, 2.0], read_history=lambda cols: table.select(cols))
    me = SimpleNamespace(runs=Runs({"r": run}), _replichores=lambda r: [2324960, 2316692])
    me._run = lambda qs: Handler._run(me, qs)
    d, code = Handler._forks(me, {"run": "r"})
    assert code == 200 and d["run"] == "r"
    # the tick after the last verified one (t=3) is left out, as on every chart
    assert (d["t"], d["c"], d["d"]) == ([0.0, 0.0, 1.0, 1.0], [100, -100, 150, -150], [0, 0, 0, 0])
    assert d["replichores"] == [2324960, 2316692] and d["tmax"] == 2.0


def test_a_lineages_forks_run_end_to_end_with_each_generation_offset():
    def gen(name, coords):
        table = pa.table({"global_time": [0.0, 1.0, 2.0],
                          "listeners__replication_data__fork_coordinates": coords,
                          "listeners__replication_data__fork_domains": [[0] * len(c) for c in coords]})
        return SimpleNamespace(name=name, times=[0.0, 1.0, 2.0], read_history=lambda cols: table.select(cols))
    g1, g2 = gen("g1", [[1], [2], [3]]), gen("g2", [[4], [5], [6]])
    me = SimpleNamespace(_lin_cache={}, LIN_POINTS=6000, _replichores=lambda r: [10, 10],
                         _lineage_runs=lambda key: ({"run_name": "lin"}, [(1, g1), (2, g2)]))
    me._forks_of = lambda r: Handler._forks_of(me, r)
    d, code = Handler._lineage_forks(me, "lineage:/x")
    assert code == 200
    # each generation's clock restarts at 0: the second starts where the first ended
    assert d["t"] == [0.0, 1.0, 2.0, 2.0, 3.0, 4.0] and d["c"] == [1, 2, 3, 4, 5, 6]
    assert d["tmax"] == 4.0 and d["divisions"] == [2.0]
    assert [(x["gen"], x["t0"], x["t1"]) for x in d["generations"]] == [(1, 0.0, 2.0), (2, 2.0, 4.0)]


def test_a_run_without_fork_positions_has_no_chart():
    run = SimpleNamespace(name="r", times=[0.0], read_history=lambda cols: pa.table({"global_time": [0.0]}))
    me = SimpleNamespace(runs=Runs({"r": run}), _replichores=lambda r: None)
    me._run = lambda qs: Handler._run(me, qs)
    d, code = Handler._forks(me, {"run": "r"})
    assert code == 200 and d["none"] is True


def test_where_a_tf_is_bound_is_the_slice_mean_of_its_recorded_copies():
    """Per promoter (coordinate, and unit where recorded) and time slice: mean copies bound and the
    domains they were on, from the listener's lists. Nothing is placed by guesswork."""
    P = "listeners__rna_synth_prob__"
    table = pa.table({"global_time": [0.0, 1.0, 2.0, 3.0],
                      P + "bound_TF_indexes": [[], [7, 7, 3], [7], [7, 7]],
                      P + "bound_TF_coordinates": [[], [100, 100, 500], [100], [100, -40]],
                      P + "bound_TF_domains": [[], [1, 2, 0], [1], [2, 0]],
                      P + "bound_TF_TUs": [[], [5, 5, 9], [5], [5, 6]]})
    run = SimpleNamespace(name="r", times=[0.0, 1.0, 2.0, 3.0], read_history=lambda cols: table.select(cols))
    tus = [{"id": f"TU{i}"} for i in range(10)]
    reg = {"tus": tus, "tfs": [{"gene": "x", "id": f"T{i}"} for i in range(10)]}
    me = SimpleNamespace(runs=Runs({"r": run}), _replichores=lambda r: [2324960, 2316692],
                         regulation=lambda: reg, _tfpos_cache={}, TFPOS_BINS=1)
    me._run = lambda qs: Handler._run(me, qs)
    d, code = Handler._tf_positions(me, {"run": "r"})
    assert code == 200 and {x["index"] for x in d["tfs"]} == {3, 7}
    d, code = Handler._tf_positions(me, {"run": "r", "tf": "7"})
    rows = {(co, u): sl for co, u, sl in d["rows"]}
    # one slice over the 3 listed ticks: TU5 at 100 had 2, 1, 1 copies -> 4/3, on domains 1 and 2
    assert rows[(100, "TU5")] == [[0, round(4 / 3, 3), (1 << 1) | (1 << 2)]]
    assert rows[(-40, "TU6")] == [[0, round(1 / 3, 3), 1 << 0]]


def test_where_the_active_rnaps_are_is_the_slice_mean_of_the_recorded_lists():
    """rnap_data's per-RNAP lists, per time x chromosome slice: mean active RNAPs per tick (all,
    and those listed as on stable RNA, by unique index) and their domains; and per tick, the
    ribosomes on their unfinished mRNAs. t=0 (nothing listed yet) is left out."""
    P = "listeners__rnap_data__active_rnap_"
    table = pa.table({"global_time": [0.0, 1.0, 2.0, 3.0],
                      P + "coordinates": [[], [50, -50], [60], [-70, 70, 80]],
                      P + "domain_indexes": [[], [1, 0], [1], [0, 2, 1]],
                      P + "unique_indexes": [[], [11, 12], [11], [12, 13, 11]],
                      P + "n_bound_ribosomes": [[], [0, 3], [2], [0, 0, 1]],
                      P + "on_stable_RNA_indexes": [[], [11], [11], []],
                      "listeners__rnap_data__headon_collision_coordinates": [[], [], [-90], []],
                      "listeners__rnap_data__codirectional_collision_coordinates": [[], [40, 45], [], []]})
    run = SimpleNamespace(name="r", times=[0.0, 1.0, 2.0, 3.0], read_history=lambda cols: table.select(cols))
    me = SimpleNamespace(runs=Runs({"r": run}), _replichores=lambda r: [100, 100], _rnap_cache={}, RNAP_BINS=(1, 2))
    me._run = lambda qs: Handler._run(me, qs)
    me._rnap_build = lambda r: Handler._rnap_build(me, r)
    d, code = Handler._rnap_positions(me, {"run": "r"})
    assert code == 200 and d["run"] == "r" and d["tmax"] == 3.0
    # lower half (-100..0): -50, -70 over 3 ticks; upper half: 50, 60, 70, 80, of which 50 and 60
    # are RNAP 11, listed on stable RNA in those ticks (x 100, whole numbers)
    assert d["all"] == [67, 133] and d["stable"] == [0, 67]
    assert d["domains"] == [1 << 0, (1 << 1) | (1 << 2)]
    assert (d["t"], d["n"], d["n_stable"]) == ([1.0, 2.0, 3.0], [2, 1, 3], [1, 1, 0])
    assert d["ribosomes"] == {"total": [3, 2, 1], "mean": [1.5, 2.0, 0.3333], "share": [0.5, 1.0, 0.3333]}
    # where a fork knocked an RNAP off: each recorded coordinate, at its tick
    assert d["collisions"] == {"headon": [[2.0, -90]], "codirectional": [[1.0, 40], [1.0, 45]]}


def test_a_run_without_rnap_positions_has_no_map():
    run = SimpleNamespace(name="r", times=[0.0], read_history=lambda cols: pa.table({"global_time": [0.0]}))
    me = SimpleNamespace(runs=Runs({"r": run}), _replichores=lambda r: None, _rnap_cache={}, RNAP_BINS=(1, 2))
    me._run = lambda qs: Handler._run(me, qs)
    me._rnap_build = lambda r: Handler._rnap_build(me, r)
    d, code = Handler._rnap_positions(me, {"run": "r"})
    assert code == 200 and d["none"] is True


def _growth_handler(table, n_bins=2):
    run = SimpleNamespace(name="r", times=table["global_time"].to_pylist(),
                          read_history=lambda cols: table.select(cols), history_schema=lambda: table.schema)
    facts = {"ids": {"amino acid": ["ALA[c]", "GLY[c]"], "tRNA": ["alaT-tRNA[c]", "alaU-tRNA[c]", "glyT-tRNA[c]"],
                     "NTP": ["ATP[c]", "CTP[c]", "GTP[c]", "UTP[c]"], "ppGpp": "GUANOSINE-5DP-3DP[c]"},
             "trna_aa": [0, 0, 1]}
    me = SimpleNamespace(runs=Runs({"r": run}), _growth_cache={}, GROWTH_BINS=n_bins, _model_facts=lambda r: facts,
                         index=SimpleNamespace(entries={}))
    me._run = lambda qs: Handler._run(me, qs)
    me._growth_read = lambda r: Handler._growth_read(me, r)
    return lambda eid: Handler._growth(me, {"run": "r", "id": eid})[0]


def test_growth_limits_are_read_for_one_molecule_from_the_listeners_lists():
    """An amino acid's, tRNA's, NTP's or ppGpp's entries of growth_limits, as bin means; each
    amino acid's tRNA charged fraction read back from any of its tRNAs (the listener writes it
    once per tRNA)."""
    P = "listeners__growth_limits__"
    table = pa.table({"global_time": [0.0, 1.0, 2.0, 3.0],
                      P + "aa_synthesis": [[10.0, 1.0], [20.0, 2.0], [30.0, 3.0], [40.0, 4.0]],
                      P + "fraction_trna_charged": [[0.9, 0.9, 0.5]] * 4,
                      P + "net_charged": [[1, 2, 3], [3, 2, 1], [1, 1, 1], [0, 0, 0]],
                      P + "ntp_used": [[5, 6, 7, 8]] * 4,
                      P + "rela_syn": [[0.0, 0.3], [0.0, 0.1], [0.1, 0.1], [0.0, 0.1]],
                      P + "spot_syn": [0.1, 0.1, 0.2, 0.2],
                      # other listeners' lists per amino acid, in the same order
                      "listeners__ribosome_data__aa_count_in_sequence": [[12, 2]] * 4,
                      "listeners__enzyme_kinetics__target_aa_conc": [[100.0, 7.0], [300.0, 7.0], [100.0, 7.0], [300.0, 7.0]]})
    get = _growth_handler(table)
    a = get("ALA")
    assert a["kind"] == "amino acid" and a["series"]["aa_synthesis"] == [15.0, 35.0]
    assert a["stats"]["aa_count_in_sequence"]["mean"] == 12.0 and a["stats"]["target_aa_conc"]["mean"] == 200.0
    assert get("GLY")["stats"]["aa_count_in_sequence"]["mean"] == 2.0
    assert a["stats"]["aa_synthesis"]["total"] == 100.0
    assert a["series"]["fraction_trna_charged_aa"] == [0.9, 0.9]
    assert [x["id"] for x in a["trnas"]] == ["alaT-tRNA", "alaU-tRNA"]
    t = get("charged-glyT-tRNA")                                        # a charged tRNA's page: its tRNA
    assert t["kind"] == "tRNA" and t["aa"]["id"] == "GLY" and t["series"]["net_charged"] == [2.0, 0.5]
    assert get("GTP")["series"]["ntp_used"] == [7.0, 7.0]
    p = get("GUANOSINE-5DP-3DP")
    assert [x["aa"]["id"] for x in p["rela"]] == ["GLY", "ALA"] and abs(p["rela"][0]["share"] - 0.6 / 0.7) < 1e-9
    assert np.allclose(p["series"]["rela_total"], [0.2, 0.15]) and p["series"]["spot_syn"] == [0.1, 0.2]
    assert get("WATER") == {"none": True}


def test_every_amino_acid_list_is_drawn_or_said_to_be_a_copy():
    """growth_limits', ribosome_data's and metabolism's lists per amino acid each have a page, or
    say which drawn field they copy; the transporter counts go to each transporter's page, and a
    list is matched to the transporters only by its name."""
    from viva_wholecell_explorer.measurements import describe_list
    sizes = {"amino acid": 21, "amino acid importer": 36, "amino acid exporter": 14, "NTP": 4}
    for col in ("listeners__ribosome_data__aa_counts", "listeners__ribosome_data__aa_count_in_sequence",
                "listeners__ribosome_data__translation_supply", "listeners__enzyme_kinetics__target_aa_conc",
                "listeners__growth_limits__aa_in_media", "listeners__growth_limits__aa_allocated"):
        d = describe_list(col, (21, 21), sizes)
        assert d["what"] == "amino acid" and d["drawn"] == "each amino acid's page", col
    for col in ("listeners__growth_limits__original_aa_supply", "listeners__growth_limits__aa_supply_aa_conc"):
        d = describe_list(col, (21, 21), sizes)
        assert d["same_as"] and not d.get("drawn"), col
    imp = describe_list("listeners__growth_limits__aa_importers", (36, 36), sizes)
    assert imp["what"] == "amino acid importer" and imp["drawn"] == "each amino acid importer's page"
    assert describe_list("listeners__x__other", (14, 14), sizes)["kind"] == "item"   # not by size alone


import os
from pathlib import Path

_CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))


@pytest.fixture(scope="module")
def recorded(tmp_path_factory):
    """A short recording, for the lists Measurements says copy another: the copy is checked on it."""
    if not (_CACHE / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {_CACHE} (set V2ECOLI_CACHE_DIR)")
    from viva_wholecell_explorer.ledger import record_run
    from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data  # the ground truth
    from viva_wholecell_explorer.run_view import RunLedger
    out = tmp_path_factory.mktemp("lookup") / "run"
    record_run(_CACHE, out, duration=20, chunk=20, parquet=True, log=lambda *_: None)
    return RunLedger(out), load_sim_data(_CACHE / "simData.cPickle")


def _rows(run, *cols):
    """Each listener column as a list over the ticks the run verified, in tick order."""
    from viva_wholecell_explorer.run_view import history_table
    t = history_table(run, ["global_time", *cols])
    at = {float(x): k for k, x in enumerate(np.asarray(t["global_time"], float))}
    return {c: [t[c][at[float(x)]].as_py() for x in run.times] for c in cols}


def _before(run, species, writer, tick):
    """A species' count in the ledger just before one writer runs in one tick."""
    return next(st["before"] for st in run.tick_trace(species, tick)["steps"] if st["writer"] == writer)


def _writer(run, name):
    return next(k for k, w in enumerate(run.writers) if w["path"].rsplit("/", 1)[-1] == name)


def test_the_transporter_counts_are_each_transporters_count(recorded):
    """aa_importers / aa_exporters are, in order, the counts of metabolism's importer and exporter
    names when polypeptide elongation runs, so each transporter's own page charts them: checked
    against the ledger on a recorded run."""
    run, sd = recorded
    m = sd.process.metabolism
    evo = _writer(run, "ecoli-polypeptide-elongation_evolver")
    cols = _rows(run, "listeners__growth_limits__aa_importers", "listeners__growth_limits__aa_exporters")
    for col, names in (("listeners__growth_limits__aa_importers", m.aa_importer_names),
                       ("listeners__growth_limits__aa_exporters", m.aa_exporter_names)):
        names = [str(x) for x in names]
        for tick in (2, len(run.times) // 2, len(run.times) - 2):
            assert len(cols[col][tick]) == len(names)
            assert list(cols[col][tick]) == [_before(run, sp, evo, tick) for sp in names], (col, tick)


def test_original_aa_supply_is_written_from_aa_supply(recorded):
    """original_aa_supply and aa_supply are the same (the Measurements note says so): on a run."""
    run, _ = recorded
    c = _rows(run, "listeners__growth_limits__original_aa_supply", "listeners__growth_limits__aa_supply")
    rows = [(a, b) for a, b in zip(*c.values()) if a]
    assert rows and all(list(a) == list(b) for a, b in rows)


def test_the_rrna_lists_are_said_to_copy_rna_init_event(recorded):
    """rRNA_initiated_TU is rnap_data's rna_init_event for the rRNA units, and rRNA_init_prob_TU that
    over the polymerases started, as transcript initiation writes them; Measurements says so, and
    a recorded run bears it out."""
    from viva_wholecell_explorer.measurements import describe_list
    run, sd = recorded
    rrna = np.flatnonzero(sd.process.transcription.rna_data["is_rRNA"])
    c = _rows(run, "listeners__rnap_data__rna_init_event", "listeners__ribosome_data__rRNA_initiated_TU",
              "listeners__ribosome_data__rRNA_init_prob_TU", "listeners__ribosome_data__total_rna_init")
    n = 0
    for ev, ini, prob, tot in zip(*c.values()):
        if not ini:
            continue
        assert list(ini) == [ev[i] for i in rrna]
        if tot:
            assert np.allclose(prob, np.asarray(ini) / float(tot))
        n += 1
    assert n
    for leaf in ("rRNA_initiated_TU", "rRNA_init_prob_TU"):
        d = describe_list(f"listeners__ribosome_data__{leaf}", (7, 7), {"rRNA transcription unit": 7})
        assert d["same_as"] and d["what"] == "rRNA transcription unit"


def test_the_metabolism_and_atp_lists_are_said_to_copy_what_the_code_copies(recorded):
    """Each list Measurements calls a copy is what it names, on a recorded run: the ATP rows are
    each partitioned process's ATP request and grant in the ledger (in the allocator's order),
    the counts at metabolism's turn are the ledger's then, and the final counts are init + delta."""
    from viva_wholecell_explorer.measurements import SAME_AS
    run, sd = recorded
    for leaf in ("atp_requested", "atp_allocated_initial", "delta_metabolites", "metabolite_counts_init",
                 "metabolite_counts_final", "catalyst_counts", "enzyme_counts_init", "conc_updates",
                 "base_reaction_fluxes"):
        assert SAME_AS[leaf]
    c = _rows(run, "listeners__atp__atp_requested", "listeners__atp__atp_allocated_initial",
              "listeners__enzyme_kinetics__metabolite_counts_init", "listeners__enzyme_kinetics__metabolite_counts_final",
              "listeners__fba_results__delta_metabolites")
    for tick in (2, len(run.times) // 2, len(run.times) - 2):
        steps = run.tick_trace("ATP[c]", tick)["steps"]
        name = lambda st: run.writers[st["writer"]]["path"].rsplit("/", 1)[-1]          # noqa: E731
        req = {name(st)[: -len("_requester")]: st["requested"] for st in steps if st["requested"] is not None}
        got = {name(st)[: -len("_evolver")]: st["granted"] for st in steps if st["granted"] is not None}
        assert list(c["listeners__atp__atp_requested"][tick]) == [req.get(p, 0) for p in run.grant_procs], tick
        assert list(c["listeners__atp__atp_allocated_initial"][tick]) == [got.get(p, 0) for p in run.grant_procs], tick
        init, final, delta = (c[k][tick] for k in ("listeners__enzyme_kinetics__metabolite_counts_init",
                                                    "listeners__enzyme_kinetics__metabolite_counts_final",
                                                    "listeners__fba_results__delta_metabolites"))
        assert list(final) == [a + d for a, d in zip(init, delta)], tick


def test_import_limits_are_read_in_the_native_exchange_order():
    """fba_results' import-constraint lists follow sim_data's all_external_exchange_molecules (not
    the sorted order of external_exchange_fluxes): each molecule gets its own limit."""
    F = "listeners__fba_results__"
    table = pa.table({"global_time": [0.0, 1.0],
                      F + "unconstrained_molecules": [[False, True, False]] * 2,
                      F + "constrained_molecules": [[True, False, False]] * 2,
                      F + "uptake_constraints": [[20.0, float("nan"), float("nan")]] * 2})
    run = SimpleNamespace(name="r", times=[0.0, 1.0], read_history=lambda cols: table.select(cols))
    native = ["GLC[p]", "WATER[p]", "ACET[p]"]                     # not sorted
    me = SimpleNamespace(_import_cache={}, _model_facts=lambda r: {"ids": {"exchange (native)": native}})
    got = Handler._import_limits(me, run)
    assert got["by_id"] == {"GLC[p]": 20.0, "WATER[p]": "unlimited", "ACET[p]": "none"}
    assert got["changed"] is False


def test_a_homeostatic_molecules_target_and_concentration():
    """Its target, objective term and shadow price by its own orders; its concentration after
    metabolism is its count × counts_to_molar; ticks off target are those with an objective term."""
    F, E = "listeners__fba_results__", "listeners__enzyme_kinetics__"
    table = pa.table({"global_time": [0.0, 1.0, 2.0],
                      F + "target_concentrations": [[1.0, 2.0]] * 3,
                      F + "homeostatic_objective_values": [[0.0, 0.0], [0.0, 0.5], [0.0, 0.0]],
                      F + "shadow_prices": [[0.1, 0.3]] * 3,
                      E + "metabolite_counts_final": [[10, 400], [10, 380], [10, 400]],
                      E + "counts_to_molar": [0.005, 0.005, 0.005]})
    run = SimpleNamespace(name="r", times=[0.0, 1.0, 2.0], read_history=lambda cols: table.select(cols),
                          history_schema=lambda: table.schema)
    cat = {"flags": {"metabolism_molecules": ["A[c]", "B[c]"], "homeostatic_molecules": ["A[c]", "B[c]"]}}
    me = SimpleNamespace(runs=Runs({"r": run}), _homeo_cache={}, HOMEO_COLS=Handler.HOMEO_COLS,
                         _model_of=lambda r: SimpleNamespace(catalog=lambda: cat))
    me._run = lambda qs: Handler._run(me, qs)
    d, _ = Handler._homeostatic(me, {"run": "r", "id": "B"})
    assert d["target_mean"] == 2.0 and d["shadow_mean"] == 0.3
    assert abs(d["conc_mean"] - 0.005 * (400 + 380 + 400) / 3) < 1e-12
    assert (d["off_target_ticks"], d["of_ticks"]) == (1, 3)
    assert Handler._homeostatic(me, {"run": "r", "id": "C"})[0] == {"none": True}


def test_concentration_units_follow_the_code_not_the_name():
    """Three _conc fields are not all µM: aa_supply_aa_conc is written in mM, and metabolism's amino acid target is a
    count; ppGpp's RelA/SpoT rates are µM/s."""
    from viva_wholecell_explorer import units
    from viva_wholecell_explorer.run_view import _column_unit
    if not units.of(units.default_repo()):
        pytest.skip("needs a v2ecoli checkout with its Python")
    G = "listeners__growth_limits__"
    assert _column_unit(G + "aa_conc") == "µM"
    assert _column_unit(G + "aa_supply_aa_conc") == "mM"
    assert _column_unit("listeners__enzyme_kinetics__target_aa_conc") == "count"
    assert _column_unit(G + "rela_syn") == "µM/s" and _column_unit(G + "spot_deg") == "µM/s"


def test_metabolites_have_the_models_groups_as_tabs():
    """The metabolites table narrowed to a group the model defines (?sub=); amino acids in a run
    get growth_limits' means per tick; an unknown group is All."""
    rows = [{"id": "ALA", "name": "L-alanine"}, {"id": "GLY", "name": "glycine"}, {"id": "ATP", "name": "ATP"},
            {"id": "GLC", "name": "glucose"}]
    built = ([{"key": "name", "label": "Metabolite", "kind": "link"}], rows, [], {"total": 4})
    run = SimpleNamespace(name="r")
    fields = {"aa_synthesis": np.array([[10.0, 1.0], [30.0, 3.0]]), "trna_charged": np.array([[9.0, 1.0], [9.0, 1.0]]),
              "aas_used": np.array([[8.0, 1.0], [8.0, 1.0]]), "fraction_trna_charged_aa": np.array([[0.9, 0.5], [0.7, 0.5]])}
    me = SimpleNamespace(MET_SUBS=Handler.MET_SUBS, _growth_cache={"r": {"time": np.array([0.0, 1.0]), "fields": fields}},
                         _met_groups=lambda: {"amino_acids": {"ALA", "GLY"}, "nucleotides": {"ATP"}},
                         _model_facts=lambda r: {"ids": {"amino acid": ["ALA[c]", "GLY[c]"], "NTP": ["ATP[c]"]}},
                         _run=lambda qs: run if qs.get("run") == "r" else None)
    (cols, got, _, summary), (sub, subs) = Handler._met_sub(me, built, {"sub": "amino_acids"}, "r")
    assert sub == "amino_acids" and [r["id"] for r in got] == ["ALA", "GLY"] and summary["total"] == 2
    assert {x["key"]: x["count"] for x in subs} == {"all": 4, "amino_acids": 2, "nucleotides": 1}
    assert got[0]["g_aa_synthesis"] == 20.0 and got[1]["g_fraction_trna_charged_aa"] == 0.5
    assert "g_aas_used" in [c["key"] for c in cols]
    (_, got, _, _), (sub, _) = Handler._met_sub(me, built, {"sub": "nonsense"}, None)
    assert sub == "all" and len(got) == 4


def _facts():
    """The model-facts view, built by the model's code as the Explorer builds it."""
    from viva_wholecell_explorer import builders
    return builders.build_now("model_facts", _CACHE)


def test_a_units_type_and_what_it_makes_come_from_the_model():
    """rna_data's flags give each unit's type; rna_maturation_stoich_matrix what RNA maturation
    makes from an unprocessed unit, and back from each mature RNA to its units -- for every unit
    and mature RNA in the model (which those are is its own business)."""
    if not (_CACHE / "simData.cPickle").exists():
        pytest.skip("no ParCa cache")
    from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data  # the ground truth
    model = SimpleNamespace(cache=str(_CACHE), facts=_facts)    # the model the request is about (here the default)
    me = SimpleNamespace(models=SimpleNamespace(default=model), model=model, _rna_roles_cache={},
                         index=SimpleNamespace(entries={}))
    me._rna_roles = lambda: Handler._rna_roles(me)
    roles = Handler._rna_roles(me)
    tx = load_sim_data(_CACHE / "simData.cPickle").process.transcription
    r = tx.rna_data
    ids = [str(x).rsplit("[", 1)[0] for x in r["id"]]
    mids = [str(x).rsplit("[", 1)[0] for x in tx.mature_rna_data["id"]]
    M = tx.rna_maturation_stoich_matrix
    M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
    unprocessed = [i for i in range(len(ids)) if r["is_unprocessed"][i]]
    assert M.shape == (len(mids), len(unprocessed))
    flags = (("rRNA", "is_rRNA"), ("tRNA", "is_tRNA"), ("mRNA", "is_mRNA"), ("miscRNA", "is_miscRNA"))
    made_from: dict = {}
    for i, tid in enumerate(ids):
        tu = roles["tu"][tid]
        assert tu["type"] == next((k for k, f in flags if r[f][i]), None), tid
        assert tu["unprocessed"] == bool(r["is_unprocessed"][i]), tid
        makes = sorted(mids[k] for k in np.flatnonzero(M[:, unprocessed.index(i)])) if tu["unprocessed"] else []
        assert sorted(tu["makes"]) == makes, tid
        for m in makes:
            made_from.setdefault(m, set()).add(tid)
    assert {m: set(v) for m, v in roles["made_from"].items()} == made_from
    assert any(t["makes"] for t in roles["tu"].values())


def test_a_units_schematic_is_the_model_placement(tmp_path):
    """A unit's schematic: its genes, each within the unit and an mRNA gene making its protein;
    every other unit that shares a gene, with how many it shares; the TFs on its promoter; drawn
    from its 5' end. Checked on the regulated unit sharing genes with the most others (whichever
    that is in the model)."""
    if not (_CACHE / "simData.cPickle").exists():
        pytest.skip("no ParCa cache")
    # the table built from THIS cache (it used to glob a stale on-disk version, so it always skipped)
    from viva_wholecell_explorer.regulation import load_or_build
    reg = load_or_build(_CACHE, index_dir=tmp_path)
    model = SimpleNamespace(cache=str(_CACHE), facts=_facts)    # the model the request is about (here the default)
    me = SimpleNamespace(models=SimpleNamespace(default=model), model=model, _rna_roles_cache={},
                         index=SimpleNamespace(entries={}), regulation=lambda: reg, runs={},
                         _genes=lambda: {})
    me._rna_roles = lambda: Handler._rna_roles(me)
    me._model_facts_default = lambda: {}

    def sharing(u):
        return {v for c in reg["tus"][u]["cistrons"] for v in reg["cistrons"][c]["tus"]} - {u}
    u = max((u for u, t in enumerate(reg["tus"]) if t["tfs"] and t["is_mRNA"]), key=lambda u: len(sharing(u)))
    t = reg["tus"][u]
    d, code = Handler._tu_structure(me, {"id": t["id"].rsplit("[", 1)[0]})
    assert code == 200 and d["forward"] == t["forward"]
    assert d["start"] == (d["from"] if t["forward"] else d["to"])                # drawn from its 5' end
    assert sorted(g["id"] for g in d["genes"]) == sorted(reg["cistrons"][c]["id"] for c in t["cistrons"])
    assert all(d["from"] <= g["from"] < g["to"] <= d["to"] for g in d["genes"])
    assert all(g["makes"] for g in d["genes"] if g["kind"] == "mRNA")
    others = {o["id"]: o for o in d["others"]}
    assert set(others) == {reg["tus"][v]["id"].rsplit("[", 1)[0] for v in sharing(u)}
    for v in sharing(u):
        o = others[reg["tus"][v]["id"].rsplit("[", 1)[0]]
        assert len(o["shared"]) == len(set(reg["tus"][v]["cistrons"]) & set(t["cistrons"])), o["id"]
    assert [x["gene"] for x in d["tfs"]] == [reg["tfs"][x["tf"]]["gene"] for x in t["tfs"]]
    assert Handler._tu_structure(me, {"id": "NOT-A-UNIT"})[0] == {"none": True}


def test_rna_maturations_lists_go_to_their_entities_pages(recorded):
    """rna_maturation_listener's lists are per unprocessed RNA, per mature RNA and per processing
    enzyme (in RnaMaturation's id order), matched by their names only."""
    from viva_wholecell_explorer.measurements import describe_list
    sizes = {"unprocessed RNA": 49, "mature RNA": 99, "RNA maturation enzyme": 3, "NTP": 4, "gene": 4538}
    for leaf, what, n in (("unprocessed_rnas_consumed", "unprocessed RNA", 49),
                          ("mature_rnas_generated", "mature RNA", 99),
                          ("maturation_enzyme_counts", "RNA maturation enzyme", 3)):
        d = describe_list(f"listeners__rna_maturation_listener__{leaf}", (n, n), sizes)
        assert d["what"] == what and d["drawn"] == f"each {what}'s page", leaf
    # and on a run, each list is as long as the model's own id list it is named by
    run, sd = recorded
    tx = sd.process.transcription
    c = _rows(run, *(f"listeners__rna_maturation_listener__{x}" for x in
                     ("unprocessed_rnas_consumed", "mature_rnas_generated", "maturation_enzyme_counts")))
    want = (int(np.sum(tx.rna_data["is_unprocessed"])), len(tx.mature_rna_data["id"]), len(tx.rna_maturation_enzymes))
    for (col, rows), n in zip(c.items(), want):
        assert {len(r) for r in rows if r} == {n}, col


def test_complexation_events_go_to_each_reactions_line():
    from viva_wholecell_explorer.measurements import describe_list
    d = describe_list("listeners__complexation_listener__complexation_events", (1118, 1118),
                      {"complexation reaction": 1118, "complex": 1118})
    assert d["what"] == "complexation reaction" and d["drawn"] == "each complexation reaction's line"


def test_equilibrium_rates_are_described_per_product_molecule():
    from viva_wholecell_explorer.measurements import describe_list
    d = describe_list("listeners__equilibrium_listener__reaction_rates", (41, 41),
                      {"equilibrium product molecule": 41, "complexation reaction": 1118})
    assert d["what"] == "equilibrium product molecule" and d["drawn"] == "each equilibrium reaction's line"


def test_bulk_ids_and_dnaa_box_positions_say_why_they_are_not_drawn():
    from viva_wholecell_explorer.measurements import describe_list
    sizes = {"bulk molecule": 16321, "gene": 4538}
    d = describe_list("bulk__id", (16321, 16321), sizes)
    assert d["not_drawn_short"].startswith("bulk molecule ids")
    assert "not_drawn_short" not in describe_list("listeners__x__id", (5, 5), sizes)   # only bulk's
    for leaf in ("dnaa_box_coordinates", "dnaa_box_domain_index"):
        d = describe_list(f"listeners__replication_data__{leaf}", (458, 826), sizes)
        # it says where each box is, and no more: whether boxes bind depends on the model and the run's
        # settings, and the DnaA box page says it from the run's own data
        assert d["not_drawn_short"] == "DnaA box positions", leaf
        assert "bind" not in d["not_drawn_why"], leaf
