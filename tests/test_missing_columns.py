"""A column the run did not record is said in words, and does not hide the columns it did record."""
from __future__ import annotations

from types import SimpleNamespace as NS

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import catalog, regulation, run_view

F = "listeners__fba_results__"
GONE = KeyError('Field "listeners__a__b" does not exist in schema')


def _run(tmp_path, columns):
    d = tmp_path / "out" / "history"
    d.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 1.0, 2.0], **columns}), d / "1.pq")
    (tmp_path / "run").mkdir()
    return NS(dir=tmp_path / "run", name="r", meta={"parquet_dir": str(tmp_path / "out")}, times=np.array([0.0, 1.0, 2.0]),
              species_index={"A": 0})


def test_an_error_about_a_missing_column_is_said_in_words_and_any_other_keeps_its_kind():
    assert run_view.said(GONE) == "not recorded in this run: listeners__a__b" and run_view.is_missing(GONE)
    assert run_view.said(run_view.NotRecorded("fluxes not recorded")) == "fluxes not recorded"
    for other in (KeyError("x"), ValueError("bad")):
        assert run_view.said(other).startswith(type(other).__name__) and not run_view.is_missing(other)


def test_output_without_the_fluxes_is_not_taken_for_fluxes(tmp_path):
    run = _run(tmp_path, {"listeners__mass__dry_mass": [1.0, 2.0, 3.0]})
    assert not run_view.MetabolismFluxes.available(run)
    with pytest.raises(run_view.NotRecorded, match="reaction fluxes not recorded"):
        run_view.MetabolismFluxes(run)
    with pytest.raises(run_view.NotRecorded, match="exchange fluxes not recorded"):
        run_view.ExchangeFluxes(run, ["A"])


def test_fluxes_are_read_where_the_exchange_is_missing(tmp_path, monkeypatch):
    run = _run(tmp_path, {F + "reaction_fluxes": [[1.0], [2.0], [3.0]], "listeners__enzyme_kinetics__counts_to_molar": [1.0, 1.0, 1.0]})
    monkeypatch.setattr(run_view, "model_facts", lambda r: {"metabolism": {"reaction_stoich": {"R": {"A": 1}}, "exchange_molecules": ["A"]}})
    assert run_view.MetabolismFluxes.available(run)
    mf = run_view.MetabolismFluxes(run)
    assert mf.flux_t.tolist() == [[1.0, 2.0, 3.0]] and np.isnan(mf.ex_t).all()          # a gap, not 0


REG = {"n_tu": 1, "n_cistron": 1, "n_mrna_cistron": 1, "n_mrna_tu": 1, "n_rrna_tu": 0, "n_rrna_cistron": 0, "n_unprocessed": 0,
       "n_mature": 0, "n_monomer": 1, "tfs": [], "attenuated": [0], "tus": [{"unproc_pos": -1}]}
MRNA, INIT, TARGET = ("listeners__rna_counts__mRNA_cistron_counts", "listeners__rnap_data__rna_init_event",
                      "listeners__rna_synth_prob__target_rna_synth_prob")


def test_one_missing_expression_column_does_not_stop_the_others(tmp_path):
    s = regulation.ExpressionSeries(_run(tmp_path, {MRNA: [[1], [2], [3]]}), REG)
    assert s.mrna_means() == {0: 2.0}
    assert s.tu(0, 0, 2) is None and s.tu_ticks(0) is None            # not recorded, never 0


@pytest.mark.parametrize("have, there, gone", [({INIT: [[1], [0], [2]]}, "initiations_total", "synth_prob"),
                                               ({TARGET: [[.1], [.2], [.3]]}, "synth_prob_mean", "initiations_total")])
def test_a_unit_shows_the_one_of_its_figures_that_was_recorded(tmp_path, have, there, gone):
    got = regulation.ExpressionSeries(_run(tmp_path, have), REG).tu(0, 0, 2)
    assert got[there] == pytest.approx(3 if there == "initiations_total" else .2) and got[gone] is None
    assert "attenuated_total" not in got


def test_the_lists_give_no_initiations_where_none_were_recorded():
    reg = {"tfs": [], "cistrons": [{"gene_id": "G"}], "tus": [{"id": "TU[c]", "cistrons": [0], "tfs": [], "is_rRNA": False, "is_tRNA": False,
                                                                "is_mRNA": True}]}
    _, rows, filters, summary = catalog.tus(NS(entries={}), reg, NS(a={}, rows=np.array([0])))
    assert rows[0]["initiations"] is None and rows[0]["share"] is None
    assert "silent" not in summary and "silent" not in [f["key"] for f in filters]


def test_a_constant_value_carries_how_many_steps_have_none(monkeypatch):
    t = pa.table({"global_time": [0.0, 1.0, 2.0], "listeners__x__level": [5.0, None, 5.0]})
    monkeypatch.setattr(run_view, "declared", lambda run: {})
    run = NS(read_history=lambda c: t.select([k for k in c if k in t.column_names]), history_schema=lambda: t.schema, meta={})
    c = run_view.recorded_columns(run)["groups"][0]["columns"][0]
    assert (c["constant"], c["missing"], c["steps"]) == (True, 1, 3)


@pytest.mark.parametrize("exc, code, text", [(GONE, 404, "not recorded in this run: listeners__a__b"), (KeyError("x"), 500, "internal error (KeyError)")])
def test_the_server_answers_a_missing_column_as_missing(monkeypatch, exc, code, text):
    from viva_wholecell_explorer import mcp, server
    sent = []
    h = NS(_json=lambda d, c=200: sent.append((d, c)), _route=lambda: (_ for _ in ()).throw(exc))
    monkeypatch.setattr(mcp, "own_host", lambda h: True)
    cls = next(v for v in vars(server).values() if isinstance(v, type) and "do_GET" in vars(v))
    cls.do_GET(h)
    assert sent[0][1] == code and text in sent[0][0]["error"] and bool(sent[0][0].get("not_recorded")) is (code == 404)


@pytest.mark.parametrize("genes, kept", [([[2], [1], [3], [1]], True), ([[2], [3], [6], [7]], False)])
def test_a_genes_initiations_kept_as_a_running_total_are_not_read_as_each_steps(tmp_path, genes, kept):
    d = tmp_path / "out" / "history"
    d.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 1.0, 2.0, 3.0], INIT: [[2], [1], [3], [1]], INIT + "_per_cistron": genes}), d / "1.pq")
    (tmp_path / "run").mkdir()
    run = NS(dir=tmp_path / "run", name="r", meta={"parquet_dir": str(tmp_path / "out")}, times=np.array([0.0, 1.0, 2.0, 3.0]))
    s = regulation.ExpressionSeries(run, REG)
    assert "init" in s.a and ("c_init" in s.a) is kept
