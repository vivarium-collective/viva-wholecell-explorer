"""A molecule a run did not record, or lists twice, has no count anywhere: not a 0, not the sum of its other forms, not
another molecule's. A recorded 0 stays a 0. Each on small made-up recordings worked out by hand. Needs no model."""
from __future__ import annotations

import json
from types import SimpleNamespace as NS

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import catalog, contributions, datachecks, matching, molecule_ids, regulation, run_view, samples, server

from server_parts import handler
from test_genome_page import G, _gene, _get, _unit
from test_page_code import browser, run as page  # noqa: F401 -- fixtures
from test_run_numbers import _run, _series

TWICE = {"bulk_ids": ["A[c]", "B[c]", "A[c]"]}           # C's row given A's id


def _entry(*species):
    return {"in_model": True, "compartments": [{"species": s} for s in species]}


def _told(rec, *species):
    """/api/run-molecule's answer for a molecule in these compartments."""
    rec.summary = dict
    h = handler(runs={"rec": rec}, index=NS(meta={}, entries={"M": _entry(*species)}), _run=lambda qs: rec, _tu_mrna=lambda *a: None,
                _metabolism_split=lambda *a: None, _tu_rrna=lambda *a: None)
    rec.meta["sim_data_sha256"] = "1"
    return server.Handler._run_molecule(h, {"id": "M"})[0]


# ---- the ids themselves ----------------------------------------------------------------------------------------

def test_an_id_listed_twice_has_no_place_and_the_others_keep_theirs():
    ids = ["x", "a", "y", "a", "a"]
    assert molecule_ids.positions(ids) == {"x": 0, "y": 2} and molecule_ids.repeated(ids) == {"a": 3}
    assert molecule_ids.why_missing(NS(repeated_ids={"a": 3}), "a").startswith("listed 3 times")
    assert molecule_ids.why_missing(NS(repeated_ids={"a": 2}), "b") == molecule_ids.why_missing(NS(), "b") == "not recorded in this run"


# ---- a total needs every form ----------------------------------------------------------------------------------

FORMS = {"membership": {"P": [["A[c]", 1.0], ["B[c]", 2.0]]}}


def test_a_protein_has_a_total_only_when_every_form_was_recorded(tmp_path):
    r = _run(tmp_path)
    whole = _series(r, **FORMS).protein("P", 2)
    assert whole["first"] == 30 + 2 * 6 and "missing" not in whole
    for lost in ("A[c]", "B[c]"):
        cut = _run(tmp_path, {"bulk_ids": [s if s != lost else "other[c]" for s in ("A[c]", "B[c]", "C[c]")]}, name=lost)
        got = _series(cut, **FORMS).protein("P", 2)
        assert (got["first"], got["last"], got["mean"], got["count"]) == (None,) * 4
        assert [(x["where"], x["why"]) for x in got["missing"]] == [(lost, "not recorded in this run")]
        kept, = got["parts"]                                # the form that was recorded still says its own
        assert kept["where"] != lost and kept["last"] > 0


def test_a_recorded_zero_is_a_zero(tmp_path):
    r = _run(tmp_path)
    got = _series(r, membership={"P": [["C[c]", 1.0]]}).protein("P", 2)
    assert got["first"] == 0 and "missing" not in got
    assert catalog.run_counts(catalog.bulk_change(r), _entry("C[c]")) == {"start": 0, "end": 7, "net": 7}


def test_machinery_the_run_did_not_count_leaves_no_total(tmp_path):
    s = _series(_run(tmp_path), membership={"P": [["A[c]", 1.0]]}, machinery={"P": {"X": 1.0, "unseen": 3.0}})
    got = s.protein("P", 2)
    assert got["last"] is None and [x["where"] for x in got["missing"]] == ["unseen"]
    assert got["missing"][0]["kind"] == "machinery"


@pytest.mark.parametrize("lost", ["no count", "no record of processes"])
def test_copies_on_promoters_are_not_zero_where_they_are_not_known(lost):
    counts = None if lost == "no count" else np.array([5, 5])
    writers = [{}] if lost == "no count" else []
    rec = NS(times=np.arange(2), writers=writers, bulk_counts=lambda s: np.array([1, 2]) if s == "P[c]" else counts, writer_delta=lambda s, w: None)
    s = _series(rec, tfs=[{"id": "T", "index": 0, "species": "T[c]"}], membership={"P": [["P[c]", 1.0]]}, tf_parts={"P": [[0, 2.0]]})
    s.a = {}
    assert s.bound_per_tick(0) is None
    bound = s.tf_bound(0, 2)
    assert (bound["count"], bound["mean"], bound["max"]) == (None, None, None)
    got = s.protein("P", 2)
    assert got["last"] is None and [(x["where"], x["kind"]) for x in got["missing"]] == [("T", "bound TF")]


def test_a_genes_mrna_is_summed_only_when_each_of_its_units_was_counted():
    reg = {"cistrons": [{"mrna_pos": 0, "tus": [0, 1]}, {"mrna_pos": 1, "tus": [0]}], "tus": [{"id": "u"}, {"id": "v"}]}
    for have, want in (({"u": [1, 2], "v": [3, 4]}, {0, 1}), ({"u": [1, 2]}, {1})):
        s = regulation.ExpressionSeries.__new__(regulation.ExpressionSeries)
        s._from_counts(NS(times=[0, 1], bulk_counts=lambda i: np.array(have[i]) if i in have else None), reg)
        assert s.counted_mrna == want


# ---- the lists -------------------------------------------------------------------------------------------------

def test_a_list_is_blank_for_a_molecule_missing_one_compartment(tmp_path):
    change = catalog.bulk_change(_run(tmp_path))
    assert catalog.run_counts(change, _entry("A[c]", "A[p]")) is None
    assert catalog.run_counts(change, _entry("A[c]", "B[c]")) == {"start": 25, "end": 36, "net": 11}


def test_a_summarised_runs_list_sums_a_molecules_compartments_or_says_nothing(monkeypatch):
    cols = {"a_c": [1.0, 4.0], "a_p": [2.0, 3.0], "b_c": [7.0, 9.0]}
    t = pa.table({"global_time": [0.0, 1.0], **cols})
    monkeypatch.setattr(run_view, "history_table", lambda run, c: t)
    monkeypatch.setattr(run_view, "history_schema", lambda run: t.schema)
    monkeypatch.setattr(run_view, "column_species", lambda lin: {"a_c": "A[c]", "a_p": "A[p]", "b_c": "B[c]"})
    monkeypatch.setattr(run_view, "column_links", lambda s, i, m: {c: [{"id": c[0].upper(), "how": "count"}] for c in cols})
    got = run_view.recorded_entities(NS(), NS(entries={"A": _entry("A[c]", "A[p]"), "B": _entry("B[c]", "B[p]")}))
    assert (got["A"]["start"], got["A"]["end"]) == (3, 7)
    assert got["B"]["what"] == ["count"] and "start" not in got["B"]


# ---- an id listed twice ----------------------------------------------------------------------------------------

def test_an_id_listed_twice_is_read_nowhere(tmp_path):
    r = _run(tmp_path, TWICE)
    assert r.species("A[c]") is None and r.bulk_counts("A[c]") is None and r.writer_delta("A[c]", "q") is None
    assert r.partition("A[c]") == [] and r.tick_trace("A[c]", 1) is None
    assert set(catalog.bulk_change(r)) == set(samples.run_values(r, {"at": "mean", "per": "cell"})) == {"B[c]"}
    assert list(contributions.shares(r, {"at": "mean", "per": "cell"}, None)["species"]) == ["B[c]"]
    assert {m for p in matching.process_profile(r, lambda b: b).values() for m, _ in p} == {"B"}
    assert r.bulk_counts("B[c]").tolist() == _run(tmp_path, name="whole").bulk_counts("B[c]").tolist()


def test_a_process_names_no_molecule_listed_twice_and_its_totals_stay(tmp_path):
    whole, r = _run(tmp_path, name="whole"), _run(tmp_path, TWICE)
    path = "agents/0/p_evolver"
    was, now = whole.process(path), r.process(path)
    assert [m["species"] for m in now["molecules"]] == ["B[c]"] and {m["species"] for m in was["molecules"]} == {"A[c]", "B[c]"}
    assert (now["made_total"], now["used_total"], now["touched_species"]) == (was["made_total"], was["used_total"], was["touched_species"])
    assert now["others"] == {"n": 1, "made": 0, "used": 6} and was["others"]["n"] == 0
    assert now["partition"]["top"] == [] and was["partition"]["top"][0]["species"] == "A[c]"
    assert "A[c]" not in json.dumps(r.process_map()) and "A[c]" in json.dumps(whole.process_map())


def test_the_check_names_the_id_and_an_intact_run_passes(tmp_path):
    ok, said = datachecks.check_ids_once(_run(tmp_path, TWICE), {})
    assert ok is False and "A[c] (twice)" in said
    assert datachecks.check_ids_once(_run(tmp_path, name="whole"), {})[0] is True
    assert datachecks.check_ids_once(NS(), {})[0] is None


def _lineage(tmp_path, ids):
    """One generation that kept its full history."""
    to = tmp_path / "x/history/experiment_id=x/variant=0/lineage_seed=0/generation=1/agent_id=0"
    to.mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 60.0], "bulk__id": [ids] * 2, "bulk__count": [[1, 2, 3], [5, 6, 7]]}), to / "2.pq")
    return tmp_path / "x/history/experiment_id=x/variant=0/lineage_seed=0"


@pytest.mark.parametrize("ids, want", [(["a", "b", "c"], {"a": 3, "b": 4, "c": 5}), (["a", "b", "a"], {"b": 4})])
def test_a_lineages_averages_and_course_leave_out_an_id_listed_twice(tmp_path, ids, want):
    lin = _lineage(tmp_path, ids)
    s = samples.settings({"at": "mean", "per": "cell", "incomplete": True})
    assert samples.lineage_values(lin, s) == want
    got, arr = samples.lineage_trajectories(lin, s)
    assert list(got) == list(want) and np.asarray(arr).shape[1] == len(want)


# ---- what the page is told, and what it says -------------------------------------------------------------------

def test_a_molecule_page_is_told_each_compartment_without_a_count_and_why(tmp_path):
    got = _told(_run(tmp_path), "A[c]", "A[p]")
    assert [s["species"] for s in got["species"]] == ["A[c]"] and "not_recorded" not in got
    assert got["missing"] == [{"species": "A[p]", "why": "not recorded in this run"}]
    assert _told(_run(tmp_path, name="whole"), "A[c]")["missing"] == []
    twice = _told(_run(tmp_path, TWICE, name="twice"), "A[c]")
    assert twice["species"] == [] and "A[c]" in twice["not_recorded"] and "listed twice" in twice["not_recorded"]


def test_the_protein_panel_says_what_is_missing_and_draws_no_zero(page):  # noqa: F811
    got = page("""
      const e = {id: "P", name: "P", short: "P"}, v = (run) => ({tus: [], cistrons: [], flags: {}, has_run: true, run: {name: "r", seed: 0}, monomer: {id: "P[c]", run}});
      const text = (r) => { const d = document.createElement("div"); d.innerHTML = chainPanel(v(r), e); return [d.textContent, !!d.querySelector("#sp-prot")]; };
      const none = {count: null, first: null, last: null, mean: null, ends_before_s: null, parts: []};
      return [text({...none, missing: [{where: "P[c]", kind: "molecule", why: "not recorded in this run"}]}),
              text({count: {values: [0]}, first: 0, last: 0, mean: 0, ends_before_s: 0, parts: []})];""")
    (missing, drawn), (zero, zero_drawn) = got
    assert "no total: P[c] not recorded in this run" in missing and "→ 0" not in missing and not drawn
    assert "0 → 0" in zero and "no total" not in zero and zero_drawn


# ---- a gene given at two places --------------------------------------------------------------------------------

def test_a_gene_at_two_places_is_named_and_an_identical_row_is_one():
    other = lambda i, a: {"id": i, "symbol": i.upper(), "from": a, "to": a + 5, "forward": True, "kind": "k"}      # noqa: E731
    ask = lambda *o: _get({**G, "other_genes": list(o)}, [_gene(0, 5, 10, True)], [_unit(0, [0], 5, 10, True)])[0]  # noqa: E731
    d = ask(other("x", 3), other("x", 40), other("y", 20), other("y", 20))
    assert d["repeated"] == [{"id": "x", "symbol": "X", "places": 2}]
    assert [(g["id"], g["from"]) for g in d["genes"] if not g["simulated"]] == [("x", 3), ("x", 40), ("y", 20)]
    assert ask(other("x", 3), other("y", 20))["repeated"] == []
