"""A generation opened from its lineage's own output, without a replay."""
from __future__ import annotations

import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import anomalies, recorded, run_view

IDS = ["A[c]", "B[c]"]


def _summary(d, name, gens=2):
    (d / f"{name}_summary.json").write_text(json.dumps({
        "generations_completed": gens,
        "run_config": {"experiment_id": name, "seed": 3, "cache_dir": "", "max_min": 200.0},
        "gens": [{"gen": g, "agent_id": "0" * g, "duration_min": 2.0, "divided": True,
                  "final_dry_mass_fg": 600.0} for g in range(1, gens + 1)]}))


def _full(tmp_path, name="full_lin"):
    d = tmp_path / name
    for g in (1, 2):
        for agent in ("0" * g, "0" * (g - 1) + "1"):          # the followed cell and a daughter stub
            part = d / name / "history" / f"experiment_id={name}" / f"generation={g}" / f"agent_id={agent}"
            part.mkdir(parents=True)
            n = 3 if agent == "0" * g else 1
            pq.write_table(pa.table({
                "global_time": [float(t) for t in range(n)],
                "bulk__id": [IDS] * n,
                "bulk__count": [[10 * g + t, 5] for t in range(n)],
                "listeners__mass__dry_mass": [300.0 + t for t in range(n)],
            }), part / "0.pq")
    _summary(d, name)
    return d


def _distilled(tmp_path, name="dist_lin"):
    d = tmp_path / name
    d.mkdir()
    pq.write_table(pa.table({
        "global_time": [0.0, 1.0, 2.0, 0.0, 1.0, 2.0, 0.0],
        "generation": [1, 1, 1, 2, 2, 2, 2],
        "agent_id": ["0", "0", "0", "00", "00", "00", "01"],     # "01": the sub-minute stub
        "listeners__mass__dry_mass": [300.0, 301.0, 302.0, 400.0, 401.0, 402.0, 999.0],
    }), d / "distilled.pq")
    _summary(d, name)
    return d


def test_names_round_trip():
    n = recorded.run_name("main_x_21gen_s0", 14)
    assert recorded.parse_name(n) == ("main_x_21gen_s0", 14)
    assert recorded.parse_name("main_x_g2") is None


def test_full_history_gives_every_count_of_its_own_generation(tmp_path):
    r = recorded.RecordedRun(_full(tmp_path), 2, tmp_path / "derived")
    assert r.kept == "full history" and r.name == "recorded:full_lin:2"
    assert r.times.tolist() == [0.0, 1.0, 2.0]                  # gen 2's followed cell, not the stub
    assert r.bulk_counts("A[c]").tolist() == [20, 21, 22]
    s = r.species("A[c]")
    assert (s["initial"], s["final"], s["writers"]) == (20, 22, [])
    assert r.species("nope[c]") is None
    t = run_view.history_table(r, ["global_time", "listeners__mass__dry_mass", "not_a_column"])
    assert t.column_names == ["global_time", "listeners__mass__dry_mass"]
    # what needs the recorder says so, rather than inventing it
    assert r.process("x") is None and r.partition("A[c]") == [] and not r.has_order


def test_distilled_keeps_the_followed_cell_and_no_counts(tmp_path):
    r = recorded.RecordedRun(_distilled(tmp_path), 2, tmp_path / "derived")
    assert r.kept == "distilled"
    assert r.species("A[c]") is None
    t = run_view.history_table(r, ["global_time", "listeners__mass__dry_mass"])
    assert t["listeners__mass__dry_mass"].to_pylist() == [400.0, 401.0, 402.0]   # no stub row
    assert run_view.CellSeries.available(r)
    assert not run_view.MetabolismFluxes.available(r)


def test_recorded_runs_are_flagged_as_such_not_as_unverified(tmp_path):
    r = recorded.RecordedRun(_distilled(tmp_path), 1, tmp_path / "derived")
    f = anomalies.run_flags(r.meta)
    assert [x["code"] for x in f] == ["recorded"] and f[0]["level"] == "info"


def test_a_lineage_with_no_output_cannot_be_opened(tmp_path):
    d = tmp_path / "bare"
    d.mkdir()
    _summary(d, "bare")
    with pytest.raises(ValueError):
        recorded.RecordedRun(d, 1, tmp_path / "derived")


def test_a_relative_cache_is_found_in_the_lineage_s_own_checkout(tmp_path):
    """A lineage from another worktree records ``out/<cache>`` relative to THAT
    checkout; the Explorer must not look for it in its own."""
    from viva_wholecell_explorer.replays import resolve_cache
    other = tmp_path / "other-worktree"
    lin = other / "out" / "lin_s0"
    lin.mkdir(parents=True)
    (other / "out" / "cache-x").mkdir()
    (other / "out" / "cache-x" / "simData.cPickle").write_bytes(b"")
    assert resolve_cache("out/cache-x", lin, "out/lin_s0") == (other / "out" / "cache-x").resolve()
    # gone everywhere: the path in the lineage's own checkout, so the message names the right place
    assert resolve_cache("out/cache-gone", lin, "out/lin_s0") == (other / "out" / "cache-gone").resolve()
    assert resolve_cache("/abs/cache", lin, "out/lin_s0").as_posix() == "/abs/cache"


def test_a_missing_cache_is_flagged(tmp_path):
    f = anomalies.run_flags({"divided": True, "closure": {}}, None,
                            {"cache": "/x/cache", "fresh": False, "missing": True})
    assert [x["code"] for x in f] == ["cache_missing"] and "/x/cache" in f[0]["text"]


def test_browse_tables_take_counts_from_the_run_s_own_output(tmp_path):
    """The browse tables read start/end counts from the ledger; an opened
    generation answers from its output, or with nothing when it kept no counts
    (a distilled run must not show zeros)."""
    from viva_wholecell_explorer.catalog import bulk_change
    full = recorded.RecordedRun(_full(tmp_path), 2, tmp_path / "d1")
    assert bulk_change(full) == {"A[c]": (20.0, 22.0), "B[c]": (5.0, 5.0)}
    assert bulk_change(recorded.RecordedRun(_distilled(tmp_path), 2, tmp_path / "d2")) is None


class _Index:
    """A tiny stand-in for the name index: what column names can refer to."""
    entries = {
        "PROT-A": {"kind": "protein", "in_model": True, "short": "AbcX", "gene": {"symbol": "abcX"}},
        "CPLX-A": {"kind": "complex", "in_model": True, "short": "AbcX-ATP"},
        "PROT-P": {"kind": "protein", "in_model": True, "short": "ProB", "gene": {"symbol": "proB"}},
        "MOL-G": {"kind": "metabolite", "in_model": True, "short": "ppGpp"},
        "MOL-ATP": {"kind": "metabolite", "in_model": True, "short": "ATP"},
        "unique:oriC": {"kind": "unique molecule", "short": "oriC"},
        "unique:RNA": {"kind": "unique molecule", "short": "RNA"},
        "unique:AbcX_box": {"kind": "unique molecule", "short": "AbcX box"},
    }


def _distilled_with(tmp_path, cols, manifest=None, name="gx_lin"):
    d = tmp_path / name
    d.mkdir()
    pq.write_table(pa.table(dict({"global_time": [0.0, 1.0, 2.0], "generation": [1, 1, 1],
                                  "agent_id": ["0", "0", "0"]}, **cols)), d / "distilled.pq")
    if manifest is not None:
        (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": manifest}))
    _summary(d, name, gens=1)
    return recorded.RecordedRun(d, 1, tmp_path / "derived")


def test_columns_are_grouped_by_listener_and_tied_to_molecules_generally(tmp_path):
    """No study-specific layout: a column's group is its listener, its label its
    field; it is tied to a molecule by the run's manifest, or by a gene symbol /
    unique type / metabolite written in its name -- never by a plain word."""
    from viva_wholecell_explorer.run_view import OWN_COLUMNS, column_links, recorded_columns
    r = _distilled_with(tmp_path, {
        "listeners__mass__dry_mass": [300.0, 301.0, 302.0],
        "listeners__abcX_binding__free_AbcX_ATP_nM": [1.0, 2.0, 3.0],      # gene symbol / protein form
        "listeners__abcX_binding__constant_thing": [0.0, 0.0, 0.0],
        "listeners__replication_data__number_of_oric": [1, 2, 2],          # unique type, lower case
        "listeners__growth_limits__ppgpp_conc": [5.0, 6.0, 7.0],           # metabolite opening a measure
        "listeners__rna_synth_prob__synth_prob_total": [0.1, 0.2, 0.3],   # 'prob' is not proB, 'rna' not RNA
        "abcx_atp": [3, 4, 5],                                              # the run's own column
        "listeners__abcX_binding__fork_domains": [[1], [1, 2], [1, 2]],     # a vector: named only
    }, manifest={"abcx_atp": "CPLX-A[c]"})
    out = recorded_columns(r, index=_Index())
    groups = {g["name"]: {c["column"]: c for c in g["columns"]} for g in out["groups"]}
    assert set(groups) == {"mass", "abcX binding", "replication data", "growth limits", "rna synth prob", OWN_COLUMNS}
    assert groups[OWN_COLUMNS]["abcx_atp"]["label"] == "AbcX-ATP (count)"           # named by the manifest
    assert groups["abcX binding"]["listeners__abcX_binding__constant_thing"]["constant"]
    assert out["events"] == [{"kind": "initiation", "t": 1.0}]
    links = column_links(r.history_schema().names, _Index(), {"abcx_atp": "CPLX-A[c]"})
    ids = lambda c: [x["id"] for x in links.get(c, [])]                                 # noqa: E731
    assert ids("listeners__abcX_binding__free_AbcX_ATP_nM") == ["PROT-A"]               # not ATP
    assert ids("listeners__replication_data__number_of_oric") == ["unique:oriC"]
    assert ids("listeners__growth_limits__ppgpp_conc") == ["MOL-G"]
    assert ids("listeners__rna_synth_prob__synth_prob_total") == []                     # no proB, no RNA
    assert links["abcx_atp"][0] == {"id": "CPLX-A", "how": "count"}
    # a longer name wins over one inside it: AbcX boxes are binding sites, not the AbcX protein
    box = column_links(["listeners__replication_data__total_AbcX_boxes"], _Index())
    assert [x["id"] for x in box["listeners__replication_data__total_AbcX_boxes"]] == ["unique:AbcX_box"]
    # unique_molecule_counts' fields are the types themselves: linked exactly, even a plain word
    # (RNA, which never matches by name elsewhere); a type without a page is not linked
    umc = column_links(["listeners__unique_molecule_counts__RNA", "listeners__unique_molecule_counts__oriC",
                        "listeners__unique_molecule_counts__no_such_type"], _Index())
    assert umc["listeners__unique_molecule_counts__RNA"] == [{"id": "unique:RNA", "how": "type"}]
    assert umc["listeners__unique_molecule_counts__oriC"][0] == {"id": "unique:oriC", "how": "type"}
    assert "listeners__unique_molecule_counts__no_such_type" not in umc


def test_a_molecule_page_shows_what_the_run_recorded_about_it(tmp_path, monkeypatch):
    from viva_wholecell_explorer import run_view
    from viva_wholecell_explorer.run_view import entity_series
    monkeypatch.setattr(run_view, "declared", lambda run: {"column_units": {"listeners__abcX_binding__free_AbcX_ATP_nM": "nM"}})
    r = _distilled_with(tmp_path, {"listeners__abcX_binding__free_AbcX_ATP_nM": [1.0, 2.0, 3.0],
                                   "listeners__abcX_binding__n_bound": [0.0, 0.0, 0.0],
                                   "abcx_atp": [3, 4, 5], "listeners__mass__dry_mass": [1.0, 2.0, 3.0]},
                        manifest={"abcx_atp": "CPLX-A[c]"})
    reg = {"membership": {"PROT-A": [("PROT-A[c]", 1), ("CPLX-A[c]", 1)]}}
    s = entity_series(r, "PROT-A", _Index(), reg)
    titles = [(p["title"], [x["name"] for x in p["series"]]) for p in s["panels"]]
    assert titles[0] == ("counts in the run's output", ["AbcX-ATP: count"])            # via its complex
    # one chart per listener and unit: the nM pool and the bound count are not drawn on one axis
    assert ("abcX binding", ["free AbcX ATP nM"]) in titles and ("abcX binding", ["n bound"]) in titles
    assert entity_series(r, "MOL-ATP", _Index(), reg) is None                           # nothing about ATP


def test_the_entitys_own_count_is_marked_so_its_page_does_not_repeat_it(tmp_path):
    """A series is "self" when it is the entity's own count -- the run's own column for it, or its
    unique type's count: the quantity the page's count chart draws. A complex's count on a protein's
    page, and any named listener column, are not."""
    from viva_wholecell_explorer.run_view import entity_series
    r = _distilled_with(tmp_path, {"abcx_atp": [3, 4, 5], "listeners__unique_molecule_counts__oriC": [1, 2, 2],
                                   "listeners__replication_data__number_of_oric": [1, 2, 2],
                                   "listeners__abcX_binding__free_AbcX_ATP_nM": [1.0, 2.0, 3.0]},
                        manifest={"abcx_atp": "CPLX-A[c]"})
    reg = {"membership": {"PROT-A": [("PROT-A[c]", 1), ("CPLX-A[c]", 1)]}}
    self_of = lambda eid: {x["source"]: x["self"] for p in entity_series(r, eid, _Index(), reg)["panels"]  # noqa: E731
                           for x in p["series"]}
    assert self_of("CPLX-A") == {"abcx_atp": True}                                      # its own column
    assert self_of("PROT-A")["abcx_atp"] is False                                       # its complex's count
    assert self_of("PROT-A")["listeners__abcX_binding__free_AbcX_ATP_nM"] is False
    oric = self_of("unique:oriC")
    assert oric["listeners__unique_molecule_counts__oriC"] is True                      # its type's count
    assert oric["listeners__replication_data__number_of_oric"] is False                 # named: kept


def test_a_distilled_column_answers_for_its_molecule(tmp_path):
    """The run's manifest says which column counts which molecule; its page reads it."""
    r = _distilled_with(tmp_path, {"abcx_atp": [3, 4, 5]}, manifest={"abcx_atp": "CPLX-A[c]"})
    s = r.species("CPLX-A[c]")
    assert (s["from_column"], s["count"]) == ("abcx_atp", [3, 4, 5])
    assert r.species("PROT-A[c]") is None
    no_manifest = _distilled_with(tmp_path, {"abcx_atp": [3, 4, 5]}, name="gx_plain")
    assert no_manifest.species("CPLX-A[c]") is None                                     # nothing assumed


def test_browse_tables_mark_what_a_distilled_run_recorded(tmp_path):
    """Every row stays (the model's breadth); what the run recorded is marked,
    carries its start/end when it is a count, and comes first whatever the sort."""
    from viva_wholecell_explorer.catalog import col, overlay_recorded, query
    from viva_wholecell_explorer.run_view import recorded_entities
    r = _distilled_with(tmp_path, {"abcx_atp": [3, 4, 5], "listeners__replication_data__number_of_oric": [1, 2, 2],
                                   "listeners__abcX_binding__free_AbcX_ATP_nM": [1.0, 2.0, 3.0]},
                        manifest={"abcx_atp": "CPLX-A[c]"})
    rec = recorded_entities(r, _Index())
    assert rec["CPLX-A"]["start"] == 3.0 and rec["CPLX-A"]["end"] == 5.0
    assert "start" not in rec["PROT-A"] and rec["gene:abcx"] is rec["PROT-A"]           # a TF row finds it by gene
    assert "unique:oriC" in rec
    built = ([col("name", "Name", "link")],
             [{"id": "AAA", "name": "aaa"}, {"id": "CPLX-A", "name": "zzz AbcX-ATP"},
              {"id": "TF-1", "name": "AbcX", "gene": "abcX"}], [], {"total": 3})
    cols, rows, filters, summary = overlay_recorded(built, rec, "complexes")
    assert [c["key"] for c in cols] == ["name", "rec", "start", "end"] and summary["recorded"] == 2
    total, page = query(rows, sort="name", desc=False)
    assert [x["id"] for x in page][:2] == ["TF-1", "CPLX-A"] or [x["id"] for x in page][:2] == ["CPLX-A", "TF-1"]
    assert page[-1]["id"] == "AAA" and page[-1]["rec"] == "not recorded"


def test_a_column_across_generations_is_laid_end_to_end(tmp_path):
    """Each generation's clock restarts at 0; the lineage axis lays them end to
    end, keeps only the followed cell, and drops the stub after the last division."""
    from viva_wholecell_explorer.run_view import lineage_columns, lineage_series
    d = tmp_path / "ac_lin"
    d.mkdir()
    pq.write_table(pa.table({
        "global_time": [0.0, 10.0, 0.0, 20.0, 0.0, 5.0, 0.0],
        "generation": [1, 1, 2, 2, 2, 2, 3],
        "agent_id": ["0", "0", "00", "00", "01", "01", "000"],
        "listeners__mass__dry_mass": [300.0, 600.0, 300.0, 610.0, 999.0, 999.0, 1.0]}), d / "distilled.pq")
    _summary(d, "ac_lin", gens=2)                  # the run completed 2 generations; gen 3 is a stub
    assert [c for c, _, _ in lineage_columns(d)] == ["listeners__mass__dry_mass"]
    s = lineage_series(d, "listeners__mass__dry_mass")
    assert [g["gen"] for g in s["generations"]] == [1, 2]
    assert s["time"] == [0.0, 10.0, 11.0, 31.0] and s["values"] == [300.0, 600.0, 300.0, 610.0]
    assert s["divisions"] == [11.0]
