"""A run that cannot open says which of three things is missing, in a few words in the workbench's
Explorer picker (the full reason is on the Explorer's All runs page):

* "not on this machine"   -- its output location is recorded, but that folder is not here;
* "no location recorded"  -- it is recorded with an emitter (it wrote output somewhere), but not
                             where: study.yaml runs often carry ``emitter: parquet`` and nothing else;
* "no output recorded"    -- recorded with no emitter at all (``emitter: none``), or nothing but a name.

An emitter KIND (``parquet``, ``sqlite``) must not be read as a location.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml

from viva_wholecell_explorer import workbench_runs


@pytest.mark.parametrize("value, is_loc", [
    ("out/run_s0", True), ("/abs/runs/run_s0", True), ("../build/runs_x", True),
    ("runs.db", True), ("store.zarr", True), ("s3://bucket/run", True),
    ("out/run_s0 (moved later)", True),
    ("parquet", False), ("sqlite", False), ("Parquet", False), ("unknown", False),
    ("parquet (per source run)", False), ("", False), (None, False), (3, False),
])
def test_only_a_path_counts_as_a_location(value, is_loc):
    assert workbench_runs.is_location(value) is is_loc


# Each case: a study.yaml run entry -> what the Explorer says about it. Non-monotone on purpose:
# a kind-only entry sits between two path entries, so no answer follows from the order.
CASES = {
    "kind_only":     ({"emitter": "parquet"}, "no location recorded"),
    "path_missing":  ({"out_dir": "out/not_here_s0"}, "not on this machine"),
    "sqlite_kind":   ({"emitter": "sqlite", "note": "dispatched in a batch"}, "no location recorded"),
    "explicit_none": ({"emitter": "none"}, "no output recorded"),
    "name_only":     ({"kind": "simulation"}, "no output recorded"),
    "parquet_path":  ({"parquet": "../elsewhere/runs_x"}, "not on this machine"),
}


@pytest.fixture
def rows(tmp_path, monkeypatch):
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [])      # study.yaml only
    sd = tmp_path / "workspace" / "studies" / "st"
    sd.mkdir(parents=True)
    (sd / "study.yaml").write_text(yaml.safe_dump({"title": "A study", "runs": [
        dict(entry, run_id=rid) for rid, (entry, _) in CASES.items()]}))
    workbench_runs._REG.clear()
    return {r["run_id"]: r for r in workbench_runs.workspace_runs(tmp_path)}


def test_each_unopenable_run_says_what_is_missing(rows):
    assert {rid: rows[rid]["data"] for rid in CASES} == {rid: want for rid, (_, want) in CASES.items()}



# --- a study's out_dir may name a FOLDER of a group's runs, in any layout the Explorer opens ---------

def _distilled(d, generations):
    import pyarrow as pa
    import pyarrow.parquet as pq
    d.mkdir(parents=True)
    rows = [(g, 60.0 * i + 1000.0 * g) for g in generations for i in range(3)]
    pq.write_table(pa.table({"generation": [g for g, _ in rows], "global_time": [t for _, t in rows],
                             "listeners__mass__dry_mass": [300.0 + t / 100 for _, t in rows]}), d / "distilled.pq")


def _runner(d, *, saved_states):
    import json
    d.mkdir(parents=True)
    (d / f"{d.name}_summary.json").write_text(json.dumps({"run_config": {"experiment_id": d.name},
                                                          "gens": [{"gen": 1}, {"gen": 2}]}))
    if saved_states:
        (d / "gen_dills").mkdir()
        (d / "gen_dills" / "gen1.dill").write_bytes(b"state")


@pytest.fixture
def group(tmp_path):
    """A group folder as a distilling launcher leaves it: distilled runs, a run kept only as saved
    states, and a summary-only folder whose history was deleted. Names chosen so that no answer
    follows from their sorted order."""
    g = tmp_path / "runs_group"
    _distilled(g / "k35_s21", generations=[1, 2, 3])
    _runner(g / "k4_s20", saved_states=False)          # summary only: nothing to open
    _distilled(g / "k10_s22", generations=[2, 3])
    _runner(g / "k5_s23", saved_states=True)            # replayable from its saved states
    return g


def test_a_group_folder_lists_its_runs_that_hold_something(group):
    from viva_wholecell_explorer import lineages
    got = {Path(x["path"]).name for x in lineages.container_lineages(group)}
    assert got == {"k35_s21", "k10_s22", "k5_s23"}


def test_a_distilled_run_in_a_group_keeps_its_generations(group):
    from viva_wholecell_explorer import lineages
    by_name = {Path(x["path"]).name: x["path"] for x in lineages.container_lineages(group)}
    for name, gens in (("k35_s21", [1, 2, 3]), ("k10_s22", [2, 3])):
        meta = lineages.lineage_meta(by_name[name])
        assert meta["kept"] == "distilled" and [g["gen"] for g in meta["gens"]] == gens


def test_a_study_run_whose_out_dir_is_a_group_folder_opens(group, tmp_path, monkeypatch):
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [])
    sd = tmp_path / "workspace" / "studies" / "st"
    sd.mkdir(parents=True)
    (sd / "study.yaml").write_text(yaml.safe_dump({"title": "A study", "runs": [
        {"run_id": "group_lineages", "emitter": "parquet", "out_dir": str(group)}]}))
    workbench_runs._REG.clear()
    row = {r["run_id"]: r for r in workbench_runs.workspace_runs(tmp_path)}["group_lineages"]
    assert row["data"] == "opens" and len(row["lineages"]) == 3


def test_a_summary_only_folder_is_not_counted_as_opening(tmp_path):
    from viva_wholecell_explorer import lineages
    g = tmp_path / "only_summaries"
    _runner(g / "a_s0", saved_states=False)
    _runner(g / "b_s1", saved_states=False)
    assert lineages.container_lineages(g) == []


# --- a run's start, as study.yaml records it, for the All runs page's Started column and date filter ----

def _ts(text):
    import datetime as dt
    return dt.datetime.fromisoformat(text).timestamp()


@pytest.mark.parametrize("value, expected", [
    ("2026-06-11", _ts("2026-06-11")),                       # quoted date, as the studies write it
    ("2026-06-11T14:05:00", _ts("2026-06-11T14:05:00")),      # ISO date-time
    (1796767656.784491, 1796767656.784491),                  # epoch seconds, as runs.db records it
    ("1796767656", 1796767656.0),                             # epoch seconds written as text
    ("", None), ("not a date", None), (None, None), (True, None),
])
def test_a_recorded_start_is_read_whatever_its_form(value, expected):
    got = workbench_runs._when(value)
    assert got == (pytest.approx(expected) if expected is not None else None)


def test_study_yaml_runs_carry_their_recorded_start(tmp_path, monkeypatch):
    """Unquoted YAML dates, quoted ones and the other spellings the studies use all give the run its
    start; a run that records none has none (nothing is guessed from file times)."""
    import datetime as dt
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [])
    sd = tmp_path / "workspace" / "studies" / "st"
    sd.mkdir(parents=True)
    (sd / "study.yaml").write_text(
        "title: A study\nruns:\n"
        "  - {run_id: b_quoted, started_at: '2026-06-11'}\n"
        "  - {run_id: a_unquoted, started_at: 2026-03-02}\n"
        "  - {run_id: c_iso_key, started_at_iso: '2026-09-30T08:15:00'}\n"
        "  - {run_id: d_none}\n")
    workbench_runs._REG.clear()
    got = {r["run_id"]: r["started_at"] for r in workbench_runs.workspace_runs(tmp_path)}
    assert got["b_quoted"] == pytest.approx(_ts("2026-06-11"))
    assert got["a_unquoted"] == pytest.approx(dt.datetime(2026, 3, 2).timestamp())
    assert got["c_iso_key"] == pytest.approx(_ts("2026-09-30T08:15:00"))
    assert got["d_none"] is None


# --- each study on the All runs page lists its runs newest first --------------------------------------

def _study_row(run_id, started_at, variant=None, lineages=()):
    return {"workspace": "/ws", "study": "st", "study_title": "st", "run_id": run_id, "variant": variant,
            "seed": None, "status": "completed", "note": None, "start_gen": None, "generations": 3,
            "lineages": list(lineages), "out": None, "data": "opens" if lineages else "not on this machine",
            "investigation": "inv", "started_at": started_at}


def _studies(monkeypatch, reg):
    from viva_wholecell_explorer import server
    monkeypatch.setattr(server.lineages_mod, "lineage_meta",
                        lambda p: {"label": "L", "kept": "distilled", "name": "n", "gens": [{"gen": 1}]})
    monkeypatch.setattr(server.wb_runs, "chains", lambda reg: {})
    return server._studies_view(reg)


def test_a_studys_runs_are_newest_first_then_the_undated(monkeypatch):
    """Dates out of order on purpose, an openable run among them (it used to come first) and
    undated runs, which follow the dated ones in their earlier order."""
    reg = [_study_row("mid", 2_000.0), _study_row("undated_b", None), _study_row("old_here", 1_000.0, lineages=["/l"]),
           _study_row("newest", 3_000.0), _study_row("undated_a", None)]
    (st,) = _studies(monkeypatch, reg)
    assert [r["run_id"] for r in st["variants"][0]["runs"]] == ["newest", "mid", "old_here", "undated_a", "undated_b"]


def test_the_variant_with_the_latest_run_comes_first(monkeypatch):
    reg = [_study_row("a1", 1_000.0, variant="alpha"), _study_row("b1", 5_000.0, variant="beta"),
           _study_row("c1", None, variant="gamma", lineages=["/l"]), _study_row("a2", 3_000.0, variant="alpha")]
    (st,) = _studies(monkeypatch, reg)
    assert [v["variant"] for v in st["variants"]] == ["beta", "alpha", "gamma"]


# --- studies inside investigations, and the fields a run records its output in -----------------------

def _study(ws, rel, runs):
    sd = ws / rel
    sd.mkdir(parents=True)
    (sd / "study.yaml").write_text(yaml.safe_dump({"title": sd.name, "runs": runs}))
    return sd


@pytest.fixture
def recorded(tmp_path, monkeypatch):
    """A study inside an investigation whose runs record where their output went in each field the
    studies use. Lineage counts differ per run (3, 1, 2, 0) so no answer follows from another."""
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [])
    out = tmp_path / "out"
    for s in (0, 1, 2):
        _distilled(out / f"pat_s{s}", generations=[1, 2])
    _distilled(out / "via_store", generations=[3])
    _distilled(out / "dist_x" , generations=[2, 4])
    _distilled(out / "dist_y", generations=[1])
    _distilled(out / "own_folder", generations=[1, 2, 3])
    _distilled(out / "in_a_note", generations=[1])
    _study(tmp_path, "workspace/investigations/inv/studies/st", [
        {"name": "pattern", "params": json.dumps({"paths": "out/pat_s{0,1,2}/distilled.pq"})},
        {"name": "store", "emitter": {"kind": "parquet", "store": "out/via_store"}},
        {"name": "distilled", "emitter": {"kind": "parquet", "distilled": "out/dist_*/distilled.pq"}},
        {"name": "gone", "params": {"out_dir": "out/not_here"}},
        {"name": "own_folder", "emitter": {"kind": "parquet"}},
        {"name": "noted", "emitter": "parquet", "note": "distilled to out/in_a_note/"},
    ])
    workbench_runs._REG.clear()
    return {r["run_id"]: r for r in workbench_runs.workspace_runs(tmp_path)}


def test_a_study_inside_an_investigation_is_read(recorded):
    assert {r["study"] for r in recorded.values()} == {"st"}
    assert recorded["pattern"]["investigation"] == "inv"


@pytest.mark.parametrize("run_id, n", [("pattern", 3), ("store", 1), ("distilled", 2), ("own_folder", 1)])
def test_each_recorded_field_finds_the_runs_output(recorded, run_id, n):
    """``params.paths`` with {a,b} choices names one lineage per match; a wildcard too; a run that
    records no path opens from its own folder under out/, as a run the workbench lists does."""
    assert recorded[run_id]["data"] == "opens" and len(recorded[run_id]["lineages"]) == n


def test_a_recorded_location_that_is_gone_is_not_on_this_machine(recorded):
    assert recorded["gone"]["data"] == "not on this machine"


def test_a_path_written_in_a_note_is_not_read_as_a_location(recorded):
    assert recorded["noted"]["data"] == "no location recorded"


def test_choices_in_a_pattern_expand_like_the_shell():
    got = workbench_runs._braces("out/r_s{0,1}_{a,{b,c}}/x.pq")
    assert got == ["out/r_s0_a/x.pq", "out/r_s0_b/x.pq", "out/r_s0_c/x.pq",
                   "out/r_s1_a/x.pq", "out/r_s1_b/x.pq", "out/r_s1_c/x.pq"]


def test_a_run_in_two_studies_is_listed_in_each(tmp_path, monkeypatch):
    """The workbench ids a study.yaml-only run "<study>:<name>"; a later study can name the same run
    by its bare id. Each listing keeps its own study."""
    _distilled(tmp_path / "out" / "shared_s0", generations=[1, 2])
    for st in ("first", "later"):
        _study(tmp_path, f"workspace/investigations/inv/studies/{st}",
               [{"name": "shared_s0", "out_dir": "out/shared_s0"}])
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [
        {"run_id": "first:shared_s0", "study_slug": "first"}, {"run_id": "shared_s0", "study_slug": "later"}])
    workbench_runs._REG.clear()
    got = {r["run_id"]: (r["study"], r["data"]) for r in workbench_runs.workspace_runs(tmp_path)}
    assert got == {"first:shared_s0": ("first", "opens"), "shared_s0": ("later", "opens")}


def test_a_listed_run_whose_out_dir_is_gone_is_not_on_this_machine(tmp_path, monkeypatch):
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [
        {"run_id": "r_s0", "emitter": "sqlite", "config": {"out_dir": "out/r_s0"}}])
    workbench_runs._REG.clear()
    (row,) = workbench_runs.workspace_runs(tmp_path)
    assert row["data"] == "not on this machine"
