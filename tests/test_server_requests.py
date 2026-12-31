"""How the server finds and lists runs, and answers a request: which model, which run, which status. Needs no model."""
from __future__ import annotations

import json
import os
from types import SimpleNamespace as NS

import pytest
from server_parts import get, handler, post

from viva_wholecell_explorer import server

# ---- finding runs ----------------------------------------------------------------------------------------------


def test_a_hint_names_the_python_that_is_there(tmp_path):
    assert server._python_hint(tmp_path) == "python"
    py = tmp_path / ".venv" / "bin" / "python"
    py.parent.mkdir(parents=True)
    py.touch()
    assert server._python_hint(tmp_path) == str(py)


@pytest.mark.parametrize("before", [None, "0"])
def test_the_cache_check_is_skipped_only_for_a_while(monkeypatch, before):
    name = server.replay_jobs.SKIP_VERIFY
    monkeypatch.delenv(name, raising=False)
    if before:
        monkeypatch.setenv(name, before)
    with server._skip_cache_verify():
        assert os.environ[name] == "1"
    assert os.environ.get(name) == before


def test_a_run_is_gone_only_when_its_folder_is(tmp_path):
    assert not server._run_gone(NS(lineage=tmp_path)) and server._run_gone(NS(lineage=tmp_path / "gone"))


def test_a_generation_of_a_lineage_only_the_workbench_lists_is_opened(tmp_path, monkeypatch):
    monkeypatch.setattr(server, "discover_lineages", lambda *a: [])
    monkeypatch.setattr(server, "run_registry", lambda wait: [{"lineages": ["/x/a", "/x/b"]}])
    monkeypatch.setattr(server.lineages_mod, "lineage_meta", lambda p: {"name": p.rsplit("/", 1)[-1]})
    monkeypatch.setattr(server, "_remember_lineage", lambda p: None)
    monkeypatch.setattr(server.recorded_mod, "open_recorded", lambda name, lineages, root: NS(name=name, at=lineages[0]["path"], meta={}, version=0) if lineages else None)
    reg = server.RunRegistry(models=NS(default=NS(index_dir=tmp_path)))
    assert reg.open_recorded("recorded:b:2").at == "/x/b" and "recorded:b:2" in reg


def test_stores_are_looked_for_five_folders_down_and_not_in_hidden_or_history_folders(tmp_path):
    for p in ("a.zarr/in.zarr", "1/2/3/4/5/deep.zarr", "1/2/3/4/5/6/deeper.zarr", ".hidden/b.zarr", "history/c.zarr", "generation=1/d.zarr"):
        (tmp_path / p).mkdir(parents=True)
    assert sorted(p.name for p in server._stores_under(tmp_path)) == ["a.zarr", "deep.zarr"]


def test_a_run_that_is_no_replay_adds_no_lineage(monkeypatch):
    monkeypatch.setattr(server, "known_workspaces", lambda: [])
    monkeypatch.setattr(server, "SEEN_LINEAGES", set())
    assert server.discover_lineages([], {"r": NS(meta={})}) == []


# ---- listing them ----------------------------------------------------------------------------------------------

def _row(run_id, **more):
    return {"run_id": run_id, "study": "s", "study_title": "S", "workspace": "w", "variant": "v", "seed": 0, "status": None, "note": None, "start_gen": 1,
            "generations": 2, "lineages": [], "out": None, "started_at": None, **more}


def test_all_runs_says_a_studys_investigation_a_runs_settings_and_its_chain(monkeypatch):
    monkeypatch.setattr(server.wb_runs, "chains", lambda reg: {"/o": ["/o", "/o2"]})
    (st,) = server._studies_view([_row("a", config={"k": 1}, out="/o"), _row("b", investigation="inv")])
    assert st["investigation"] == "inv"
    assert {r["run_id"]: (r["config"], r["chain"]) for r in st["variants"][0]["runs"]} == {"a": ({"k": 1}, 2), "b": ({}, 0)}
    (alone,) = server._studies_view([_row("a")])
    assert alone["investigation"] == "(no investigation)"


def test_a_lineage_in_no_study_is_listed_with_no_chain(monkeypatch):
    monkeypatch.setattr(server, "discover_lineages", lambda *a: [{"path": "/l", "label": "l", "name": "l", "seed": 3}])
    monkeypatch.setattr(server.lineages_mod, "lineage_meta", lambda p: {"gens": [{"gen": 1}, {"gen": 2}], "kept": "distilled"})
    (st,) = server._unregistered_view([], {})
    (r,) = st["variants"][0]["runs"]
    assert (r["chain"], r["start_gen"], r["generations"], r["lineages"][0]["gens"]) == (0, 1, 2, [1, 2])


@pytest.mark.parametrize("layout, launched, sweep, by, replayable", [
    ("runner", True, True, None, [1]), ("workflow", True, True, "workbench", [1, 2]),
    ("workflow", True, False, None, []), ("workflow", False, True, "workflow", [0, 1, 2])])
def test_a_lineage_says_which_generations_can_be_replayed_and_from_whose_record(tmp_path, monkeypatch, layout, launched, sweep, by, replayable):
    """A runner's lineage from its own states; else the workbench's record of the run; else the sweep's."""
    meta = {"layout": layout, "cfg": {}, "summary": {}, "gens": [{"gen": g} for g in (0, 1, 2, None)], "max_min": None, "name": "l", "label": "l", "experiment_id": "x",
            "variant": None, "seed": 0, "perturbations": {}, "kept": "distilled"}
    monkeypatch.setattr(server.lineages_mod, "lineage_meta", lambda p: meta)
    monkeypatch.setattr(server, "_remember_lineage", lambda p: None)
    monkeypatch.setattr(server, "run_registry", lambda wait: [])
    run = {"out": "/o", "run_id": "r", "study": "s", "workspace": "w"}
    monkeypatch.setattr(server.wb_runs, "run_for", lambda d, reg: run if launched else None)
    monkeypatch.setattr(server.wb_runs, "chains", lambda reg: {})
    jobs = server.replay_jobs
    record = {"manifest": {"params": {"cache_dir": "/c"}, "spec_id": "s"}, "workspace": "w"}
    monkeypatch.setattr(jobs, "workbench_record", lambda r: record if r is not None and (by == "workbench" or layout == "runner") else None)
    monkeypatch.setattr(jobs, "vecoli_record", lambda d: None)
    monkeypatch.setattr(jobs, "workflow_record", lambda d: {"root": "/r", "variant": 0, "seed": 0, "record": {"config": {}}} if sweep else None)
    monkeypatch.setattr(jobs, "cache_check", lambda c: None)
    monkeypatch.setattr(jobs, "code_check", lambda c: None)
    got = server.lineage_info(tmp_path, {})
    assert got["replayable"] == replayable and [k for k in ("workbench", "workflow") if got[k]] == ([by] if by else [])


# ---- what is asked of it ---------------------------------------------------------------------------------------

def test_a_request_that_gives_no_length_is_read_as_empty(monkeypatch):
    asked = []
    monkeypatch.setattr(server.chat, "stream", lambda h, body: asked.append(body))
    h = handler(jobs=None)
    monkeypatch.setattr(server.mcp, "own_host", lambda h: True)
    h.sent.append(None)
    assert post(monkeypatch, h, "/api/chat/turn", b"{", said_length=False) is None and asked == [{}]
    assert post(monkeypatch, h, "/api/replay", b"{", said_length=False) == (501, {"error": "this Explorer was started without a runs folder"})


def test_a_recording_takes_only_the_options_the_model_offers(monkeypatch):
    monkeypatch.setattr(server.checkout_mod, "default", lambda: None)
    monkeypatch.setattr(server.checkout_mod, "family_of", lambda c: "m")
    monkeypatch.setattr(server.replay_jobs, "record_cap_s", lambda family: 60)
    h = handler(jobs=NS(record=lambda cache, name, **k: ({"name": name, "options": k["options"], "seed": k["seed"]}, 202)), index=NS(meta={"cache_dir": "c"}),
                _record_offer=lambda: {"options": [{"key": "full"}], "media": [], "conditions": []})
    ask = lambda *o: post(monkeypatch, h, "/api/record", json.dumps({"name": "n", "seed": 2, "options": o}).encode())      # noqa: E731
    assert ask("full") == (202, {"name": "n", "options": ["full"], "seed": 2})
    assert ask("full", "other") == (400, {"error": "this model offers no recording option other"})


def test_a_replay_is_deleted_by_its_name(monkeypatch):
    forgotten = []
    h = handler(jobs=NS(delete=lambda name: ({"deleted": name}, 200)), runs=NS(forget=forgotten.append))
    assert post(monkeypatch, h, "/api/replay-delete", b'{"name": "r1"}') == (200, {"deleted": "r1"}) and forgotten == ["r1"]


# ---- which model answers ---------------------------------------------------------------------------------------

def _asked(run=None, compared=None, **attrs):
    """A handler for one request, about ``run`` (named "r") of the model compared with, or of this one."""
    mine = NS(name="mine", index=attrs.pop("index", NS(meta={}, entries={})), catalog=attrs.pop("catalog", None), regulation=None, cache="/mine")
    models = NS(default=mine, compared=compared or {}, for_run=lambda r: r.model)
    return handler(models=models, runs={"r": run} if run is not None else {}, model=mine, **vars(mine) | attrs)


def test_a_molecule_asked_about_in_the_other_models_run_is_its_counterpart_there():
    index = NS(entity=lambda eid: {"id": eid}, meta={}, entries={})
    other, own = (NS(index=index, catalog=None, regulation=None) for _ in range(2))
    for model, want in ((other, "theirs:A"), (own, "A")):
        h = _asked(NS(name="r", model=model), {"b": other}, _counterpart_id=lambda key, eid, prefix="": "theirs:" + eid, _rna_role=lambda eid: {"role of": eid})
        assert get(h, "/api/entity?run=r&id=A") == (200, {"id": want, "role of": want})


def test_a_run_that_cannot_be_opened_is_said_with_its_reason(monkeypatch):
    for name in ("_model_source", "_organism", "_identity_of", "_part_kinds"):
        monkeypatch.setattr(server, name, lambda x: None)
    monkeypatch.setattr(server.replay_jobs, "explorer_code", lambda: {})
    monkeypatch.setattr(server, "REFUSED", {"refused": "its file changed"})
    h = _asked(_supports=lambda: {}, _model_name=lambda: "m", _family=lambda: None)
    del h.model
    h.models.default.settings = {"K": "1"}
    said = {r: get(h, f"/api/meta?run={r}")[1] for r in ("refused", "gone", "")}
    assert (said["refused"]["run_error"], said[""]["run_error"]) == ("its file changed", None) and "no run 'gone' here" in said["gone"]["run_error"]
    assert said[""]["model_settings"] == {"K": "1"}                                      # before any model is picked: the Explorer's own


def _search(q, limit="", **more):
    asked = []
    index = NS(meta={}, entries={"E1": {"short": "e1", "name": "enzyme one"}}, reaction_text=lambda rid: rid,
               search=lambda q, n: asked.append(n) or [{"id": f"m{i}"} for i in range(4)],
               reactions={r: {"type": "metabolic", "catalysts": ["E1[c]"]} for r in ("RX", "INSIDE", "BYENZ", "BYMOL")},
               search_reactions=lambda q: [(0, "RX", "RX"), (1, "INSIDE", "INSIDE"), (2, "BYENZ", "enzyme"), (3, "BYMOL", "participants")])
    procs = {n: {"path": n, "label": n, "name": n, "kind": "process", "process_class": "x." + n} for n in ("Atpsyn-first", "The atpsyn")}
    h = _asked(index=index, catalog=lambda: {"processes": procs}, _search_columns=lambda q, qs: [{"id": "col"}])
    code, body = get(h, f"/api/search?q={q}{limit and '&limit=' + limit}")
    return body["results"], asked


@pytest.mark.parametrize("q, by_id", [("ATPSYN", True), ("atpsyn", False)])
def test_what_is_searched_for_is_listed_in_the_order_it_is_most_likely_meant(q, by_id):
    """A reaction whose id only contains the text is listed for what looks like an id, not for a word."""
    rows, _ = _search(q)
    assert [r["id"] for r in rows] == ["process:Atpsyn-first", "reaction:RX", *(["reaction:INSIDE"] if by_id else []), "m0", "m1", "m2", "col", "m3",
                                       "process:The atpsyn", "reaction:BYENZ", "reaction:BYMOL"]
    said = {r["id"]: r["matched"]["text"] for r in rows if r["id"].startswith("reaction:")}
    assert (said["reaction:RX"], said["reaction:BYENZ"], said["reaction:BYMOL"]) == ("RX", "enzyme one", q)


@pytest.mark.parametrize("asked, used", [("", 12), ("5", 5), ("500", 50), ("0", 1), ("x", 12)])
def test_a_search_gives_as_many_as_asked_up_to_fifty(asked, used):
    assert _search("abc", asked)[1] == [used]


def test_a_molecules_reactions_are_given_and_an_unknown_ones_refused():
    h = _asked(index=NS(meta={}, entries={"A": {}}), _reactions=lambda eid, qs: {"id": eid})
    assert get(h, "/api/reactions?id=A") == (200, {"id": "A"}) and get(h, "/api/reactions?id=B")[0] == 404


def test_the_order_of_a_run_is_given_where_it_was_kept():
    model = NS(index=NS(meta={}, entries={}), catalog=None, regulation=None)
    run = NS(name="r", model=model, has_order=True, order=lambda: {"steps": [1]})
    assert get(_asked(run), "/api/run-order?run=r") == (200, {"steps": [1], "run": "r"})
    assert get(_asked(), "/api/run-order")[0] == 404
    run.has_order = False
    assert get(_asked(run), "/api/run-order?run=r")[0] == 404


@pytest.mark.parametrize("asked, unique", [("", True), ("&unique=1", True), ("&unique=0", False)])
def test_the_process_map_shows_unique_molecules_unless_told_not_to(asked, unique):
    model = NS(index=NS(meta={}, entries={"A": {"short": "a"}}), catalog=None, regulation=None)
    run = NS(name="r", model=model, summary=lambda: {}, process_map=lambda exclude, only, unique: {"links": [{"species": [{"species": "A[c]"}]}], "unique": unique})
    code, m = get(_asked(run), f"/api/process-map?run=r{asked}")
    assert m["unique"] is unique and m["links"][0]["species"] == [{"species": "A[c]", "id": "A", "name": "a"}]


def test_measurements_are_the_models_and_with_a_run_what_it_kept(monkeypatch):
    monkeypatch.setattr(server.measurements_mod, "measurements", lambda cat, rec: {"said": rec})
    run = NS(name="r", model=NS(index=NS(meta={}, entries={}), catalog=None, regulation=None))
    more = {"_recorded": lambda qs: ({"areas": 1}, 200), "_measure_new_missing": lambda run, meas: None}
    assert get(_asked(run, **more), "/api/measurements?run=r")[1]["said"] == {"areas": 1}
    assert get(_asked(**more), "/api/measurements")[1]["said"] is None


def test_what_is_not_there_is_answered_as_not_found():
    model = NS(index=NS(meta={}, entries={"A": {}}), catalog=None, regulation=None)
    h = _asked(NS(name="r", model=model, meta={}))
    assert get(h, "/api/replay-diff?run=r") == (404, {"error": "not a replay compared with its original"})
    assert get(h, "/api/run-molecule?run=r&id=B") == (404, {"error": "unknown identifier"})
    assert h._recorded({"run": "r"}) == ({"error": "no per-time-step output recorded for this run", "run": "r"}, 404)


# ---- one molecule, one column ----------------------------------------------------------------------------------

def test_a_molecule_the_run_kept_nothing_of_is_said_and_one_it_kept_is_shown(monkeypatch):
    monkeypatch.setattr(server, "_not_recorded", lambda run, e: "not kept")
    entries = {"unique:X": {"compartments": []}, "unique:Y": {"compartments": []}, "A": {"compartments": [{"species": "A[c]"}]}}
    run = NS(name="r", meta={"sim_data_sha256": "1"}, summary=lambda: {}, unique=lambda t: {"type": t} if t == "X" else None, partition=lambda sp: [],
             species=lambda sp: {"writers": [{"writer": 0}, {"writer": 1}]}, writer_unique=lambda: {1: {"X": [2, 0]}})
    h = handler(runs={"r": run}, index=NS(meta={}, entries=entries), _tu_mrna=lambda *a: None, _metabolism_split=lambda *a: None, _tu_rrna=lambda *a: None)
    x, y, a = (h._run_molecule({"run": "r", "id": i})[0] for i in ("unique:X", "unique:Y", "A"))
    assert "not_recorded" not in x and x["species"][0]["type"] == "X"
    assert (y["not_recorded"], y["species"]) == ("not kept", [])
    assert a["species"][0]["writers"] == [{"writer": 0}, {"writer": 1, "unique": {"X": [2, 0]}}] and "not_recorded" not in a


def test_a_runs_columns_are_found_by_their_words_five_at_most(monkeypatch):
    monkeypatch.setattr(server.run_view, "history_schema", lambda run: [NS(name=f"listeners__mass__pool_{i}") for i in range(7)] + [NS(name="global_time")])
    h = handler(runs={"r": NS(name="r", meta={"parquet_dir": "/p"}), "none": NS(name="none", meta={})})
    assert [x["matched"]["text"] for x in h._search_columns("pool", {"run": "r"})] == [f"listeners__mass__pool_{i}" for i in range(5)]
    assert h._search_columns("pool", {"run": "none"}) == [] == h._search_columns("pool", {})
