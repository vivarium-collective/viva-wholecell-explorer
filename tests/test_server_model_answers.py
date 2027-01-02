"""What the server says of a model: beside another model or run, its lists, its parameters and its media. Every number is
worked out by hand on small made-up models. Needs no model."""
from __future__ import annotations

import io
from types import SimpleNamespace as NS

import pytest
from server_parts import handler, recorded

from viva_wholecell_explorer import catalog, server

ENTRIES = {"TU1": {"kind": "transcription unit", "short": "abOp"}, "P1": {"kind": "protein", "short": "PrtA"}, "P2": {"kind": "protein"},
           "CPX": {"kind": "protein complex"}, "MET": {"kind": "metabolite"}}
REG = {"tus": [{"id": "TU1[c]", "cistrons": [0, 1], "basal_prob": 0.1}], "monomers": {"P1": {"cistron": 0}, "P2": {"cistron": 1}}, "tfs": [{"id": "CPX", "gene": "trpR"}]}


def _model(cache, entries=ENTRIES, reg=REG, **more):
    return NS(cache=cache, index=NS(entries=entries, reactions={"RX": {}}, meta={}), regulation=lambda: reg, catalog=lambda: {}, **more)


# ---- beside another run ----------------------------------------------------------------------------------------

def test_the_two_sides_of_a_comparison(monkeypatch):
    monkeypatch.setattr(server.lineages_mod, "lineage_meta", lambda p: None if "none" in str(p) else {"label": str(p)})
    monkeypatch.setattr(server, "run_registry", lambda wait: [])
    runs = {"r": NS(name="r", meta={"replay": {"source_run": "/mine"}}), "alone": NS(name="alone", meta={})}
    h = handler(runs=runs)
    names = lambda **qs: (lambda s: s and [g["name"] for g in s["groups"]])(h._compare_sides(qs))                    # noqa: E731
    assert names(run="r", vsl="/other") == ["this lineage (/mine)", "/other"]             # a replay stands in its original's lineage
    assert names(run="r", vsl="/none") is None and names(run="alone", vsl="/other") is None
    assert names(run="r", cmp="b") == ["this run (r)", "b"] and names(run="r", cmp="r") is None and names(run="r") is None


def _differing(monkeypatch, same=False):
    mine, base = _model("/a"), _model("/a" if same else "/b")
    monkeypatch.setattr(server.checkout_mod, "has_build", lambda c, **k: True)
    monkeypatch.setattr(server, "_model_source", lambda c: {"kind": "own"})
    monkeypatch.setattr(server.replay_jobs, "cache_check", lambda c: {"fresh": True})
    monkeypatch.setattr(server.differences_mod, "model_diff", lambda *a: {
        "species_new": [{"id": "MET"}, {"id": "CPX"}], "reactions_new": ["RX"], "inputs": [], "refit": [{"id": "x", "entity": "P1"}]})
    return handler(runs={"r": NS(name="r", meta={"cache_dir": "/a"})}, models=NS(default=base, for_run=lambda r: mine), _code_diff=lambda *a: {},
                   _perturbations=lambda run: {"TU1[c]": 2.0, "TU9[c]": 0.0} if not same else {})


def test_what_differs_is_counted_by_list_and_marked_on_the_proteins_a_changed_unit_makes(monkeypatch):
    got, code = _differing(monkeypatch)._differences({"run": "r"})
    assert code == 200 and not got["same_model"] and got["reason"] == "variant"
    assert got["per_category"] == {"parameters": 3, "tus": 1, "proteins": 2, "complexes": 1, "metabolites": 1, "tfs": 1, "reactions": 1}
    unit, unknown = got["perturbations"]
    assert (unit["name"], unit["also"]) == ("abOp", [{"id": "P1", "name": "PrtA"}, {"id": "P2", "name": "P2"}])
    assert (unknown["name"], unknown["also"]) == ("TU9", [])


def test_a_run_of_the_same_model_differs_in_nothing(monkeypatch):
    got, _ = _differing(monkeypatch, same=True)._differences({"run": "r"})
    assert got["same_model"] and got["reason"] is None and set(got["per_category"].values()) == {0}


def test_without_a_run_there_is_nothing_to_differ():
    assert handler(runs={}, models=NS())._differences({})[1] == 404


def test_the_run_to_compare_with_is_another_of_the_plain_model_with_the_same_seed():
    runs = {n: NS(name=n, meta={"cache_dir": c, "seed": s}, changed=x) for n, c, s, x in (
        ("open", "/b", 1, {}), ("seed 0", "/b", 0, {}), ("seed 1", "/b", 1, {}), ("changed", "/b", 1, {"k": 1}), ("other model", "/c", 1, {}))}
    h = handler(runs=runs, models=NS(default=NS(cache="/b")), _perturbations=lambda r: r.changed)
    assert h._baseline_run({"run": "open"}) == ({"run": "seed 1", "same_seed": True}, 200)
    del runs["seed 1"]
    assert h._baseline_run({"run": "open"}) == ({"run": "seed 0", "same_seed": False}, 200)


def test_molecules_that_came_out_differently_are_counted_by_list():
    marks = {k: {"differs": d} for k, d in (("P1", True), ("P2", False), ("TU1", True), ("CPX", True), ("MET", True), ("gene:g", True), ("not in the model", True))}
    h = handler(_behaviour=lambda qs: (marks, "that", 9, {"methods": "m", "tested": True}), index=NS(entries=ENTRIES), regulation=lambda: REG)
    got, _ = h._behaviour_counts({"cmp": "that"})
    assert {k: got[k] for k in ("proteins", "tus", "tfs", "complexes", "metabolites")} == {"proteins": 1, "tus": 1, "tfs": 1, "complexes": 1, "metabolites": 1}
    assert h._behaviour_counts({}) == ({"none": True}, 200)


# ---- beside another model --------------------------------------------------------------------------------------

def _pairs(**kinds):
    empty = {"pairs": {}, "only_a": [], "only_b": [], "ambiguous_a": []}
    return {k: dict(empty, **kinds.get(k, {})) for k in ("proteins", "metabolites", "complexes", "tus", "processes")}


def test_processes_are_paired_by_what_they_did_where_that_pairs_them(monkeypatch):
    matched = _pairs(processes={"only_a": ["process:p", "process:z"], "only_b": [{"id": "process:q"}, {"id": "process:w"}]})
    runs = {n: NS(name=n, offsets=[0]) for n in "ab"}
    h = handler(_matched=lambda key: (matched, "mine", "theirs"), runs=runs, models=NS(compared={"k": NS(catalog=lambda: {"processes": {"q": {"label": "Q"}}})}))
    monkeypatch.setattr(server.matching_mod, "process_profile", lambda run, rename: {})
    did = {}
    monkeypatch.setattr(server.matching_mod, "match_processes_by_action", lambda a, b: did)
    assert h._matched_for("k", {"run": "a", "vsrun": "b"}) == (matched, "mine", "theirs")
    did["p"] = {"id": "q", "shared": 6, "score": 0.5}
    h._action_pairs.clear()
    got, this, other = h._matched_for("k", {"run": "a", "vsrun": "b"})
    p = got["processes"]
    assert (this, other) == ("mine", "theirs") and (p["pairs"]["process:p"]["id"], p["pairs"]["process:p"]["name"]) == ("process:q", "Q")
    assert p["only_a"] == ["process:z"] and [x["id"] for x in p["only_b"]] == ["process:w"]


def test_an_id_in_the_other_model():
    matched = _pairs(proteins={"pairs": {"A": {"id": "a"}}}, processes={"pairs": {"process:p": {"id": "process:q"}}})
    h = handler(_matched=lambda key: (matched, "", ""), models=NS(default=NS(index=NS(entries={"A": {}, "B": {}}, reactions={"RX": {}}))))
    assert [h._counterpart_id("k", x) for x in ("A", "B", "RX", "theirs")] == ["a", "", "", "theirs"]
    assert [h._counterpart_id("k", x, "process:") for x in ("p", "z")] == ["q", ""]


def test_a_model_that_is_not_compared_with_is_said_not_to_be(monkeypatch):
    matched = _pairs(proteins={"pairs": {"A": {"id": "a"}}})
    other = NS(code=lambda: {"checkout": "/c"}, family="f")
    h = handler(models=NS(default=NS(), compared={"k": other}), runs={}, _matched=lambda key: (matched, "mine", "theirs"))
    assert h._vs_entity({"with": "x"})[1] == h._compare({"with": "x"})[1] == 404
    assert h._vs_entity({"with": "k", "id": "A"}) == ({"kind": "proteins", "pair": {"id": "a"}, "other": "theirs"}, 200)
    monkeypatch.setattr(server.compare_mod, "describe", lambda model, key, *a, **k: key)
    monkeypatch.setattr(server.compare_mod, "overview", lambda a, b: {"sides": [a, b]})
    for name in ("model_name", "family_of", "default"):
        monkeypatch.setattr(server.checkout_mod, name, lambda *a: "m")
    monkeypatch.setattr(server, "_organism_of", lambda m: None)
    monkeypatch.setattr(server, "_supports", lambda *a: {})
    monkeypatch.setattr(server.matching_mod, "summary", lambda m: {})
    assert h._compare({"with": "k"})[0]["sides"] == ["this", "k"]


COLS = [catalog.col("name", "Name", "link"), catalog.col("made", "Made", "num", True)]


@pytest.mark.parametrize("cols, run, qs, theirs, why", [
    (COLS, "r", {}, None, "other"), (COLS, None, {}, None, None), (COLS[:1], "r", {}, None, None), (COLS, None, {"vsrun": "b"}, COLS, "this"),
    (COLS[:1], "r", {"vsrun": "b"}, COLS, "this_none"), (COLS, "r", {"vsrun": "b"}, COLS[:1], "other_none"), (COLS, "r", {"vsrun": "b"}, COLS, None)])
def test_a_list_says_which_run_is_wanting_to_show_the_two_side_by_side(cols, run, qs, theirs, why):
    h = handler(_other_rows=lambda kind, qs: ((theirs, [{"id": "a", "made": 3}], [], {}), "b"))
    got = h._vs_run_columns("proteins", qs, (cols, [{"id": "A", "vs_match": True, "vs_ids": ["a"]}], [], {"vs_other": "that"}), run)
    assert got[3].get("vs_run_wanted") == why
    if qs and why is None:
        assert got[1][0]["vs_made"] == 3


def test_the_other_models_own_rows_are_sorted_as_asked():
    rows = [{"id": i, "v": v} for i, v in (("a", 1), ("b", 3), ("c", 2), ("both", 9))]
    h = handler(_other_rows=lambda kind, qs: ((COLS, rows, [], {}), "b"))
    got = h._other_only_table("proteins", {"sort": "v"}, {"items": [{"id": i} for i in "abc"]})
    assert [r["id"] for r in got["rows"]] == ["b", "c", "a"] and got["total"] == 3


# ---- the lists -------------------------------------------------------------------------------------------------

def _never(*a, **k):
    raise AssertionError("not to be asked for")


def _lists(monkeypatch, rows=(), parca=True, counts=None, **more):
    monkeypatch.setattr(catalog, "param_counts", lambda *a: counts or {})
    monkeypatch.setattr(server.checkout_mod, "default", lambda: None)
    monkeypatch.setattr(server.checkout_mod, "family_of", lambda c: None)
    monkeypatch.setattr(server.param_flow, "list_values", lambda family: {})
    asked = {"index": NS(meta={}, entries={}), "catalog": lambda: {}, "regulation": lambda: {}, "models": NS(compared={}), "_supports": lambda: {"parca": parca},
             "_recorded_for": lambda qs: (None, None), "_overlaid": _never, "_differences": _never, "_new_missing": lambda kind, qs, rows: (rows, None),
             "_catalog_rows": lambda kind, qs: ((COLS, list(rows), [], {"total": len(rows)}), None), "_met_sub": _never}
    return handler(**asked | more)


SUBS = [k for k, *_ in catalog.PARAM_SUBS]


def test_a_model_without_parca_opens_its_parameters_on_the_first_list_it_has(monkeypatch):
    h = _lists(monkeypatch, parca=False, counts={SUBS[4]: 3, SUBS[6]: 1})
    out, _ = h._catalog({"kind": "parameters"})
    assert out["sub"] == SUBS[4] and [(x["key"], x["count"]) for x in out["subs"]] == [(SUBS[4], 3), (SUBS[6], 1)]
    assert h._catalog({"kind": "proteins"})[0]["kind"] == "proteins"


def test_a_list_is_given_a_page_at_a_time(monkeypatch):
    h = _lists(monkeypatch, [{"id": str(i)} for i in range(5)])
    pages = [[r["id"] for r in h._catalog({"kind": "proteins", "page": p, "size": "2"})[0]["rows"]] for p in ("0", "1", "2", "-1")]
    assert pages == [["0", "1"], ["2", "3"], ["4"], ["0", "1"]]


def test_the_parameters_only_one_model_has_are_counted_where_they_are(monkeypatch):
    diff = {"model": {"params_only": {SUBS[1]: {"new": [1, 1], "missing": [1]}}}, "perturbations": [{}, {}]}
    monkeypatch.setattr(catalog, "overlay_setup", lambda built, d, kind, sub: built)
    out, _ = _lists(monkeypatch, _differences=lambda qs: (diff, 200))._catalog({"kind": "parameters", "ref": "main"})
    assert {x["key"]: x["differ"] for x in out["subs"] if x["differ"]} == {SUBS[1]: 3, "basal_prob": 2} and out["sub"] == SUBS[1]


def test_a_list_says_how_its_rows_were_compared_or_why_not(monkeypatch):
    monkeypatch.setattr(catalog, "overlay_behaviour", lambda built, *a: built)
    how = {"mode": "seeds", "n_mine": 3, "n_ref": 4, "methods": "t test", "tested": True}

    def missing(name):
        raise FileNotFoundError(name)
    monkeypatch.setattr(server.comparison_routes, "store", lambda: NS(get=missing))
    s = _lists(monkeypatch, [{"id": "a"}], _behaviour=lambda qs: ({}, "that", 1, how))._catalog({"kind": "proteins", "cmp": "b", "comparison": "c"})[0]["summary"]
    assert (s["total"], s["behav_mode"], s["behav_n_mine"], s["behav_n_ref"], s["behav_methods"]) == (1, "seeds", 3, 4, "t test")
    assert s["cmpg_error"] == "comparison 'c': not saved"


def test_a_parameter_list_stands_beside_the_other_models(monkeypatch):
    pairs = {"pairs": {"x": {"id": "y", "name": "y", "basis": "name", "value": 2}}, "only_b": [{"id": "z"}]}
    found = [({}, "mine", "theirs")]
    more = {"_param_pairs": lambda key, matched, qs: pairs, "_other_only_table": lambda *a: None, "_matched_for": lambda key, qs: found[0]}
    h = _lists(monkeypatch, [{"id": "x"}], **more)
    h._catalog_rows = lambda kind, qs: (([COLS[0], catalog.col("value", "Value", "val")], [{"id": "x", "value": 1}], [], {}), None)
    out, _ = h._catalog({"kind": "parameters", "vsmodel": "k"})
    assert out["vs_only_other"]["n"] == 1 and (out["rows"][0]["value"], out["rows"][0]["vs_value"]) == (1, 2)
    found[0] = None                                                        # the other's catalog is still being built
    assert "vs_only_other" not in h._catalog({"kind": "parameters", "vsmodel": "k"})[0]


def test_a_whole_list_of_parameters_says_once_which_setting_reads_it(monkeypatch):
    h = _lists(monkeypatch, _param_graph=lambda: {})
    monkeypatch.setattr(server.param_flow, "list_values", lambda family: {"scalars": ["v"]})
    monkeypatch.setattr(server.param_flow, "flow", lambda graph, values: None)
    monkeypatch.setattr(server.param_flow, "in_cell", lambda *a: {"processes": [
        {"label": n, "path": n, "via": via, "when": [], "settings": s} for n, via, s in (("p", [], ["s1", "s2"]), ("q", [], []), ("r", ["made"], ["s"]))]})
    assert [(u["label"], u["setting"]) for u in h._catalog({"kind": "parameters"})[0]["used"]] == [("p", "s1"), ("q", None)]


def test_a_list_is_exported_whole_and_metabolites_by_their_group(monkeypatch):
    rows = [{"id": str(i), "name": f"n{i}", "made": None if i == 1 else i} for i in range(3)]
    h = _lists(monkeypatch, rows, send_response=lambda s: None, send_header=lambda *a: None, end_headers=lambda: None)

    def export(**qs):
        h.wfile = io.BytesIO()
        h._catalog_csv(qs)
        return h.wfile.getvalue().decode().split()
    assert export(kind="proteins") == ["id,Name,Made", "0,n0,0", "1,n1,", "2,n2,2"]
    h._met_sub = lambda built, qs, run: ((built[0], built[1][:1], built[2], built[3]), ("all", []))
    assert export(kind="metabolites") == ["id,Name,Made", "0,n0,0"]


def test_processes_only_one_code_has_are_listed():
    diff = {"processes": {"new": ["fresh"], "missing": ["old"]}, "ref_label": "main"}
    h = handler(runs={"r": NS(name="r")}, _differences=lambda qs: ({}, 200), _code_diff=lambda run: diff)
    rows, n = h._new_missing("processes", {"run": "r"}, [{"id": "a/old", "name": "Old"}, {"id": "a/kept"}])
    assert [(r["id"], r.get("nm")) for r in rows] == [("a/old", "missing"), ("a/kept", None), ("fresh", "new")] and (n["new"], n["missing"]) == (1, 1)


def test_what_a_model_lacks_is_read_from_the_plain_models_own_list(monkeypatch):
    monkeypatch.setattr(catalog, "parameters", lambda index, reg, cat, sub: ([], ["parameters of " + sub]))
    monkeypatch.setattr(server.differences_mod, "category_rows", lambda kind, *a: ["rows of " + kind])
    h = handler(models=NS(default=_model("/b")))
    assert h._reference_rows("parameters", "scalars") == ["parameters of scalars"] and h._reference_rows("proteins", "scalars") == ["rows of proteins"]


def test_only_a_generation_that_kept_part_of_its_output_is_marked_with_what_it_kept(monkeypatch):
    monkeypatch.setattr(server.run_view, "recorded_entities", lambda run, index: {"A": {}})
    runs = {k: object.__new__(server.recorded_mod.RecordedRun) for k in ("distilled", "full history")}
    for k, r in runs.items():
        r.kept, r.name = k, k
    runs["replay"] = NS(name="replay")
    h = handler(_run=lambda qs: runs.get(qs.get("run")), models=NS(for_run=lambda r: NS(index=None)))
    assert h._recorded_for({"run": "distilled"}) == (runs["distilled"], {"A": {}})
    assert h._recorded_for({"run": "full history"}) == h._recorded_for({"run": "replay"}) == h._recorded_for({}) == (None, None)


@pytest.mark.parametrize("kind", ["proteins", "tus", "tfs"])
def test_a_list_reads_what_the_open_run_recorded(monkeypatch, kind):
    class Series:
        available = staticmethod(lambda run: True)

        def __init__(self, run, reg): self.of = run.name
    monkeypatch.setattr(server.regulation_mod, "ExpressionSeries", Series)
    monkeypatch.setattr(catalog, kind, lambda *a: ([], [], [], {"series": next(x for x in a if isinstance(x, Series)).of}))
    run = NS(name="r", meta={"sim_data_sha256": "1"})
    h = handler(_rates_for=lambda qs, out: (None, run), index=NS(meta={"sim_data_sha256": "1"}, reactions={}), regulation=lambda: {})
    (_, _, _, summary), name = h._catalog_rows(kind, {"run": "r"})
    assert (summary["series"], name) == ("r", "r")


# ---- parameters ------------------------------------------------------------------------------------------------

def test_a_parameter_says_which_processes_read_it_and_when(monkeypatch):
    use = lambda label, settings, when: {"label": label, "path": label, "settings": settings, "via": [], "when": [], "setting_when": when}        # noqa: E731
    monkeypatch.setattr(catalog, "parameters", lambda *a: ([COLS[0], COLS[1]], [{"id": "k", "name": "k"}], [], {}))
    h = handler(_rates_for=lambda qs, out: (None, None), index=NS(meta={}), regulation=lambda: {}, catalog=lambda: {}, _param_graph=lambda: {},
                _param_goes=lambda sub, r: {"processes": [use("p", ["s"], {"s": "it is on"}), use("q", ["s", "t"], {"s": "it is on"})], "says": "", "unused": False})
    (r,) = h._catalog_rows("parameters", {"sub": "scalars"})[0][1]
    assert [(u["label"], u["setting"], u["when"]) for u in r["used"]] == [("p", "s", ["it is on"]), ("q", "s", [])] and r["used_text"] == "p, q"
    h._param_graph = lambda: None
    h._catalog_cache.clear()
    monkeypatch.setattr(catalog, "parameters", lambda *a: ([COLS[0], COLS[1]], [{"id": "k", "name": "k"}], [], {}))
    assert "used" not in h._catalog_rows("parameters", {"sub": "scalars"})[0][1][0]


def test_only_code_laid_out_as_parcas_is_traced(monkeypatch):
    monkeypatch.setattr(server.checkout_mod, "default", lambda: "/m")
    monkeypatch.setattr(server.param_flow, "code_graph", lambda: {"read": 1})
    assert handler(_supports=lambda: {"parca": True})._param_graph() == {"read": 1} and handler(_supports=lambda: {"parca": False})._param_graph() is None


@pytest.mark.parametrize("found, named, unused, says", [
    ({"processes": [{}]}, [], False, "nothing"), ({"read_by": [{"code": "f.py:3"}]}, [], False, "ParCa only"),
    ({"elsewhere": ["x"]}, [], False, "a process this cell does not run"), ({}, ["f.py"], False, "not traced"), ({}, [], True, "nothing")])
def test_a_parameter_is_unused_only_when_no_code_reads_or_names_it(monkeypatch, tmp_path, found, named, unused, says):
    monkeypatch.setattr(server.param_flow, "starts_of", lambda *a: [])
    monkeypatch.setattr(server.param_flow, "flow", lambda *a: {})
    monkeypatch.setattr(server.param_flow, "in_cell", lambda *a: {"processes": [], "read_by": [], "makes": [], "elsewhere": [], **found})
    monkeypatch.setattr(server.param_flow, "named_in", lambda *a: named)
    monkeypatch.setattr(server.checkout_mod, "default", lambda: tmp_path)
    monkeypatch.setattr(server.checkout_mod, "package_of", lambda c: "pkg")
    got = handler(_param_graph=lambda: {}, catalog=lambda: {})._param_goes("scalars", {"name": "k"})
    assert (got["unused"], got["says"]) == (unused, says)


def test_what_reaches_a_process_is_looked_for_among_the_cells_own(monkeypatch):
    monkeypatch.setattr(server.checkout_mod, "default", lambda: None)
    monkeypatch.setattr(server.checkout_mod, "family_of", lambda c: None)
    monkeypatch.setattr(server.param_flow, "list_values", lambda family: {"kinetics": ["v"]})
    monkeypatch.setattr(server.param_flow, "flow", lambda *a: {})
    monkeypatch.setattr(server.param_flow, "in_cell", lambda graph, got, procs: {"processes": [{"path": p, "via": []} for p in procs]})
    h = handler(_param_graph=lambda: {}, index=NS(), catalog=lambda: {"processes": {"met": {}, "other": {}}}, _catalog_rows=lambda kind, qs: (([], [], [], {}), None))
    assert [(x["hash"], x["path"]) for x in h._feeds("met")] == [("#browse=parameters&sub=kinetics", "met")]


def test_a_parameters_page_is_its_own_row_and_an_unknown_one_is_not_found():
    rows = [{"id": "k@20", "name": "k", "doubling": 20, "value": 1, "used": []}, {"id": "k@60", "name": "k", "doubling": 60, "value": 3}]
    h = handler(_catalog_rows=lambda kind, qs: (([], rows, [], {}), None), _param_graph=lambda: None)
    got, code = h._parameter({"id": "growth_rate:k@20"})
    assert code == 200 and (got["value"], [x["value"] for x in got["course"]]) == (1, [1, 3]) and "used" not in got
    assert h._parameter({"id": "growth_rate:none"}) == h._parameter({"id": "kinetics:k@20"}) == ({"error": "unknown parameter"}, 404)


# ---- what a run's code records ---------------------------------------------------------------------------------

def test_only_a_model_the_baseline_is_made_with_is_compared_with_it(monkeypatch):
    for name, f in (("load", lambda *a: None), ("warm", lambda *a: None), ("status", lambda *a: "being made")):
        monkeypatch.setattr(server.baseline_mod, name, f)
    said = [handler(models=NS(default=NS(cache="/b", index_dir="/i")), _supports=lambda p=p: {"parca": p})._code_diff(NS(name="r"), None)["status"] for p in (True, False)]
    assert said == ["being made", "unavailable"]


def test_a_measurement_the_run_lacks_is_listed_under_its_listener(monkeypatch):
    monkeypatch.setattr(server.baseline_mod, "load", lambda *a: {"listener_columns": ["listeners__grp__x", "listeners__mass__one"]})
    monkeypatch.setattr(server.baseline_mod, "checkout_source", lambda: None)
    field = lambda c, kept=False: {"column": c, "recorded": kept}                                                    # noqa: E731
    meas = {"areas": [{"area": "A", "listeners": [{"name": "mass", "fields": [field("listeners__mass__a", True), field("listeners__mass__one"),
                                                                                     field("listeners__mass__none"), field("listeners__grp")]}]},
                      {"area": "Empty", "listeners": []}]}
    h = handler(models=NS(default=NS(cache="/b", index_dir="/i")),
                _code_diff=lambda run: {"status": "ready", "listeners": {"new": ["listeners__mass__a"], "missing": ["listeners__mass__dry__cell_part"]}})
    n = h._measure_new_missing(NS(name="r"), meas)
    fields = {f["column"]: f for a in meas["areas"] for L in a["listeners"] for f in L["fields"]}
    assert {c: f.get("nm") for c, f in fields.items()} == {"listeners__mass__a": "new", "listeners__mass__one": None, "listeners__mass__none": "unwritten",
                                                          "listeners__grp": None, "listeners__mass__dry__cell_part": "missing"}
    assert fields["listeners__mass__dry__cell_part"]["label"] == "dry cell part" and (n["new"], n["missing"]) == (1, 1)
    assert [a["n_fields"] for a in meas["areas"]] == [sum(len(L["fields"]) for L in a["listeners"]) for a in meas["areas"]]


def test_the_models_kinetic_reactions_are_counted():
    m = _model("/a", facts=lambda: {"sizes": {"tRNA": 2}})
    m.catalog = lambda: {"flags": {"kinetic_reactions": ["a", "b", "c"]}}
    assert handler(_model_of=lambda run: m)._model_facts(None)["sizes"] == {"tRNA": 2, "kinetically constrained reaction": 3}


def test_a_list_of_values_says_what_each_is_of_and_when_all_are_zero(monkeypatch):
    def lengths(run, cols, nonzero):
        nonzero.add("some")
        return {"zero": (3, 3), "some": (3, 3), "empty": (0, 0)}
    monkeypatch.setattr(server.run_view, "vector_lengths", lengths)
    monkeypatch.setattr(server.measurements_mod, "describe_list", lambda c, n, sizes: {"drawn": "each tRNA's page"})
    fields = [{"column": c, "array": True, "recorded": True} for c in ("zero", "some", "empty", "unread")]
    h = handler(_model_facts=lambda run: {"sizes": {}, "ids": {"tRNA": ["ala-tRNA[c]"]}}, index=NS(entries={"ala-tRNA": {"short": "alaT"}}))
    h._describe_lists(NS(name="r"), {"areas": [{"listeners": [{"fields": fields}]}]})
    assert [f["column"] for f in fields if f["per"].get("all_zero")] == ["zero"]
    assert fields[0]["per"]["drawn_pages"] == [{"id": "ala-tRNA", "name": "alaT (ala)"}]


# ---- media -----------------------------------------------------------------------------------------------------

def test_a_run_is_flagged_when_its_own_model_has_no_condition_for_its_medium(monkeypatch, tmp_path):
    fitted = lambda *media: {"media": {"conditions": {m: {"nutrients": m} for m in media}}}                          # noqa: E731
    own, other = _model(tmp_path / "own", reg=fitted("minimal")), _model(tmp_path / "other", reg=fitted("rich"))
    recorded(monkeypatch, {"global_time": [1.0], "listeners__fba_results__media_id": ["rich"]})
    h = handler(models=NS(default=own, for_cache=lambda c: other))
    assert h._medium_flag(NS(name="a"), own.cache)["level"] == "warn" and h._medium_flag(NS(name="b"), other.cache) is None


def test_the_media_page_names_each_factor_by_its_gene_and_shows_the_runs_exchange(monkeypatch, tmp_path):
    class Exchange:
        def __init__(self, run, ids): self.ids, self.mean, self.lo, self.hi, self.media_ids = ["GLC[p]", "O2[p]"], [-3, -9], [-4, -9], [0, -9], ["minimal"]
    monkeypatch.setattr(server, "ExchangeFluxes", Exchange)
    reg = {"tfs": [{"id": "OTHER", "gene": "crp"}, {"id": "CPX", "gene": "trpR"}], "media": {"tf_conditions": {"CPX": {}, "NOGENE": {}}, "media": {"minimal": {"GLC": 20.0}}}}
    run = NS(name="r", meta={"sim_data_sha256": "1", "parquet_dir": str(tmp_path)})
    h = handler(regulation=lambda: reg, index=NS(entries={"GLC": {"short": "glucose"}}, meta={"sim_data_sha256": "1"}), runs={"r": run}, _import_limits=lambda run: {})
    got, _ = h._media({"run": "r"})
    assert [x["name"] for x in got["tf_conditions"]] == ["TrpR", "NOGENE"]
    assert [(x["id"], x["mean"]) for x in got["exchange"]] == [("O2", -9), ("GLC", -3)] and (got["run"], got["medium"]) == ("r", "minimal")
    assert got["composition"] == [{"id": "GLC", "name": "glucose", "mM": 20, "unlimited": False}]
