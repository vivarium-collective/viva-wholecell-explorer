"""The Explorer's /api/ask/* routes over HTTP, on a real Explorer server (port 0) reading a
synthetic lineage: a run is opened by name, a refusal is an answer (200), focus round-trips, and a
pasted answer is checked against the data it cites."""
from __future__ import annotations

import json
import threading
import urllib.parse
import urllib.request

import pytest

from test_browser_ask import OUT, SERIES, TIME, _fmt, _lineage, _not_in_data, expected   # noqa: E402 -- same fixture


class _Index:
    meta = {"cache_dir": "", "sim_data_sha256": None}
    entries: dict = {}

    def search(self, q, limit=12):
        return []


@pytest.fixture
def explorer(tmp_path, monkeypatch):
    from viva_wholecell_explorer import ask, ask_routes, server
    (tmp_path / "lins").mkdir()
    _lineage(tmp_path / "lins", "lin")
    monkeypatch.setattr(server, "LINEAGE_ROOTS", [tmp_path / "lins"])
    monkeypatch.setattr(ask_routes, "REFS", ask.Refs(tmp_path / "refs.json"))
    monkeypatch.setattr(ask_routes, "_FOCUS", {})
    model = server.Model(tmp_path, index_dir=str(tmp_path / "idx"), index=_Index(),
                         catalog=lambda: {"processes": {}, "listener_fields": []}, regulation=lambda: None)
    srv = server.make_server(models=server.Models(model), port=0, runs=server.RunRegistry(models=server.Models(model)))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"

    def get(path, **qs):
        with urllib.request.urlopen(f"{base}{path}?{urllib.parse.urlencode(qs)}") as r:
            assert r.status == 200
            return json.load(r)

    def post(path, body):
        req = urllib.request.Request(f"{base}{path}", data=json.dumps(body).encode(),
                                     headers={"Content-Type": "application/json"}, method="POST")
        with urllib.request.urlopen(req) as r:
            return json.load(r)
    post.base = base                    # for tests that need the raw reply (test_browser_mcp)
    yield get, post
    srv.shutdown()


RUN = "recorded:lin:1"


def test_runs_lists_the_lineage_and_how_to_name_a_generation(explorer):
    get, _ = explorer
    r = get("/api/ask/runs")
    row = next(x for x in r["runs"] if x["lineage"] == "lin")
    assert row["run_name"] == "recorded:lin:<generation>" and row["generations"] == 1 and row["openable"]


def test_a_run_is_opened_by_name_and_summarized(explorer):
    get, _ = explorer
    s = get("/api/ask/summarize", run=RUN, field=OUT, t0=TIME[1], t1=TIME[4])
    assert s["values"]["first"] == expected(SERIES, TIME[1], TIME[4])["first"] and s["cite"]["run"] == RUN


def test_an_unknown_run_is_a_refusal_not_another_run(explorer):
    get, _ = explorer
    s = get("/api/ask/summarize", run="recorded:nope:1", field=OUT)
    assert "refused" in s and "values" not in s and "runs tool" in s["what_to_do"]


def test_a_bad_number_is_a_refusal(explorer):
    get, _ = explorer
    assert "number" in get("/api/ask/summarize", run=RUN, field=OUT, t0="soon")["refused"]


def test_signals_source_and_checks_answer(explorer):
    get, _ = explorer
    assert any(f["field_path"] == OUT for f in get("/api/ask/signals", run=RUN, query="dry mass")["fields"])
    assert get("/api/ask/source", run=RUN, field=OUT)["listener"] == "mass"
    c = get("/api/ask/checks", run=RUN)
    assert set(c) >= {"failed", "not_testable", "passed", "cite"}


def test_focus_round_trips_and_says_when_unset(explorer):
    get, post = explorer
    assert get("/api/ask/focus")["focus"] is None
    win = [TIME[0], TIME[3]]
    assert post("/api/ask/focus", {"run": RUN, "fields": [OUT, 7], "window_s": win, "generation": 1})["ok"]
    f = get("/api/ask/focus")["focus"]
    assert f["run"] == RUN and f["fields"] == [OUT] and f["window_s"] == win     # a non-string field is dropped


def test_focus_says_which_run_the_page_compares_with_and_which_it_draws(explorer):
    """The compared run is said only when there is one: not a run with itself, nor without an open run."""
    get, post = explorer
    assert post("/api/ask/focus", {"run": RUN, "compare_with": "other", "showing": "difference"})["ok"]
    f = get("/api/ask/focus")["focus"]
    assert (f["run"], f["compare_with"], f["showing"]) == (RUN, "other", "difference") and "name both" in f["compare_note"]
    assert post("/api/ask/focus", {"run": RUN, "compare_with": "other", "showing": "sideways"})["ok"]
    assert get("/api/ask/focus")["focus"]["showing"] is None
    for said in ({"run": RUN}, {"run": RUN, "compare_with": RUN, "showing": "run"}, {"compare_with": "other"}):
        assert post("/api/ask/focus", said)["ok"]
        f = get("/api/ask/focus")["focus"]
        assert f["compare_with"] is None and f["showing"] is None and "compare_note" not in f, said


def test_focus_carries_what_is_on_screen_capped_and_text_only(explorer):
    """The page says what it drew (visible text, and the items each highlight marks with its meaning) so the
    chat can explain the screen without guessing; only strings are kept, each capped."""
    from viva_wholecell_explorer import ask_routes
    get, post = explorer
    meaning, items = "made-up highlight meaning", ["CARD-A", "CARD-B"]
    screen = {"title": "PAGE-TITLE", "headings": ["PAGE-TITLE", 3],
              "marked": [{"look": "made-up look", "meaning": meaning, "items": items + [None]},
                         {"look": "no meaning", "items": ["CARD-C"]},             # no meaning: dropped
                         {"meaning": "nothing marked", "items": []}],             # nothing visible: dropped
              "text": "x" * (ask_routes.SCREEN_TEXT_MAX * 2)}
    assert post("/api/ask/focus", {"run": RUN, "page": "#", "screen": screen})["ok"]
    r = get("/api/ask/focus")
    sc = r["focus"]["screen"]
    assert sc["headings"] == ["PAGE-TITLE"] and len(sc["text"]) == ask_routes.SCREEN_TEXT_MAX
    assert sc["marked"] == [{"look": "made-up look", "meaning": meaning, "items": items}]
    assert "only from it" in r["focus"]["screen_note"]
    assert post("/api/ask/focus", {"run": RUN, "screen": "not a dict"})["ok"]
    assert get("/api/ask/focus")["focus"]["screen"] is None


def test_a_pasted_answer_is_checked_against_its_refs(explorer):
    get, post = explorer
    ref = get("/api/ask/summarize", run=RUN, field=OUT, t0=TIME[1], t1=TIME[4])["cite"]["ref"]
    assert get("/api/ask/ref", id=ref)["ref"]["run"] == RUN
    e = expected(SERIES, TIME[1], TIME[4])
    first, last = _fmt(e["first"]["value"]), _fmt(e["last"]["value"])
    good = post("/api/ask/check", {"text": f"Dry mass went from {first} to {last} fg {ref}."})
    assert good["ok"] and good["matched"] == 2
    wrong, invented = _fmt(_not_in_data(SERIES)), _fmt(_not_in_data(SERIES) * 2)
    bad = post("/api/ask/check", {"text": f"Dry mass went from {first} to {wrong} fg {ref}. It reached {invented} fg."})
    assert not bad["ok"] and bad["mismatches"] == 1 and bad["uncited"] == 1


def test_a_number_cited_from_the_data_checks_is_checked_against_them(explorer):
    get, post = explorer
    c = get("/api/ask/checks", run=RUN)
    counts = (len(c["failed"]), c["not_testable"], c["passed"])
    text = f"Data checks: {counts[0]} failed, {counts[1]} could not run and {counts[2]} passed {c['cite']['ref']}."
    out = post("/api/ask/check", {"text": text})
    assert out["ok"] and out["matched"] == 3, out
    wrong = post("/api/ask/check", {"text": f"Data checks: {sum(counts) + 1} passed {c['cite']['ref']}."})
    assert not wrong["ok"] and wrong["mismatches"] == 1


def test_a_number_read_off_the_page_is_cited_and_checked_against_what_it_showed(explorer):
    """focus cites the page it describes: a number copied from the screen checks against that screen,
    and one the screen did not show does not."""
    get, post = explorer
    shown = 4321                                             # a made-up count on a made-up card
    screen = {"title": "PAGE-TITLE", "headings": [], "marked": [],
              "text": f"CARD-A {shown:,} recorded in this run. Strain K-12."}
    assert post("/api/ask/focus", {"run": RUN, "page": "#", "screen": screen})["ok"]
    ref = get("/api/ask/focus")["focus"]["screen"]["cite"]["ref"]
    good = get("/api/ask/check_answer", text=f"CARD-A shows {shown:,} {ref}.")
    bad = get("/api/ask/check_answer", text=f"CARD-A shows {shown + 1:,} {ref}.")
    assert good["ok"] and good["matched"] == 1
    assert bad["mismatches"] == 1
    assert get("/api/ask/ref", id=ref)["ref"]["kind"] == "screen"

