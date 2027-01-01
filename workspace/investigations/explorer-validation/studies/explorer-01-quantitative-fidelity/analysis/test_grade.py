"""The grading script, on made-up results: python -m pytest test_grade.py"""
import json

import pytest

import grade

MODELS = {"run_a": "v2ecoli", "run_b": "viva-mgen"}


def chart(points=100, **k):
    return {"page": "p", "address": "id=x", "title": "count", "points": points, "not_recorded": 0, "drawn": points, "in_reply": True, "multiple_of_reply": True, "off": 0.05, **k}


def value(right=True, **k):
    return {"page": "p", "kind": "count", "right": right, "unit": "fg", "basis": "free", **k}


@pytest.fixture
def made(tmp_path):
    """Two models, everything right and complete."""
    (tmp_path / "results").mkdir()

    def put(name, x):
        (tmp_path / name).write_text(json.dumps(x))
    put("plan.yaml", {"recordings": {r: {"model": m} for r, m in MODELS.items()}, "control": {"altered_values": 20},
                      "page": {"values": {"at_least_per_page_and_kind": 10, "at_least_per_model": 300}, "charts": {"at_least_per_model": 50}}})
    put("results/control.json", {"altered": 20, "found": 20, "found_but_not_altered": []})
    put("results/steps.json", {r: {"steps": 100, "lineage": [80, 70]} for r in MODELS})
    data = {}
    for r, m in MODELS.items():
        data[r] = {"server": {"run": r, "model": m, "checks": [{"limit": k, "quantity": "q", "compared": 10, "wrong": 0} for k in (*grade.SERVER, "every-step-drawn")]},
                   "pages": {"run": r, "model": m, "part": "all", "stopped": None, "values": [value() for _ in range(300)], "charts": [chart(address=f"id={k}") for k in range(50)], "small": []},
                   "units": {"run": r, "model": m, "columns": [{"column": "listeners__mass__dry", "stated": True}]}}

    def save():
        for r in MODELS:
            for k, d in data[r].items():
                put(f"results/{k}_{r}.json", d)
        return {k: v[0] for k, v in grade.grade(tmp_path).items()}
    return data, save, put, tmp_path


def failed(v):
    return [k for k, x in v.items() if x == "failed"]


def test_everything_right_passes(made):
    v = made[1]()
    assert len(v) == 6 and set(v.values()) == {"passed"}


@pytest.mark.parametrize("k,limit", list(enumerate((*grade.SERVER, "every-step-drawn"))))
def test_one_wrong_value_fails_its_limit_only(made, k, limit):
    made[0]["run_a"]["server"]["checks"][k]["wrong"] = 1
    assert failed(made[1]()) == [limit]


def test_one_wrong_number_on_a_page(made):
    made[0]["run_b"]["pages"]["values"][7]["right"] = False
    assert failed(made[1]()) == ["page-matches-server"]


@pytest.mark.parametrize("how", [{"drawn": 99}, {"points": 99, "drawn": 99}, {"in_reply": False, "multiple_of_reply": False}, {"off": 3.0}, {"points": 60, "drawn": 60}])
def test_a_chart_that_does_not_draw_every_step(made, how):
    made[0]["run_a"]["pages"]["charts"][3].update(how)
    assert failed(made[1]()) == ["every-step-drawn"]


def test_a_small_chart_of_averages(made):
    made[0]["run_a"]["pages"]["small"].append({"says": "mRNA count over the run"})
    assert failed(made[1]()) == ["every-step-drawn"]


def test_averages_beside_every_step_a_starting_point_and_blanks_are_fine(made):
    made[0]["run_a"]["pages"]["charts"] += [chart(60, address="id=3"), chart(101, address="id=new"), chart(100, drawn=98, not_recorded=2, address="id=gaps"),
                                          chart(150, page="across generations", address="id=line"), chart(80, page="one generation", address="id=gen")]
    assert failed(made[1]()) == []


@pytest.mark.parametrize("empty,want", [(1, []), (0, ["every-step-drawn"])])
def test_a_first_step_is_missing_only_if_the_model_recorded_none(made, empty, want):
    data, save, put, _ = made
    put("results/steps.json", {r: {"steps": 100, "no_list": {"of a list": {"first_steps": empty, "in_all": empty}}} for r in MODELS})
    data["run_a"]["pages"]["charts"].append(chart(99, title="of a list", first=1, address="id=list"))
    assert failed(save()) == want


def test_a_missing_unit_or_basis(made):
    made[0]["run_b"]["units"]["columns"][0]["stated"] = False
    assert failed(made[1]()) == ["units-and-basis-stated"]
    made[0]["run_b"]["units"]["columns"][0]["stated"] = True
    made[0]["run_a"]["pages"]["values"] += [value(kind="protein in all its forms, final", basis=None) for _ in range(10)]
    assert failed(made[1]()) == ["units-and-basis-stated"]


def test_a_model_without_results_keeps_every_limit_open(made):
    data, save, _, d = made
    save()
    for p in (d / "results").glob("*_run_b.json"):
        p.unlink()
    assert set(x[0] for x in grade.grade(d).values()) == {"pending"}


@pytest.mark.parametrize("change", ["few", "stopped", "unread"])
def test_pages_not_covered_stay_open(made, change):
    data, save, put, _ = made
    if change == "few":
        data["run_a"]["pages"]["values"].append(value(kind="rare"))
    elif change == "stopped":
        data["run_a"]["pages"]["stopped"] = "timeout"
    else:
        put("pages_not_read.yaml", [{"page": "Chat"}])
    v = save()
    assert v.pop("page-matches-server") == "pending" and set(v.values()) == {"passed"}


@pytest.mark.parametrize("there,want", [(3, "passed"), (4, "pending")])
def test_a_short_list_read_in_full_is_enough(made, there, want):
    p = made[0]["run_a"]["pages"]
    p["values"] += [value(kind="rare") for _ in range(3)]
    p["there"] = [{"page": "p", "kind": "rare", "values": there}]
    assert made[1]()["page-matches-server"] == want


def test_a_page_left_to_another_study_does_not_hold_the_limit_open(made):
    made[2]("pages_not_read.yaml", [{"page": "Chat", "left_to": "explorer-03"}])
    assert made[1]()["page-matches-server"] == "passed"


def test_rounding_that_is_not_stated_is_wrong_and_becomes_a_finding(made):
    made[0]["run_a"]["pages"]["values"][3].update(right=False, why="shown to three digits without saying so")
    assert failed(made[1]()) == ["page-matches-server"]
    assert "rounding-not-stated" in [f["id"] for f in grade.findings(made[3], grade.grade(made[3]))["findings"]]


def test_recorded_amounts_without_a_page_become_a_finding(made):
    result = {"run": "m", "model": "viva-mgen", "parts": ["all"], "recorded_and_changing_but_not_shown": ["A[c]", "B[c]"],
              "checks": [{"limit": "counts-match-raw", "quantity": "amounts, every minute", "compared": 5, "wrong": 0, "blank": 0}]}
    made[1]()
    made[2]("results/extra.json", result)
    said = [f["summary"] for f in grade.findings(made[3], grade.grade(made[3]))["findings"]]
    assert "viva-mgen: 2 recorded amounts that change over the run have no page." in said


@pytest.mark.parametrize("control", [{"found": 19}, {"found_but_not_altered": ["x"]}])
def test_nothing_is_graded_unless_the_control_was_found(made, control):
    made[2]("results/control.json", {"altered": 20, "found": 20, "found_but_not_altered": [], **control})
    made[0]["run_a"]["server"]["checks"][0]["wrong"] = 5
    assert set(made[1]().values()) == {"pending"}


def small(points=100, off=0.05, n=1, says="count over the run"):
    return {"page": "p", "address": "id=x", "points": points, "says": says, "near": "", "text": "", "lines": [{"drawn": points, "points": points, "not_recorded": 0, "off": off}] * n}


def test_a_small_chart_of_every_step_is_right(made):
    made[0]["run_a"]["pages"]["small"] = [small(), small(101, n=2)]
    assert made[1]()["every-step-drawn"] == "passed"
    assert grade.charts(made[3], grade.results(made[3])["pages"])["v2ecoli"]["small"] == 2


@pytest.mark.parametrize("c", [small(48), small(off=None), small(off=3.0), {**small(), "lines": []}])
def test_a_small_chart_that_averages_or_draws_something_else_fails(made, c):
    made[0]["run_a"]["pages"]["small"] = [c]
    assert failed(made[1]()) == ["every-step-drawn"]


def test_a_later_round_gives_the_grade_and_the_first_stays_visible(made):
    made[0]["run_a"]["server"]["checks"][0]["wrong"] = 5
    made[1]()
    first = grade.grade(made[3])
    made[0]["run_a"]["server"]["checks"][0]["wrong"] = 0
    made[1]()
    got, found = grade.together([(1, made[3], "aaa", first), (2, made[3], "bbb", grade.grade(made[3]))])
    assert got["counts-match-raw"][0] == "passed"
    assert "Round 2, version bbb: 0 of 20" in got["counts-match-raw"][1] and "Round 1, version aaa: failed, 5 of 20" in got["counts-match-raw"][1]
    assert "Round 1, on version aaa, failed 1 of 6 limits" in found["claim"] and len({f["id"] for f in found["findings"]}) == len(found["findings"])
