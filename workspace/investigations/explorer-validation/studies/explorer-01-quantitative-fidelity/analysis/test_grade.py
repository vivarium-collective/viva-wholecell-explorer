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


@pytest.mark.parametrize("control", [{"found": 19}, {"found_but_not_altered": ["x"]}])
def test_nothing_is_graded_unless_the_control_was_found(made, control):
    made[2]("results/control.json", {"altered": 20, "found": 20, "found_but_not_altered": [], **control})
    made[0]["run_a"]["server"]["checks"][0]["wrong"] = 5
    assert set(made[1]().values()) == {"pending"}
