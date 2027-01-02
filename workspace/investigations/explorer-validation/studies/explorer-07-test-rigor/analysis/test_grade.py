"""The grading script, on made-up results: python -m pytest test_grade.py"""
import json
from pathlib import Path

import pytest
import yaml

import grade

PLAN = yaml.safe_load((Path(__file__).parent / "plan.yaml").read_text())


@pytest.fixture
def made(tmp_path):
    """Two seeded faults (one critical) and ten random ones, all caught; every other measure perfect."""
    def put(name, x):
        p = tmp_path / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(x))
    plan = dict(PLAN, random_faults=dict(PLAN["random_faults"], modules=["stats"]))
    put("plan.yaml", plan)
    put("seeded_faults.json", [{"id": "S01", "class": "missing-as-zero"}, {"id": "S02", "class": "wrong-unit"}])
    put("random_faults.json", [{"id": f"R{k}", "class": "random"} for k in range(10)])
    base = {"explorer_commit": PLAN["explorer_commit"]}
    for s in PLAN["stages"]:
        for k in range(3):
            put(f"results/{s}/control-{k + 1}.json", {**base, "stage": s, "outcome": "survived", "skipped": [["t", "needs a model"]]})
    for i in ["S01", "S02", *(f"R{k}" for k in range(10))]:
        put(f"results/no-model/{i}.json", {**base, "outcome": "caught"})
    for s in ("no-model", "viva-mgen", "v2ecoli"):
        put(f"results/{s}/used.json", {**base, "lines": {"viva_wholecell_explorer/stats.py": {"run": [1, 2], "not_run": []}}})
    put("suspect_tests.json", {"tests": 5, "suspects": [{"test": "tests/a.py::t"}]})
    put("tests_read.yaml", {"tests/a.py::t": {"can_fail": True, "reason": "the loop is never empty"}})
    put("feature_grid.json", {**base, "cells": [{"item": "map", "model": "v2ecoli", "supported": True, "tested": True}]})

    def survive(i, stages=PLAN["stages"]):
        for s in stages:
            put(f"results/{s}/{i}.json", {**base, "outcome": "survived"})
    return tmp_path, put, survive, base


def verdicts(d):
    return {k: v[0] for k, v in grade.grade(d).items()}


def test_all_caught_passes(made):
    v = verdicts(made[0])
    assert v.pop("random-faults-caught-today") == "reported"
    assert len(v) == 7 and set(v.values()) == {"passed"}


@pytest.mark.parametrize("fault,limit", [("S01", "critical-faults-caught"), ("S02", "other-seeded-faults-caught"),
                                         ("R3", "random-faults-accounted-for")])
def test_one_survivor_fails_its_limit_only(made, fault, limit):
    made[2](fault)
    v = verdicts(made[0])
    assert v[limit] == "failed" and [k for k, x in v.items() if x == "failed"] == [limit]


def test_a_survivor_with_a_checked_reason_is_accounted_for_but_still_not_caught(made):
    d, put, survive, _ = made
    survive("R3")
    put("survivors.yaml", {"R3": {"changes_nothing_visible": True, "reason": "same value", "checked_by": "both compared"}})
    g = grade.grade(d)
    assert g["random-faults-accounted-for"][0] == "passed" and g["random-faults-caught-today"][1].startswith("9 of 10")
    put("survivors.yaml", {"R3": {"changes_nothing_visible": True, "reason": "same value"}})       # nobody checked it
    assert verdicts(d)["random-faults-accounted-for"] == "failed"
    survive("S02")                                                                                 # no excuse for a seeded one
    put("survivors.yaml", {"S02": {"changes_nothing_visible": True, "reason": "x", "checked_by": "y"}})
    assert verdicts(d)["other-seeded-faults-caught"] == "failed"


def test_missing_and_failed_runs_stay_pending(made):
    d, put, survive, base = made
    (d / "results/no-model/S01.json").unlink()
    put("results/no-model/S02.json", {**base, "outcome": "error"})
    survive("R1", ["no-model"])                                                                    # later stages not run yet
    v = verdicts(d)
    assert [v[k] for k in ("critical-faults-caught", "other-seeded-faults-caught", "random-faults-accounted-for")] == ["pending"] * 3
    assert "random-faults-caught-today" not in v


def test_nothing_counts_until_the_unchanged_code_has_passed(made):
    d, put, _, base = made
    put("results/v2ecoli/control-2.json", {**base, "stage": "v2ecoli", "outcome": "caught"})
    v = verdicts(d)
    assert v["critical-faults-caught"] == "pending" and "no-unexplained-skip" not in v


def test_the_other_limits_can_fail(made):
    d, put, _, base = made
    put("tests_read.yaml", {"tests/a.py::t": {"can_fail": False, "reason": "no assert"}})
    put("results/no-model/control-1.json", {**base, "stage": "no-model", "outcome": "survived", "skipped": [["t", ""]]})
    for s in ("no-model", "viva-mgen", "v2ecoli"):
        put(f"results/{s}/used.json", {**base, "lines": {"viva_wholecell_explorer/stats.py": {"run": [1], "not_run": [2]}}})
    put("feature_grid.json", {**base, "cells": [{"item": "map", "model": "v2ecoli", "supported": True, "tested": False}]})
    v = verdicts(d)
    assert [v[k] for k in ("no-test-that-cannot-fail", "no-unexplained-skip", "numerical-lines-run", "feature-grid-tested")] == ["failed"] * 4


def test_results_from_another_version_are_refused(made):
    d, put, _, _ = made
    put("results/no-model/S01.json", {"explorer_commit": "0" * 40, "outcome": "caught"})
    with pytest.raises(SystemExit):
        grade.grade(d)


def test_the_interval_is_wilsons():
    lo, hi = grade.wilson(9, 10)
    assert (round(lo, 4), round(hi, 4)) == (0.5958, 0.9821)          # Wilson score interval for 9 of 10, worked by hand


def test_a_study_on_hold_says_so_and_keeps_its_grades(tmp_path, monkeypatch):
    study = yaml.safe_load((Path(grade.__file__).parent.parent / "study.yaml").read_text())
    here = tmp_path / "analysis"
    here.mkdir()
    (here / "results").mkdir()
    (tmp_path / "study.yaml").write_text(yaml.safe_dump(study))
    monkeypatch.setattr(grade, "HERE", here)
    monkeypatch.setattr("sys.argv", ["grade.py"])
    grades = {"critical-faults-caught": ("failed", "1 of 2")}
    monkeypatch.setattr(grade, "grade", lambda d: dict(grades))
    monkeypatch.setattr(grade, "grade_round_2", lambda d: {})
    monkeypatch.setattr(grade, "findings", lambda d, got: {"result": "Round 1."})
    seen = {}
    for hold in ({"since": "2026-12-31", "reason": "Others first."}, None):
        (here / "plan.yaml").write_text(yaml.safe_dump({"stages": []} | ({"on_hold": hold} if hold else {})))
        grade.main()
        seen[bool(hold)] = yaml.safe_load((tmp_path / "study.yaml").read_text())
    assert seen[True]["parked"] is True and seen[True]["result"] == "On hold since 2026-12-31. Others first. Round 1."
    assert "parked" not in seen[False] and seen[False]["result"] == "Round 1."
    assert seen[True]["gate_status"] == seen[False]["gate_status"] == "failed" and seen[True]["confidence"] == "Refuted"
