"""How round 2 is drawn, run and graded: python -m pytest test_round_2.py"""
import json
from pathlib import Path

import yaml

import grade

HERE = Path(__file__).resolve().parent
PLAN = yaml.safe_load((HERE / "round2/plan.yaml").read_text())
FAULTS = json.loads((HERE / "round2/random_faults.json").read_text())
NAME = "round-2-gain-from-added-tests"


def made_up(tmp_path, before, gain, n=1000, wrong=None):
    here = tmp_path / "round2"
    here.mkdir(parents=True)
    (here / "plan.yaml").write_text(yaml.safe_dump(PLAN, sort_keys=False))
    (here / "random_faults.json").write_text(json.dumps([{"id": f"T{k}", "file": "a.py", "line": k} for k in range(n)]))
    (tmp_path / "random_faults.json").write_text(json.dumps([{"file": "a.py", "line": n - 1}]))

    def put(stage, i, outcome):
        p = here / "results" / stage / f"{i}.json"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps({"explorer_commit": PLAN["explorer_commit"], "outcome": outcome}))
    for s in PLAN["stages"]:
        for k in range(3):
            put(s, f"control-{k + 1}", "survived")
    for k in range(n):
        put("without-144", f"T{k}", "caught" if k < before else "survived")
        if k >= before:
            put("only-144", f"T{k}", wrong if wrong and k == n - 1 else "caught" if k < before + gain else "survived")
    return grade.grade_round_2(here)


def test_the_limit_needs_29_more_of_1000(tmp_path):
    assert made_up(tmp_path / "a", 500, 28)[NAME][0] == "failed"
    got = made_up(tmp_path / "b", 500, 29)
    assert got[NAME][0] == "passed" and got[NAME][1].startswith("29 of 1000 (2.9%")
    assert got["round-2-noticed-without-144"][1].startswith("500 of 1000") and got["round-2-noticed-with-144"][1].startswith("529 of 1000")
    assert got["round-2-gain-away-from-round-1-lines"][1].startswith("29 of 999")


def test_an_error_or_a_missing_result_leaves_it_pending(tmp_path):
    assert made_up(tmp_path, 500, 100, wrong="error") == {NAME: ("pending", None)}


def test_the_faults_are_new_and_as_planned():
    old = {(f["file"], f["start"]) for f in json.loads((HERE / "random_faults.json").read_text())}
    assert len(FAULTS) == len({f["id"] for f in FAULTS}) == PLAN["random_faults"]["number"]
    assert not old & {(f["file"], f["start"]) for f in FAULTS}
