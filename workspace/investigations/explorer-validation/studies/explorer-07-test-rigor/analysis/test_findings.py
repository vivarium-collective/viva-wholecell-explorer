"""What grade.py says in words: python -m pytest test_findings.py"""
import json
from pathlib import Path

import yaml

import grade

HERE = Path(__file__).resolve().parent


def test_the_words_agree_with_the_files():
    got = grade.grade(HERE) | grade.grade_round_2(HERE / "round2")
    said = grade.findings(HERE, got)
    by = {f["id"]: f for f in said["findings"]}
    ids = lambda name: [f["id"] for f in json.loads((HERE / name).read_text())]
    result = lambda i: [json.loads(p.read_text())["outcome"] for p in (HERE / "results").glob(f"*/{i}.json")]
    planted = sum("caught" in result(i) for i in ids("seeded_faults.json"))
    assert f"noticed {planted} of {len(ids('seeded_faults.json'))} faults" in by["round-1-planted-faults"]["summary"]
    left = [i for i in ids("random_faults.json") if "caught" not in result(i)]
    assert f" {len(left)} were not noticed" in by["round-1-random-faults"]["summary"]
    read = yaml.safe_load((HERE / "survivors.yaml").read_text())
    n = {k: sum(bool(read[i].get(k)) for i in left) for k in ("reason", "user_would_see", "not_settled")}
    assert sum(n.values()) == len(left)
    assert (f"{n['reason']} change nothing a user could see, {n['user_would_see']} would show, and {n['not_settled']} are not settled"
            in by["round-1-random-faults"]["evidence"]["observed"])
    graded = {k for k, v in got.items() if v[0] in ("passed", "failed")}
    assert set(said["runs"][0]["outcomes"]) == graded


def test_nothing_is_said_before_the_planted_faults_are_done():
    assert grade.findings(HERE, {}) == {}
