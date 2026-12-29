"""Which faults the runner gives to which job: python -m pytest test_run_faults.py"""
import json
from collections import Counter

import run_faults as rf

IDS = [f["id"] for f in rf.faults()]


def test_every_fault_goes_to_one_job_and_every_survivor_goes_on(tmp_path, monkeypatch):
    monkeypatch.setattr(rf, "HERE", tmp_path)
    monkeypatch.setattr(rf, "faults", lambda: [{"id": i} for i in IDS])
    share = lambda stage: Counter(f["id"] for k in range(24) for f in rf.to_do(stage, part=f"{k + 1}/24"))
    assert share("no-model") == Counter(IDS) and not share("viva-mgen")
    alive = [i for n, i in enumerate(IDS) if n % 3]
    for i in IDS:
        p = tmp_path / "results/no-model" / f"{i}.json"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps({"outcome": "survived" if i in alive else "caught"}))
    assert not share("no-model") and share("viva-mgen") == Counter(alive)
    p = tmp_path / "results/viva-mgen" / f"{alive[0]}.json"          # one already tried is not tried again
    p.parent.mkdir()
    p.write_text(json.dumps({"outcome": "survived"}))
    assert share("viva-mgen") == Counter(alive[1:]) and list(share("v2ecoli")) == [alive[0]]
    p.write_text(json.dumps({"outcome": "error"}))                    # one whose runner failed is
    assert share("viva-mgen") == Counter(alive)


def test_a_test_known_to_fail_by_chance_is_left_out_of_every_stage(tmp_path):
    a = type("A", (), {"python": "python", "v2ecoli": None})
    for stage in ("no-model", "viva-mgen", "v2ecoli"):
        cmd = rf.commands(stage, a, tmp_path / "junit.xml", False, None)[0][0]
        assert rf.PLAN["left_out_tests"] and all(f"--deselect={t}" in cmd for t in rf.PLAN["left_out_tests"])


def test_no_result_kept_rests_on_a_left_out_test():
    names = {f"{t.split('::')[0][:-3].replace('/', '.')}::{t.split('::')[1]}" for t in rf.PLAN["left_out_tests"]}
    for p in (rf.HERE / "results").glob("*/*.json"):
        r = json.loads(p.read_text())
        assert not (r.get("outcome") == "caught" and r.get("failed") and set(r["failed"]) <= names), p.name
