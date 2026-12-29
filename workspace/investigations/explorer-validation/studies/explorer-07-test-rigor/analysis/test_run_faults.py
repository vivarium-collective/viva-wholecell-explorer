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


def test_a_fault_is_tried_with_what_reaches_its_function_and_no_less(tmp_path, monkeypatch):
    code = "K = 1\n\n\ndef f(x=2):\n    y = x + 1\n    return y\n\n\ndef g():\n    def h():\n        return 5\n    return h\n"
    (tmp_path / "src/v").mkdir(parents=True)
    (tmp_path / "src/v/m.py").write_text(code)
    monkeypatch.setattr(rf, "HERE", tmp_path)
    d = tmp_path / "results/v2ecoli"
    d.mkdir(parents=True)
    empty = {"lines": {}, "read": [], "unseen": []}
    units = {"loads": {**empty, "lines": {"v/m.py": [1, 4, 9]}}, "runs_f": {**empty, "lines": {"v/m.py": [1, 4, 5, 9]}},
             "runs_g": {**empty, "lines": {"v/m.py": [1, 4, 9, 10, 12]}}, "reads": {**empty, "read": ["v/m.py", "v/p.html"]},
             "starts_its_own": {**empty, "unseen": [["python"]]}, "elsewhere": empty}
    (d / "reach.json").write_text(json.dumps({"explorer_commit": rf.PLAN["explorer_commit"], "units": units}))
    at = lambda old, file="src/v/m.py": rf.reaching("v2ecoli", {"file": file, "old": old}, tmp_path)
    always = ["reads", "starts_its_own"]
    assert at("return y") == ["runs_f", *always]                              # one line of a function: whatever runs the function
    assert at("K = 1") == at("x=2") == ["loads", "runs_f", "runs_g", *always]   # run when the file is loaded
    assert at("return 5") == always and at("return h") == ["runs_g", *always]
    assert at("<b>", "src/v/p.html") == always
    assert rf.reaching("no-model", {"file": "src/v/m.py", "old": "K = 1"}, tmp_path) is None
