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
