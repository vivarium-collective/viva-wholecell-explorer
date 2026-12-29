"""Which items of the coverage list are used by an end-to-end test, for each model: from what the recording runs noted.

    python make_feature_grid.py      reads results/<stage>/used.json and feature_tests.yaml, writes feature_grid.json

feature_tests.yaml is written by a person, and holds only what the code cannot tell:
  not_supported: {<model>: {<item>: <why this model has no such thing>}}
  tests: {<item>: {<model>: [<test>, ...]}}      for the items in words (README features and functions)
A test named there counts only if it ran and passed in that model's recording run.
"""
import fnmatch
import json
import re
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
STAGE = {"viva-mgen": "viva-mgen", "v2ecoli": "check-programs", "vEcoli": None}      # where each model is opened in a real
                                                                                         # browser; no test opens vEcoli in one


def used_by(stage: str | None) -> tuple[dict, dict]:
    if stage is None:
        return {}, {k: set() for k in ("pages", "page_functions", "requests", "options", "commands", "chat_tools")}
    kept = json.loads((HERE / "results" / stage / "used.json").read_text())
    seen = {k: set() for k in ("pages", "page_functions", "requests", "options", "commands")}
    for u in kept["used"]:
        cmd = u["command"]
        own = any(c.startswith("viva_wholecell_explorer") for c in cmd) and "pytest" not in cmd
        if "page" in u:
            kind, name = u["page"].split("=", 1)
            seen["pages" if kind == "address" else "page_functions"].add(name)
        elif "request" in u and (u["browser"] or own):
            seen["requests"].add(u["request"])
        if own:
            seen["options"] |= {c.split("=")[0] for c in cmd if c.startswith("--")}
            module = next(c for c in cmd if c.startswith("viva_wholecell_explorer"))
            seen["commands"].add(module.split(".")[-1] if "." in module else "server")
    seen["chat_tools"] = {r.rsplit("/", 1)[1] for r in seen["requests"] if r.startswith("/api/ask/")}
    return kept, seen


def main() -> None:
    items = yaml.safe_load((HERE.parents[2] / "coverage" / "coverage.yaml").read_text())
    said = yaml.safe_load((HERE / "feature_tests.yaml").read_text()) if (HERE / "feature_tests.yaml").is_file() else {}
    cells, commits = [], set()
    for model, stage in STAGE.items():
        kept, seen = used_by(stage)
        commits |= {kept["explorer_commit"]} if kept else set()
        passed = {re.sub(r"  \(.*$", "", x) for x in kept.get("passed", [])}     # a check's name, without what it measured
        no = (said.get("not_supported") or {}).get(model) or {}
        for kind, entries in items.items():
            for item in entries:
                if kind in seen:
                    tested = any(fnmatch.fnmatchcase(x, item) for x in seen[kind])
                else:
                    tests = ((said.get("tests") or {}).get(item) or {}).get(model) or []
                    tested = bool(tests) and set(tests) <= passed
                cells.append({"kind": kind, "item": item, "model": model, "supported": item not in no, "why_not": no.get(item), "tested": tested})
    if len(commits) != 1:
        raise SystemExit("the recordings are of different versions of the Explorer")
    (HERE / "feature_grid.json").write_text(json.dumps({"explorer_commit": commits.pop(), "cells": cells}, indent=1, ensure_ascii=False) + "\n")
    print(f"{sum(c['tested'] for c in cells if c['supported'])} of {sum(c['supported'] for c in cells)} supported cells have an end-to-end test")


if __name__ == "__main__":
    main()
