"""Write survivors_so_far.md: the faults that every stage run so far let through. Run again whenever results are added."""
import json
from pathlib import Path

import run_faults as rf

HERE = Path(__file__).resolve().parent


def main() -> None:
    done = [s for s in rf.STAGES if (HERE / "results" / s).is_dir()]
    alive = [f for f in rf.faults() if {rf.outcome(s, f["id"]) for s in done} <= {"survived", None}]
    planted, rand = [f for f in alive if f["id"][0] == "S"], [f for f in alive if f["id"][0] == "R"]
    out = ["# Faults that got past every stage they were tried in", "", *(f"- {s}: {sum(rf.outcome(s, f['id']) is not None for f in planted)} of these planted faults tried, {sum(rf.outcome(s, f['id']) is not None for f in rand)} of the random ones" for s in done), "", f"Written by list_survivors.py. {len(planted)} planted, {len(rand)} random.",
           "", "| Fault | Kind | Models | What a user would see | Where |", "|---|---|---|---|---|"]
    out += [f"| {f['id']} | {f['class']} | {', '.join(f['models'])} | {f['what_changes']} | {f['where']} |".replace("\n", " ") for f in planted]
    out += ["", "| Fault | File and line | Change |", "|---|---|---|"]
    out += [f"| {f['id']} | {Path(f['file']).name}:{f['line']} | `{f['what']}` |" for f in rand]
    (HERE / "survivors_so_far.md").write_text("\n".join(out) + "\n")
    print(len(planted), "planted,", len(rand), "random")


if __name__ == "__main__":
    main()
