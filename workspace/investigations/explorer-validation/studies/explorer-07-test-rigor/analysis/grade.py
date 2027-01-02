"""Grade study 7 from what was measured, and write the verdicts into study.yaml. Run again whenever results are added.

    python grade.py [--dry]

A limit whose results are not all there stays pending. Nothing here is typed in by hand: the two files a person writes
(survivors.yaml, tests_read.yaml) hold reasons, and each must name what it is about.
"""
import argparse
import json
import math
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent


def load(here: Path, name: str, empty=None):
    p = here / name
    if not p.is_file():
        return empty
    return json.loads(p.read_text()) if name.endswith(".json") else yaml.safe_load(p.read_text()) or empty


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    p, d = k / n, 1 + z * z / n
    m, h = p + z * z / (2 * n), z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (m - h) / d, (m + h) / d


def grade(here: Path) -> dict:
    """{limit: (result, what was measured)}, the result being passed, failed or pending."""
    plan = load(here, "plan.yaml")
    commit, stages = plan["explorer_commit"], list(plan["stages"])

    def result(stage, name):
        r = load(here, f"results/{stage}/{name}.json")
        if r and r["explorer_commit"] != commit:
            raise SystemExit(f"{stage}/{name} was measured on another version of the Explorer")
        return r

    def fate(f) -> str:
        """caught, survived, or pending"""
        for s in stages:
            r = result(s, f["id"])
            if r is None or r["outcome"] == "error":
                return "pending"
            if r["outcome"] == "caught":
                return "caught"
        return "survived"

    controls = [result(s, f"control-{k + 1}") for s in stages for k in range(plan["control_repeats"])]
    ready = all(c and c["outcome"] == "survived" for c in controls)
    out = {}

    def judge(name, wrong: list, pending: int, of: int, what: str):
        text = f"{of - len(wrong) - pending} of {of} {what}"
        if wrong:
            text += "; not: " + ", ".join(map(str, wrong[:40])) + (f" and {len(wrong) - 40} more" if len(wrong) > 40 else "")
        out[name] = ("failed" if wrong else "pending" if pending or not of else "passed", text + (f"; {pending} still to run" if pending else ""))

    seeded, rand = load(here, "seeded_faults.json", []), load(here, "random_faults.json", [])
    fates = {f["id"]: fate(f) if ready else "pending" for f in seeded + rand}
    for name, group in (("critical-faults-caught", [f for f in seeded if f["class"] in plan["critical_classes"]]),
                        ("other-seeded-faults-caught", [f for f in seeded if f["class"] not in plan["critical_classes"]])):
        judge(name, [f["id"] for f in group if fates[f["id"]] == "survived"], sum(fates[f["id"]] == "pending" for f in group), len(group), "caught")
    reasons = load(here, "survivors.yaml", {})
    explained = {k for k, v in reasons.items() if v.get("changes_nothing_visible") is True and v.get("reason") and v.get("checked_by")}
    alive = [f["id"] for f in rand if fates[f["id"]] == "survived"]
    waiting = sum(fates[f["id"]] == "pending" for f in rand)
    judge("random-faults-accounted-for", [i for i in alive if i not in explained], waiting, len(rand),
          "caught, or shown to change nothing a user could see")
    n, k = len(rand) - waiting, sum(fates[f["id"]] == "caught" for f in rand)
    if n and not waiting:
        lo, hi = wilson(k, n)
        out["random-faults-caught-today"] = ("reported", f"{k} of {n} ({k / n:.0%}; 95% interval {lo:.0%} to {hi:.0%})")

    suspects, read = load(here, "suspect_tests.json"), load(here, "tests_read.yaml", {})
    if suspects:
        s = [x["test"] for x in suspects["suspects"]]
        unread = [t for t in s if not (read.get(t) or {}).get("reason")]
        bad = [t for t in s if t not in unread and read[t].get("can_fail") is not True]
        judge("no-test-that-cannot-fail", bad, len(unread), suspects["tests"], "tests can fail")
    if ready:
        skips = {(c["stage"], n) for c in controls for n, _ in c.get("skipped", [])}
        silent = {(c["stage"], n) for c in controls for n, why in c.get("skipped", []) if not why or why == "unconditional skip"}
        judge("no-unexplained-skip", sorted(f"{n} ({s})" for s, n in silent), 0, len(skips), "skipped tests say why")
        if not skips:
            out["no-unexplained-skip"] = ("passed", "no test was skipped")

    runs = [r for r in (load(here, f"results/{s}/used.json") for s in stages if s != "check-programs")]
    if all(runs) and all(r["explorer_commit"] == commit for r in runs):
        why, missing, total = load(here, "lines_not_run.yaml", {}), [], 0
        for m in plan["random_faults"]["modules"]:
            f = f"src/viva_wholecell_explorer/{m}.py".split("src/")[-1]
            ran = set().union(*(r["lines"].get(f, {}).get("run", []) for r in runs))
            every = ran.union(*(r["lines"].get(f, {}).get("not_run", []) for r in runs))
            total += len(every)
            missing += [f"{m}.py:{x}" for x in sorted(every - ran) if not (why.get(f"{m}.py") or {}).get(x)]
        judge("numerical-lines-run", missing, 0, total, "lines run by a test, or listed with a reason")
    grid = load(here, "feature_grid.json")
    if grid and grid["explorer_commit"] == commit:
        cells = [(c["item"], c["model"], c["tested"]) for c in grid["cells"] if c["supported"]]
        judge("feature-grid-tested", [f"{i} ({m})" for i, m, t in cells if not t], 0, len(cells), "supported items have an end-to-end test")
    return out


def grade_round_2(here: Path) -> dict:
    """What the tests added in #144 notice, of new random faults, that the others do not."""
    plan, faults = load(here, "plan.yaml"), load(here, "random_faults.json", [])
    name, (first, second) = "round-2-gain-from-added-tests", plan["stages"]

    def outcome(stage, i):
        r = load(here, f"results/{stage}/{i}.json")
        if r and r["explorer_commit"] != plan["explorer_commit"]:
            raise SystemExit(f"round 2, {stage}/{i} was measured on another version of the Explorer")
        return r["outcome"] if r else None

    if any(outcome(s, f"control-{k + 1}") != "survived" for s in plan["stages"] for k in range(plan["control_repeats"])):
        return {name: ("pending", None)}
    a = {f["id"]: outcome(first, f["id"]) for f in faults}
    b = {i: outcome(second, i) for i, x in a.items() if x == "survived"}
    if not faults or not {*a.values(), *b.values()} <= {"caught", "survived"}:
        return {name: ("pending", None)}
    n, before, gain = len(faults), [i for i, x in a.items() if x == "caught"], [i for i, x in b.items() if x == "caught"]

    def share(k, of=n):
        lo, hi = wilson(k, of)
        return f"{k} of {of} ({k / of:.1%}; 95% interval {lo:.1%} to {hi:.1%})"

    at = {(f["file"], f["line"]) for f in load(here.parent, "random_faults.json", [])}
    far = [f["id"] for f in faults if (f["file"], f["line"]) not in at]
    return {name: ("passed" if wilson(len(gain), n)[0] > plan["limit"]["gain_above"] else "failed", share(len(gain)) + " noticed only with the tests of #144"),
            "round-2-noticed-without-144": ("reported", share(len(before))),
            "round-2-noticed-with-144": ("reported", share(len(before) + len(gain))),
            "round-2-gain-away-from-round-1-lines": ("reported", share(len(set(gain) & set(far)), len(far)))}


def findings(here: Path, got: dict) -> dict:
    """What the study shows so far, in words, every number from the results: its claim, its result and its findings."""
    plan, seeded, rand = load(here, "plan.yaml"), load(here, "seeded_faults.json", []), load(here, "random_faults.json", [])
    stages = list(plan["stages"])

    def caught_at(f):
        for s in stages:
            if (load(here, f"results/{s}/{f['id']}.json") or {}).get("outcome") == "caught":
                return s
        return None

    out, where = [], {f["id"]: caught_at(f) for f in seeded + rand}

    def add(id_, test, summary, observed):
        out.append({"id": id_, "kind": "computational", "tier": "observation", "status": "confirmed", "summary": summary, "statement": summary,
                    "evidence": {"from_test": test, "from_tests": [test], "observed": observed}})

    limits = ("critical-faults-caught", "other-seeded-faults-caught")
    if any(got.get(t, ("pending",))[0] == "pending" for t in limits):
        return {}
    k = sum(where[f["id"]] is not None for f in seeded)
    serious = [f for f in seeded if f["class"] in plan["critical_classes"]]
    ks = sum(where[f["id"]] is not None for f in serious)
    kinds = {}
    for f in seeded:
        kinds.setdefault(f["class"], []).append(where[f["id"]] is not None)
    add("round-1-planted-faults", limits[0], f"Round 1: the Explorer's tests noticed {k} of {len(seeded)} faults planted in its code, and {ks} of the "
        f"{len(serious)} of the most serious kinds. All were expected to be noticed, so {'both limits' if all(got[t][0] == 'failed' for t in limits) else 'at least one limit'} failed.",
        "Noticed, by kind of fault: " + ", ".join(f"{c.replace('-', ' ')} {sum(v)} of {len(v)}" for c, v in kinds.items()) + ".")
    tried = [f for f in rand if where[f["id"]] or (load(here, f"results/v2ecoli/{f['id']}.json") or {}).get("outcome") == "survived"]
    if len(tried) == len(rand):
        by = {s: sum(where[f["id"]] == s for f in rand) for s in stages}
        left = [f["id"] for f in rand if where[f["id"]] is None]
        github, unread = by["no-model"] + by["viva-mgen"], load(here, "survivors.yaml", {})
        nothing = sum((unread.get(i) or {}).get("changes_nothing_visible") is True for i in left)
        shows = sum(bool((unread.get(i) or {}).get("user_would_see")) for i in left)
        waiting = sum(not (load(here, f"results/{stages[-1]}/{i}.json") or {}).get("outcome") for i in left)
        add("round-1-random-faults", "random-faults-accounted-for", f"Round 1: of {len(rand)} random code changes, the tests on GitHub noticed {github} and the "
            f"v2ecoli tests {by['v2ecoli']} more" + (f"; the browser checks noticed {by['check-programs']} more" if by["check-programs"] else "") + f". {len(left)} were not noticed"
            + (f", and the browser checks have not been tried on {'them' if waiting == len(left) else f'{waiting} of them'}, so this limit is still open." if waiting else "."),
            f"Of the {len(left)}, judged by reading the code: {nothing} change nothing a user could see, {shows} would show, and {len(left) - nothing - shows} are not settled.")
    t = "no-unexplained-skip"
    if got.get(t, ("",))[0] in ("passed", "failed"):
        add("round-1-skipped-tests", t, f"Round 1: every skipped test says why it is skipped." if got[t][0] == "passed" else f"Round 1: {got[t][1]}.", got[t][1] + ".")
    t = "round-2-gain-from-added-tests"
    if got.get(t, ("pending",))[0] != "pending":
        add("round-2-gain", t, f"Round 2: of new random faults, {got[t][1]}. This limit {got[t][0]}.",
            f"Noticed without those tests: {got['round-2-noticed-without-144'][1]}. With them: {got['round-2-noticed-with-144'][1]}.")
    claim = (f"Not yet: the Explorer's own tests noticed {k} of {len(seeded)} faults planted in its code." if k < len(seeded) else
             f"The Explorer's own tests noticed all {k} faults planted in its code.")
    still = [x for x, v in got.items() if v[0] == "pending"]
    return {"claim": claim, "result": " ".join(f["summary"] for f in out) + (f" The study is not finished: {len(still)} limits are still open." if still else ""),
            "findings": out,
            # the workbench shows the grades of one run only, so all the rounds are under one name
            "runs": [{"name": "fault-trials", "canonical": True, "status": "running" if still else "completed", "kind": "software test, no simulation",
                      "emitter": {"kind": "json", "store": "analysis/results and analysis/round2/results, one file a fault"},
                      "outcomes": {x: {"result": "PASS" if v[0] == "passed" else "FAIL", "detail": v[1], "measured_value": v[1], "evaluated_by": "analysis/grade.py"}
                                   for x, v in got.items() if v[0] in ("passed", "failed")}}]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dry", action="store_true", help="print the grades; write nothing")
    dry, got, path = ap.parse_args().dry, grade(HERE) | grade_round_2(HERE / "round2"), HERE.parent / "study.yaml"
    study = yaml.safe_load(path.read_text())
    for t in study["behavior_tests"]:
        t["result"], measured = got.get(t["name"], ("pending", None))
        t.pop("measured", None)
        if measured and t["result"] != "pending":
            t["measured"] = measured
        print(f"{t['name']}: {t['result']}{f' ({measured})' if measured else ''}")
    for r in study["readouts"]:
        k = r["name"].replace("_", "-")
        r.pop("measured", None)
        if got.get(k, ("",))[0] == "reported":
            r["measured"] = got[k][1]
            print(f"{k}: {got[k][1]}")
    study |= findings(HERE, {t["name"]: ("pending", None) for t in study["behavior_tests"]} | got)
    results = {t["result"] for t in study["behavior_tests"]}
    started = (HERE / "results").is_dir()
    done = "pending" not in results
    study["status"] = "complete" if done else "running" if started else "planned"
    study["phase"] = "Decide" if done else "Evaluate" if started else "Design"
    study["evaluation_status"] = "evaluated" if done else "in_progress" if started else "not_evaluated"
    study["execution_status"] = "completed" if done else "running" if started else "planned"
    study["gate_status"] = "failed" if "failed" in results else "passed" if done else "pending"
    study["confidence"] = "Refuted" if "failed" in results else "Investigating" if started else "Planned"     # one failed limit is enough
    if done:
        study["verdict"] = "refuted" if "failed" in results else "supported"
        study["confidence"] = "Refuted" if "failed" in results else "Accepted"
    hold = load(HERE, "plan.yaml").get("on_hold")
    study.pop("parked", None)
    if hold and not done:                           # the workbench's word for it; a failed limit still shows as refuted
        study["parked"] = True                      # execution_status stays "running": the workbench reads any word it does not know as completed
        study["result"] = f"On hold since {hold['since']}. {hold['reason']} " + study.get("result", "")
    if not dry:
        class Dumper(yaml.SafeDumper):
            pass
        Dumper.add_representer(str, lambda d, s: d.represent_scalar("tag:yaml.org,2002:str", s, style="|" if "\n" in s else None))
        path.write_text(yaml.dump(study, Dumper=Dumper, sort_keys=False, allow_unicode=True, width=110))


if __name__ == "__main__":
    main()
