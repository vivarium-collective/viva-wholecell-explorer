"""Grade study 1 from what was measured, and write the verdicts into study.yaml. Run again whenever results are added.

    python grade.py [--dry]

One wrong value fails its limit. A limit with nothing wrong whose results are not all there stays pending. Nothing is typed in
by hand: causes.yaml and pages_not_read.yaml hold reasons in words, and every number comes from results/.

Round 1 is this folder, round 2 is round2/ with its own plan and results. The latest complete round gives the grades; every round stays
in study.yaml with the version it tested.
"""
import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
SERVER = ("counts-match-raw", "continuous-values-match-raw", "changes-shown-as-recorded")
ALL_READ = ("whole cell", "compartments")          # pages on which every number of the kind is read, however few there are


def load(here: Path, name: str, empty=None):
    p = here / name
    if not p.is_file():
        return empty
    return json.loads(p.read_text()) if name.endswith(".json") else yaml.safe_load(p.read_text()) or empty


def results(here: Path) -> dict:
    """{"server": [...], "pages": [...], "units": [...]}, each a list of result files."""
    out = {"server": [], "pages": [], "units": []}
    for p in sorted((here / "results").glob("*.json")):
        d = json.loads(p.read_text())
        kind = "server" if "checks" in d else "units" if "columns" in d else "pages" if "charts" in d else None
        if kind:
            out[kind].append(d)
    return out


def plan_of(here: Path) -> dict:
    """A round's plan: a later round's holds only what it changes."""
    mine = load(here, "plan.yaml")
    return mine if "recordings" in mine else load(here.parent, "plan.yaml") | mine


def steps_of(chart: dict, run: dict) -> set:
    """The numbers of points that mean every step: the recorded steps, or those and the starting state. A chart of a list the model has
    not written at its first steps starts at the first step that has one."""
    none = run.get("no_list", {}).get(chart["title"])
    if none and none["first_steps"] == none["in_all"] and chart["first"] == none["first_steps"] and chart["points"] == run["steps"] - none["in_all"]:
        return {chart["points"]}
    n = [run["steps"]]
    if "generation" in chart["page"]:
        n = [*run.get("lineage", []), sum(run.get("lineage", []))]
    return {x for k in n for x in (k, k + 1)}


def charts(here: Path, pages: list) -> dict:
    """Every chart read, by model: how many draw every step, only averages, or something wrong."""
    steps, out = load(here, "results/steps.json", {}), defaultdict(lambda: {"right": 0, "small": 0, "averages": Counter(), "wrong": []})
    for d in pages:
        whole = defaultdict(list)
        for c in d["charts"]:
            whole[c["page"], c["address"], c["title"]].append(c)
        o = out[d["model"]]
        for (page, address, title), lines in whole.items():
            bad = [c for c in lines if c["drawn"] != c["points"] - c["not_recorded"] or not (c["in_reply"] or c["multiple_of_reply"]) or (c["off"] or 0) > 0.11]
            every = [c for c in lines if c["points"] in steps_of(c, steps[d["run"]])]
            if bad:
                o["wrong"].append(f"{d['run']} {address}: {title}")
            elif every:                             # a line of averages may come with the line of every step, never instead of it
                o["right"] += 1
            else:
                o["averages"][title.split(":")[0] if ":" in title else title] += 1
        for c in d["small"]:
            name = "small chart: " + c["says"].split(" over ")[0]
            whole = [{"title": "", "first": None, "page": c["page"], **x} for x in c.get("lines", [])]           # round 1's reader kept no lines
            if not whole or any(x["points"] not in steps_of(x, steps[d["run"]]) for x in whole):
                o["averages"][name] += 1
            elif any(x["off"] is None or x["off"] > 0.11 for x in whole):
                o["wrong"].append(f"{d['run']} {c['address']}: {name}")
            else:
                o["right"] += 1
                o["small"] += 1
    return dict(out)


def grade(here: Path) -> dict:
    """{limit: (result, what was measured)}, the result being passed, failed or pending."""
    plan, got = plan_of(here), results(here)
    models = sorted({r["model"] for r in plan["recordings"].values()})
    control = load(here, "results/control.json")
    ready = bool(control) and control["found"] == control["altered"] == plan["control"]["altered_values"] and not control["found_but_not_altered"]
    out = {}

    def judge(name, wrong: int, of: int, what: str, still: list, more=""):
        if not ready:
            out[name] = ("pending", "the comparison has not yet found the values altered on purpose")
            return
        text = f"{wrong:,} of {of:,} {what}" + (f" ({more})" if more else "") + (f"; still to do: {', '.join(still)}" if still else "")
        out[name] = ("failed" if wrong else "pending" if still or not of else "passed", text)

    checks = [(d["run"], d["model"], c) for d in got["server"] for c in d["checks"]]
    for name in SERVER:
        mine = [(r, m, c) for r, m, c in checks if c["limit"] == name]
        off = Counter()
        for _, _, c in mine:
            off[c["quantity"]] += c["wrong"]
        still = [f"{m} against its own output" for m in models if m not in {x[1] for x in mine}]
        still += [f"{c['quantity']} not answered" for _, _, c in mine if c.get("not_answered")]
        judge(name, sum(off.values()), sum(c["compared"] for _, _, c in mine), "values differ", still, ", ".join(f"{q} {k:,}" for q, k in off.items() if k))

    values = [(d["model"], v) for d in got["pages"] for v in d["values"]]
    n, kinds, still = Counter(m for m, _ in values), Counter((m, v["page"], v["kind"]) for m, v in values), []
    want = plan["page"]
    still += [f"{want['values']['at_least_per_model'] - n[m]} more values of {m}" for m in models if n[m] < want["values"]["at_least_per_model"]]
    there = {(d["model"], x["page"], x["kind"]): x["values"] for d in got["pages"] for x in d.get("there", [])}      # a list with fewer than ten values is read in full
    few = [f"{page}, {kind} ({m}): {k}" for (m, page, kind), k in sorted(kinds.items())
           if k < min(want["values"]["at_least_per_page_and_kind"], there.get((m, page, kind), 10 ** 9)) and page not in ALL_READ]
    still += [f"fewer than {want['values']['at_least_per_page_and_kind']} values of {len(few)} kinds: {'; '.join(few)}"] if few else []
    still += [f"{d['run']} {d['part']} stopped early" for d in got["pages"] if d["stopped"]]
    unread = [x["page"] for x in (load(here, "pages_not_read.yaml") or load(here.parent, "pages_not_read.yaml") or []) if not x.get("left_to")]
    still += [f"pages not opened: {', '.join(unread)}"] if unread else []
    judge("page-matches-server", sum(not v["right"] for _, v in values), len(values), "numbers read on the pages differ", still, ", ".join(f"{m} {n[m]:,}" for m in models))

    drawn = charts(here, got["pages"])
    short = [(r, c) for r, _, c in checks if c["limit"] == "every-step-drawn"]
    total = {m: o["right"] + sum(o["averages"].values()) + len(o["wrong"]) for m, o in drawn.items()}
    still = [f"{want['charts']['at_least_per_model'] - total.get(m, 0)} more charts of {m}" for m in models if total.get(m, 0) < want["charts"]["at_least_per_model"]]
    averages, bad, missing = sum(sum(o["averages"].values()) for o in drawn.values()), sum(len(o["wrong"]) for o in drawn.values()), sum(c["wrong"] for _, c in short)
    judge("every-step-drawn", averages + bad, sum(total.values()), "charts do not draw every recorded step", still,
          f"{averages} draw averages only, {bad} draw a point wrongly") if not missing else judge(
        "every-step-drawn", averages + bad + missing, sum(total.values()) + sum(c["compared"] for _, c in short), "charts and steps served are short of the recording", still,
        f"{averages} of {sum(total.values())} charts draw averages only, {bad} draw a point wrongly; {missing} series lack a recorded step")

    columns = [(d["model"], c) for d in got["units"] for c in d["columns"]]
    bare = {(m, c["column"]) for m, c in columns if not c["stated"]}
    forms = [v for _, v in values if v["kind"].startswith("protein in all its forms")]
    silent = sum(not v["basis"] for v in forms)
    still = [f"units of {m}" for m in models if m not in {x[0] for x in columns}]
    judge("units-and-basis-stated", len(bare) + silent, len({(m, c["column"]) for m, c in columns}) + len(forms), "say no unit or no basis", still,
          "no unit: " + ", ".join(f"{c.split('__', 1)[1].replace('__', ' ').replace('_', ' ')} ({m})" for m, c in sorted(bare)) + (f"; {silent} protein totals without what is counted" if silent else "") if bare or silent else "")
    return out


def findings(here: Path, got: dict) -> dict:
    """What the study shows so far, in words, every number from the results."""
    r, out = results(here), []
    if any(v[0] == "pending" and "altered on purpose" in v[1] for v in got.values()) or not r["server"]:
        return {}

    def add(id_, test, summary, observed):
        out.append({"id": id_, "kind": "computational", "tier": "observation", "status": "confirmed", "summary": summary, "statement": summary,
                    "evidence": {"from_test": test, "from_tests": [test], "observed": observed}})

    checks = [(d["run"], c) for d in r["server"] for c in d["checks"]]
    whole = [c for _, c in checks if c["limit"] == "counts-match-raw" and c["quantity"] in ("molecules, every step", "lineage: molecules, every step")]
    add("molecule-counts", "counts-match-raw", f"v2ecoli: of {sum(c['compared'] for c in whole):,} molecule counts, {sum(c['wrong'] for c in whole):,} differ from the model's own output.",
        "Every molecule and every step of two cell cycles, and molecules drawn at random over a lineage of ten generations.")
    ch = [c for _, c in checks if c["limit"] == "changes-shown-as-recorded"]
    if ch:
        add("changes-by-process", "changes-shown-as-recorded", f"Of {sum(c['compared'] for c in ch):,} changes, {sum(c['wrong'] for c in ch):,} differ from the recording.",
            "Which process made a change is known only from the Explorer's recorder; the changes add up, step by step, to the model's own output.")
    for d in r["server"]:
        if d["model"] != "viva-mgen":
            continue
        c = next(c for c in d["checks"] if c["limit"] == "counts-match-raw")
        add("viva-mgen-amounts", "counts-match-raw", f"viva-mgen: of {c['compared']:,} molecule amounts, {c['wrong']:,} differ from the model run by itself.",
            "Every molecule the Explorer shows, every minute of one cell cycle, against two identical runs of the model without the Explorer.")
        gone = d.get("recorded_and_changing_but_not_shown")
        if gone:
            add("viva-mgen-amounts-without-a-page", "counts-match-raw", f"viva-mgen: {len(gone)} recorded amounts that change over the run have no page.",
                f"The Explorer answers 'unknown identifier' for {', '.join(gone)}. No wrong number is shown, so no limit counts them.")
    by_size = [(run, c) for run, c in checks if c.get("right_only_by_size")]
    if by_size:
        add("net-changes-right-by-the-new-rule", "changes-shown-as-recorded",
            f"{sum(c['right_only_by_size'] for _, c in by_size)} net changes are right only by the rule added before round 2: they are off by the rounding of the computer's arithmetic.",
            "; ".join(f"{run}: {c['right_only_by_size']} of {c['compared']:,}, the largest off by {c['largest_right_only_by_size']:.1g}" for run, c in by_size) + ".")
    for x in load(here, "causes.yaml", []):
        hit = [(run, c) for run, c in checks if c["quantity"] in x["quantities"] and c["wrong"]]
        if hit:
            add(x["id"], x["test"], f"{x['title']}. {x['cause']}", "; ".join(f"{run}, {c['quantity']}: {c['wrong']:,} of {c['compared']:,}" for run, c in hit) + ".")
    pages = sum(len(d["values"]) for d in r["pages"])
    if pages:
        add("page-values", "page-matches-server", f"{got['page-matches-server'][1].split(';')[0][0].upper()}{got['page-matches-server'][1].split(';')[0][1:]}.", got["page-matches-server"][1] + ".")
        d = charts(here, r["pages"])
        read, small, averaged = sum(o["right"] + sum(o["averages"].values()) + len(o["wrong"]) for o in d.values()), sum(o["small"] for o in d.values()), sum(sum(o["averages"].values()) for o in d.values())
        if not averaged:
            add("charts-draw-every-step", "every-step-drawn", f"Of {read} charts read, {small} of them small ones, {sum(len(o['wrong']) for o in d.values())} draw a point wrongly and none draws averages only.",
                got["every-step-drawn"][1] + ".")
        if averaged:
            add("charts-of-averages", "every-step-drawn", f"{sum(sum(o['averages'].values()) for o in d.values())} of {sum(o['right'] + sum(o['averages'].values()) + len(o['wrong']) for o in d.values())} charts read draw averages over time windows only, not every step.",
                "; ".join(f"{m}: " + ", ".join(f"{k} {n}" for k, n in o["averages"].most_common()) for m, o in d.items() if o["averages"]) + ".")
        off = Counter((v["page"], v["kind"], v["why"]) for d in r["pages"] for v in d["values"] if not v["right"] and v.get("why"))
        for (page, kind, why), n in off.items():
            add("rounding-not-stated", "page-matches-server", f"{page} shows a {kind} rounded to three digits without saying so.",
                f"{n} of {sum(v['page'] == page and v['kind'] == kind for d in r['pages'] for v in d['values'])} read differ from the server's value in the digits shown.")
    if r["units"]:
        add("units-missing", "units-and-basis-stated", f"Units: {got['units-and-basis-stated'][1].split(';')[0]}.", got["units-and-basis-stated"][1] + ".")
    of = {"page-matches-server": r["pages"], "every-step-drawn": r["pages"], "units-and-basis-stated": r["units"]}
    for f in out:          # the recordings a finding names, or every one its limit was checked on
        limit, model = f["evidence"]["from_test"], f["summary"].split(":")[0]
        runs = {d["run"] for d in of.get(limit) or [d for d in r["server"] if any(c["limit"] == limit for c in d["checks"])]
                if model not in ("v2ecoli", "viva-mgen") or d["model"] == model}
        f["provenance"] = {"run_ids": sorted({x for x in runs if x in f["evidence"]["observed"]} or runs)}
    failed, still = [k for k, v in got.items() if v[0] == "failed"], [k for k, v in got.items() if v[0] == "pending"]
    claim = (f"{'Not yet' if still else 'No'}: {len(failed)} of {len(got)} limits failed. " if failed else f"So far no limit failed; {len(still)} are open. " if still else "Every number checked agrees with the recording. ") + out[0]["summary"]
    return {"claim": claim, "result": " ".join(f["summary"] for f in out) + (f" The study is not finished: {len(still)} limits are still open." if still else ""), "findings": out,
            "runs": [{"name": "comparisons", "canonical": True, "status": "running" if still else "completed", "kind": "software test on existing recordings, no simulation",
                      "emitter": {"kind": "json", "store": "analysis/results, one file a recording and part"},
                      "outcomes": {k: {"result": "PASS" if v[0] == "passed" else "FAIL", "detail": v[1], "measured_value": v[1], "evaluated_by": "analysis/grade.py"}
                                   for k, v in got.items() if v[0] != "pending"}}]}


def rounds() -> list:
    """[(number, folder, version tested, grades)], the complete rounds first to last; a round without results is not listed."""
    out = []
    for n, here in enumerate([HERE, *sorted(HERE.glob("round*/"))], 1):
        if results(here)["server"]:
            out.append((n, here, str(plan_of(here)["explorer_commit"]), grade(here)))
    return out


def together(done: list) -> tuple:
    """The grades of the latest round with what each earlier one gave, and the findings of every round."""
    n, here, version, got = done[-1]
    found = findings(here, got)
    if len(done) == 1:
        return got, found
    before = lambda k: "".join(f". Round {m}, version {v}: {g[k][0]}, {g[k][1]}" for m, _, v, g in done[:-1])
    for f in found["findings"]:
        f["summary"] = f["statement"] = f"Round {n}, version {version}: {f['summary']}"
    found["runs"][0]["name"] += f", round {n}"
    earlier = []                                                               # what went wrong then is in the findings
    for m, folder, v, g in done[:-1]:
        old = findings(folder, g)
        for f in old["findings"]:
            f["id"], f["summary"] = f"round-{m}-{f['id']}", f"Round {m}, version {v}: {f['summary']}"
            f["statement"] = f["summary"]
        old["runs"][0] |= {"name": f"comparisons, round {m}", "canonical": False}
        found["findings"] += old["findings"]
        found["runs"] += old["runs"]
        lost = [k for k, x in g.items() if x[0] == "failed"]
        earlier.append(f"Round {m}, on version {v}, failed {len(lost)} of {len(g)} limits.")
    found["claim"] += f" This is for version {version}. " + " ".join(earlier)
    found["result"] = f"Round {n}, version {version}: {found['result']} " + " ".join(earlier)
    return {k: (r, f"Round {n}, version {version}: {text}{before(k)}") for k, (r, text) in got.items()}, found


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dry", action="store_true", help="print the grades; write nothing")
    dry, every, path = ap.parse_args().dry, rounds(), HERE.parent / "study.yaml"
    for n, _, version, g in every:
        print(f"Round {n}, version {version}")
        for k, (r, text) in g.items():
            print(f"  {k}: {r} ({text})")
    done = [x for x in every if "pending" not in {r for r, _ in x[3].values()}] or every[:1]
    got, found = together(done)
    study = yaml.safe_load(path.read_text())
    for t in study["behavior_tests"]:
        t["result"], t["measured"] = got[t["name"]]
    for r in study["readouts"]:
        r["measured"] = got[r["name"].replace("_", "-")][1]
    study |= found
    marks = {v[0] for v in got.values()}
    done = "pending" not in marks
    study |= {"status": "complete" if done else "running", "phase": "Decide" if done else "Evaluate", "evaluation_status": "evaluated" if done else "in_progress",
              "implementation_status": "implemented", "execution_status": "completed" if done else "running",       # words the workbench knows
              "simulation_status": "complete" if any(d["model"] == "viva-mgen" for d in results(HERE)["server"]) else "partial",
              "gate_status": "failed" if "failed" in marks else "passed" if done else "pending",
              "confidence": "Refuted" if "failed" in marks else "Accepted" if done else "Investigating"}
    if done:
        study["verdict"] = "refuted" if "failed" in marks else "supported"
    if not dry:
        class Dumper(yaml.SafeDumper):
            pass
        Dumper.add_representer(str, lambda d, s: d.represent_scalar("tag:yaml.org,2002:str", s, style="|" if "\n" in s else None))
        path.write_text(yaml.dump(study, Dumper=Dumper, sort_keys=False, allow_unicode=True, width=110))


if __name__ == "__main__":
    main()
