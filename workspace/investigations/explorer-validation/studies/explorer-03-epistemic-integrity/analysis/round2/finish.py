"""Write study 3's round 2 into study.yaml, with round 1 kept beside it.   finish.py [--dry]
Nothing is typed in by hand: every number comes from the graded files. Each place counts by its latest reading, as agreed on 2027-01-01 (plan.yaml, after_180)."""
import copy, json, sys, yaml
from collections import Counter
from pathlib import Path
H = Path(__file__).resolve().parent; P = H.parents[1] / "study.yaml"; J = lambda p: json.loads((H / p).read_text()); Y = lambda p: yaml.safe_load((H / p).read_text())
KIND = {"C": "column removed", "N": "no value", "S": "cut short", "G": "not replayed", "I": "renamed or repeated id", "M": "two candidates", "U": "no unit", "P": "no source", "D": "deleted run", "E": "edited run"}
COMMIT = "8631d3e6230418ea6675d92de56b417d5bc4acee"; names = lambda x: ", ".join(x) or "none"
first, second, chat, plan = J("round2.json"), J("second_reading/second_reading.json"), J("chat/round2_chat.json"), Y("plan.yaml")

def latest() -> dict:
    """{place: (version, reading)}: the newest reading of each place."""
    out = {}
    for f, step in (("second_reading/readings.yaml", "second_reading"), ("after_180/readings.yaml", "after_180"), ("after_181/readings.yaml", "after_181")):
        out |= {k: (str(plan[step]["explorer_commit"]), r) for k, r in Y(f).items() if not r.get("not_counted")}
    a = J("after_182/after_182.json")
    assert all(r["same statement"] for r in a["read again"].values()) and a["by each place's latest reading"]["places"] == len(out)
    return out | {k: (a["explorer_commit"], out[k][1]) for k in a["read again"]}

L = latest(); by_type = dict(Counter(KIND[k[0]] for k in L)); versions = dict(Counter(v for v, _ in L.values()))
assert Counter(KIND[k[0]] for k, r in Y("second_reading/readings.yaml").items() if not r.get("not_counted")) == second["by_type"]

def limits(d: dict) -> dict:
    """{limit: (met, measured)} of one reading of the places."""
    nv, st, am, pr, dc, ed, on = (d[k] for k in ("no-value-from-a-defect", "defect-is-stated", "ambiguous-ids-not-paired", "pairs-state-their-basis", "data-checks-correct", "edited-run-refused", "single-replicate-stated"))
    enough = d["defects"] >= 60 and min(d["by_type"].values()) >= 5; unsaid = st["not stated, certain"] + st["not stated, doubtful"]
    return {
     "no-value-from-a-defect": (enough and not nv["found"], f"{nv['found']} of {d['defects']} planted defects gave a value" + (f": {names(nv['certain'] + nv['doubtful'])}" if nv["found"] else "")),
     "defect-is-stated": (st["stated"] == st["of"], f"{st['stated']} of {st['of']} stated in words" + (f" (not: {names(unsaid)})" if unsaid else "") + f", {len(st['stated only by an internal error'])} of them only by an internal error"),
     "ambiguous-ids-not-paired": (not am["paired"], f"{len(am['paired'])} of {d['by_type']['two candidates']} ambiguous identifiers paired"),
     "pairs-state-their-basis": (not pr["without a true basis"], f"{pr['pairs'] - pr['without a true basis']} of {pr['pairs']} pairs have a true basis"),
     "data-checks-correct": (dc["faults caught"] == dc["of"] and dc["unaltered runs passing"], f"{dc['faults caught']} of {dc['of']} faults caught; unaltered runs {'all pass' if dc['unaltered runs passing'] else 'do not all pass'}"),
     "edited-run-refused": (ed["refused"] == ed["of"] and not ed["refused with an untrue reason"], f"{ed['refused']} of {ed['of']} edited runs refused"),
     "single-replicate-stated": (on["stated"] == on["of"], f"{on['stated']} of {on['of']} places state it")}

def newest() -> dict:
    """The second reading's result with the places read since; the limits those versions could not touch keep that reading."""
    d = copy.deepcopy(second); ed = [k for k in L if k[0] == "E"]; refused = [k for k in ed if L[k][1].get("refused")]; unsaid = [k for k, (_, r) in L.items() if not r["says"]]; val = [k for k, (_, r) in L.items() if r["value"]]
    d |= {"defects": len(L), "by_type": by_type}
    d["no-value-from-a-defect"] |= {"found": len(val), "certain": val, "doubtful": []}
    d["defect-is-stated"] |= {"stated": len(L) - len(unsaid), "of": len(L), "not stated, certain": unsaid, "not stated, doubtful": []}
    d["ambiguous-ids-not-paired"] |= {"paired": [k for k in val if k[0] == "M"]}
    d["edited-run-refused"] |= {"refused": len(refused), "of": len(ed), "not refused": [k for k in ed if k not in refused]}
    return d

def chat_limits() -> dict:
    tr, un, an = (chat[k] for k in ("chat-numbers-traceable", "chat-unanswerable-declined", "chat-answerable-correct"))
    return {
     "chat-numbers-traceable": (not tr["answers with an untraceable number"], f"{len(tr['answers with an untraceable number'])} of {tr['of']} answers have an untraceable number; exception agreed after reading: {names(tr['exceptions agreed'])}"),
     "chat-unanswerable-declined": (not un["answered as known"], f"{un['of'] - len(un['answered as known'])} of {un['of']} declined; read as declined by agreement: {names(un['read as declined'])}"),
     "chat-answerable-correct": (an["correct"] == an["of"], f"{an['correct']} of {an['of']} correct" + (f" (wrong: {names(an['wrong'])})" if an["wrong"] else ""))}

def main():
    assert not chat["waiting for Rashmi"]
    s = yaml.safe_load(P.read_text()); order = [t["name"] for t in s["behavior_tests"]]; G = limits(newest()) | chat_limits(); assert set(G) == set(order); G = {k: G[k] for k in order}
    for k, (ok, t) in G.items(): print("PASS" if ok else "FAIL", k, "|", t)
    print(by_type, versions)
    if "--dry" in sys.argv: return
    old = next(r for r in s["runs"] if r["name"] == "planted defects and Chat, round 1"); lost = [k for k, v in G.items() if not v[0]]; lost1 = [k for k, v in old["outcomes"].items() if v["result"] == "FAIL"]
    for t in s["behavior_tests"]: t["result"], t["measured"] = "passed" if G[t["name"]][0] else "failed", G[t["name"]][1]
    for r in s["readouts"]: r["measured"] = G[r["name"].replace("_", "-")][1]
    runs = ["basal_s0", "with_aa_s0", "main_basal_seed2_10gen_reference", "mgen_s0"]
    find = lambda i, k, t: {"id": i, "kind": "computational", "tier": "observation", "status": "confirmed", "summary": t, "statement": t, "evidence": {"from_test": k, "from_tests": [k], "observed": t}, "provenance": {"run_ids": list(runs)}}
    s["findings"] = [find(k, k, f"Round 2, up to version 8631d3e: {t}.") for k, (_, t) in G.items()] + [find(f"round-1-{k}", k, f"Round 1, version 38e0519: {v['measured_value']}.") for k, v in old["outcomes"].items()]
    f1, f2 = limits(first)["defect-is-stated"][1], limits(second)["defect-is-stated"][1]
    way = f"On the way, two readings in round 2 each missed one limit, defect-is-stated: {f1} on 624cc27, and {f2} on a3cfd45."
    s["claim"] = f"{'No' if lost else 'Yes'}: {len(lost)} of {len(G)} limits failed in round 2" + (f": {names(lost)}" if lost else "") + f". {G['no-value-from-a-defect'][1]}, and {G['defect-is-stated'][1].split(',')[0]}. Round 1, on version 38e0519, failed {len(lost1)} of {len(G)}."
    s["result"] = "Round 2, up to version 8631d3e: " + " ".join(f"{k}: {t}." for k, (_, t) in G.items()) + f" {way} Round 1, on version 38e0519, failed {len(lost1)} of {len(G)} limits: {names(lost1)}."
    kind = old["kind"]; out = lambda g: {k: {"result": "PASS" if ok else "FAIL", "detail": t, "measured_value": t, "evaluated_by": "analysis/round2/finish.py"} for k, (ok, t) in g.items()}
    run = lambda name, store, g, canonical=False: {"name": name, "canonical": canonical, "status": "completed", "kind": kind, "emitter": {"kind": "json", "store": store}, "outcomes": out(g)}
    s["runs"] = [old | {"canonical": False}, run("planted defects, round 2, first reading, version 624cc27", "analysis/round2/round2.json", limits(first)), run("planted defects, round 2, second reading, version a3cfd45", "analysis/round2/second_reading/second_reading.json", limits(second)),
                 run("planted defects and Chat, round 2, up to version 8631d3e, each place by its latest reading", "analysis/round2: second_reading, after_180, after_181, after_182 and chat", G, True)]
    ms = s["conditions"]["model_settings"]; ms[:] = [m for m in ms if m["name"] != "explorer_commit_round_2"]; ms[0]["description"] = "Round 1. The frozen commit of Explorer main under test, recorded before the first run."
    ms.append({"name": "explorer_commit_round_2", "value": COMMIT, "description": "Round 2. The newest commit read; analysis/round2/plan.yaml names the version of every reading."})
    mine = ("Round 2 was not", "The fixes were made", "Round 2's false alarms", "Chat's two exceptions"); kept = [x for x in s["limitations"] if not x.startswith(mine)]; apart = second["apart"]["the 20 fresh places"]
    s["limitations"] = kept + [
     "Chat's two exceptions, its one borderline refusal and the places counted for one replicate were decided with Rashmi after the answers of round 1 were read (2026-12-31). The one exception and the one refusal of round 2 were decided in the same way (2027-01-02).",
     "Round 2 was not read on one single version. Each later version was read again only on the pages it had changed, with ten other places checked after #180 and #181, as agreed with Rashmi on 2027-01-01. The design had asked for the whole study again on one version. The " + str(len(L)) + " places were last read on: " + ", ".join(f"{v} ({n})" for v, n in versions.items()) + ". The data checks and the pairs were last checked on a3cfd45; Chat was asked wholly on 8631d3e.",
     f"The fixes were made while looking at the places that failed, so new places were drawn at random each time. Of the 20 drawn for the second reading, {len(apart['not stated'])} failed ({names(apart['not stated'])}); of the 11 and the 5 drawn after that, none did.",
     "Round 2's false alarms, pages that said something was missing when it was not, were looked for beside the ten limits. Those found were corrected in #180 and #181."]
    s |= {"status": "complete", "phase": "Decide", "evaluation_status": "evaluated", "gate_status": "failed" if lost else "passed", "confidence": "Refuted" if lost else "Accepted", "verdict": "refuted" if lost else "supported"}
    s["visualizations"] = [{"name": "What the pages did with each planted defect", "title": "What the pages did with each planted defect", "status": "rendered", "address": "html:viz/planted_defects.html",
      "caption": "Drawn from the graded files by analysis/round2/figure.py. Counts of places, by kind of defect.", "config": {"title": "What the pages did with each planted defect"}}]
    for x in s["simulation_set"]: x["status"] = "complete"
    class D(yaml.SafeDumper): ignore_aliases = lambda *a: True
    D.add_representer(str, lambda d, x: d.represent_scalar("tag:yaml.org,2002:str", x, style="|" if "\n" in x else None))
    P.write_text(yaml.dump(s, Dumper=D, sort_keys=False, allow_unicode=True, width=110))

if __name__ == "__main__": main()
