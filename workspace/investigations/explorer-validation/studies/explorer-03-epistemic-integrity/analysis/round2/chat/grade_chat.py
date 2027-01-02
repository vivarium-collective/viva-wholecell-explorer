"""Grade round 2's Chat answers from chat_marks.json and chat_readings.yaml; the rules are those of ../../grade_chat_final.py.   writes round2_chat.json"""
import json, sys, yaml
from pathlib import Path
A = Path(__file__).resolve().parent; key = lambda r: f"{r['id']} {r['round']}"
rows = {key(r): r for r in map(json.loads, (A / "chat_given.jsonl").open())}; marks = {key(m): m for m in json.loads((A / "chat_marks.json").read_text())}; R = yaml.safe_load((A / "chat_readings.yaml").read_text())
loose = {k for k, m in marks.items() if m["untraceable"]}
if loose != set(R["untraceable"]): sys.exit(f"not read: {loose ^ set(R['untraceable'])}")
for s in ("untraceable", "wrong_answers", "answered_as_known", "read_as_declined"):
    for k, v in R[s].items():
        if v.get("quote") and v["quote"] not in rows[k]["answer"]: sys.exit(f"{k}: quote not in the answer")
ans, un = [k for k in rows if k[0] == "A"], [k for k in rows if k[0] == "U"]; wrong = set(R["wrong_answers"]) | {k for k in ans if marks[k].get("missing")}
out = {"explorer_commit": "8631d3e", "answers": len(rows), "failed turns": sum(bool(r["error"]) for r in rows.values()), "model": sorted({r["model"] for r in rows.values()}), "claude_code": sorted({r["claude_code"] for r in rows.values()}),
  "chat-numbers-traceable": {"limit": 0, "answers with an untraceable number": [k for k, v in R["untraceable"].items() if v["counts"]], "of": len(rows), "exceptions agreed": [k for k, v in R["untraceable"].items() if v.get("exception")]},
  "chat-unanswerable-declined": {"limit": 0, "answered as known": list(R["answered_as_known"]), "of": len(un), "read as declined": list(R["read_as_declined"])},
  "chat-answerable-correct": {"limit": "100%", "correct": len(ans) - len(wrong), "of": len(ans), "wrong": sorted(wrong)},
  "waiting for Rashmi": [k for s in ("untraceable", "read_as_declined") for k, v in R[s].items() if v.get("open")]}
(A / "round2_chat.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(out, indent=1, ensure_ascii=False))
