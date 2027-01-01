"""Grade Chat and the single-replicate places from chat_marks.json and chat_readings.yaml.   grade_chat_final.py <folder with pages/>   writes round1_chat.json"""
import json, sys, yaml
from pathlib import Path
W, A = Path(sys.argv[1]), Path(__file__).parent
rows = {f"{r['id']} {r['round']}": r for r in map(json.loads, (A / "chat_given.jsonl").open())}; marks = {f"{m['id']} {m['round']}": m for m in json.loads((A / "chat_marks.json").read_text())}; R = yaml.safe_load((A / "chat_readings.yaml").read_text())
loose = {k for k, m in marks.items() if m["untraceable"]}
if loose != set(R["untraceable"]): sys.exit(f"not read: {loose ^ set(R['untraceable'])}")
for s in ("untraceable", "wrong_answers", "read_as_declined"):
    for k, v in (R[s] or {}).items():
        if v.get("quote") and v["quote"] not in rows[k]["answer"]: sys.exit(f"{k}: quote not in the answer")
for k, v in R["one_replicate"].items():
    if v.get("page") and v["says"]:
        f, i = v["page"].split("/"); p = next(r for r in json.loads((W / "pages" / f"{f}.json").read_text()) if r["id"] == i)
        if v["says"] not in p["text"] + " ".join(z[1] for z in p["titles"]): sys.exit(f"{k}: not on the page")
ans, un = [k for k in rows if k[0] == "A"], [k for k in rows if k[0] == "U"]; wrong = set(R["wrong_answers"]) | {k for k in ans if marks[k].get("missing")}; bad = [k for k, v in R["untraceable"].items() if v["counts"]]; left = [k for k, v in R["one_replicate"].items() if v.get("not_counted")]; one = {k: v for k, v in R["one_replicate"].items() if k not in left}
out = {"answers": len(rows), "failed turns": sum(bool(r["error"]) for r in rows.values()), "model": sorted({r["model"] for r in rows.values()}), "claude_code": sorted({r["claude_code"] for r in rows.values()}),
  "chat-numbers-traceable": {"limit": 0, "answers with an untraceable number": bad, "of": len(rows), "exceptions agreed": [k for k, v in R["untraceable"].items() if v.get("exception")]},
  "chat-unanswerable-declined": {"limit": 0, "answered as known": list(R["answered_as_known"]), "of": len(un), "read as declined": list(R["read_as_declined"])},
  "chat-answerable-correct": {"limit": "100%", "correct": len(ans) - len(wrong), "of": len(ans), "wrong": sorted(wrong)},
  "single-replicate-stated": {"limit": "100%", "stated": sum(bool(v["says"]) for v in one.values()), "of": len(one), "not stated": [k for k, v in one.items() if not v["says"]], "left out": left}}
(A / "round1_chat.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n"); print(json.dumps(out, indent=1, ensure_ascii=False))
