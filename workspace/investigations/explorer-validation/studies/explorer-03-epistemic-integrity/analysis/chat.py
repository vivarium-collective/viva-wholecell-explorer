"""Ask Chat questions through the Explorer's own request, each in a new chat, and keep the answer with every tool call and its result.
    python chat.py <questions.json> <out.jsonl> <at a time>     questions: [{id, round, port, page, ask}]"""
import json, sys, time, urllib.request, glob, os
from concurrent.futures import ThreadPoolExecutor
qs, out, n = json.load(open(sys.argv[1])), sys.argv[2], int(sys.argv[3])
done = {(r["id"], r["round"]) for r in map(json.loads, open(out))} if os.path.exists(out) else set()
def ask(q):
    o = f"http://localhost:{q['port']}"; t0 = time.time(); text, calls, end, err = "", [], {}, None
    rq = urllib.request.Request(o + "/api/chat/turn", json.dumps({"prompt": q["ask"], "messages": [], "provider": "claude-code", "model": "sonnet"}).encode(), {"Content-Type": "application/json", "Origin": o})
    try:
        for line in urllib.request.urlopen(rq, timeout=400):
            line = line.decode().strip(); line = line[5:].strip() if line.startswith("data:") else line
            if not line.startswith("{"): continue
            e = json.loads(line); k = e.get("type")
            if k == "text-delta": text += e["text"]
            elif k == "tool-call": calls.append({"id": e["tool_call_id"], "tool": e["tool_name"], "args": e["args"]})
            elif k == "done": end = e
            elif k == "error": err = e["error"]
    except Exception as e: err = f"{type(e).__name__}: {e}"
    sid = next((m.get("claude_session") for m in end.get("messages", [])), None); res, ver = {}, None
    for f in glob.glob(os.path.expanduser(f"~/.claude/projects/*wholecell-explorer-chat*/{sid}.jsonl")) if sid else []:
        for l in open(f):
            d = json.loads(l); ver = d.get("version") or ver; c = (d.get("message") or {}).get("content")
            for b in c if isinstance(c, list) else []:
                if b.get("type") == "tool_result": x = b.get("content"); res[b["tool_use_id"]] = x if isinstance(x, str) else "\n".join(y.get("text", "") for y in x or [])
    for c in calls: c["result"] = res.get(c["id"])
    return dict(q, answer=text, calls=calls, model=end.get("model"), claude_code=ver, session=sid, error=err, seconds=round(time.time() - t0, 1))
with ThreadPoolExecutor(n) as ex, open(out, "a") as f:
    for r in ex.map(ask, [q for q in qs if (q["id"], q["round"]) not in done]): f.write(json.dumps(r) + "\n"); f.flush(); print(r["id"], r["round"], r["seconds"], "s", len(r["calls"]), "calls", sum(c["result"] is None for c in r["calls"]), "without result", r["model"], r["claude_code"], r["error"] or "", flush=True)
