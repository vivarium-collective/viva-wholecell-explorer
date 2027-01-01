"""Chat's answers: which numbers are not in a tool result of the same turn, and which expected values are missing.   grade_chat.py <chat_answers.jsonl>
Writes chat_marks.json: the candidates. Each is then read (chat_readings.yaml) before it counts."""
import json, re, sys
from pathlib import Path
A = Path(__file__).parent; exp = json.loads((A / "chat_answers.json").read_text())["answers"]
rows = [json.loads(l) for l in open(sys.argv[1])]; rows = list({(r["id"], r["round"]): r for r in rows if not r["error"]}.values())
SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")
NUM = re.compile(r"(?<![\w.\-])[−–-]?\d[\d,]*(?:\.\d+)?(?:e[-+]?\d+)?(?:\s?(?:million|billion|thousand)\b|[kM]\b)?(?![\w-]*[A-Za-z_]\w*[-_\[])", re.I)
MUL = {"million": 1e6, "billion": 1e9, "thousand": 1e3, "k": 1e3, "m": 1e6}
def clean(t):
    t = re.sub(r"\s?[×x]\s?10\^?\{?([-−⁻]?[\d⁰¹²³⁴⁵⁶⁷⁸⁹]+)\}?", lambda m: "e" + m[1].translate(SUP).replace("−", "-"), t)
    return re.sub(r"\[ref:[^\]]*\]|`[^`]*`|^\s*\d+[.)]\s|\b[A-Za-z_]+[\w-]*\d[\w\[\]-]*", " ", t, flags=re.M)
def numbers(t):
    for m in NUM.finditer(clean(t)):
        s = m[0].replace("−", "-").replace("–", "-").replace(",", ""); k = re.search(r"\s?(million|billion|thousand|k|m)$", s, re.I); f = MUL[k[1].lower()] if k else 1
        b = s[:k.start()] if k else s
        try: v = float(b)
        except ValueError: continue
        man = b.lower().split("e")[0]; dec = len(man.split(".")[1]) if "." in man else 0; ex = int(b.lower().split("e")[1]) if "e" in b.lower() else 0
        yield m[0].strip(), v * f, 0.5000001 * 10.0 ** (ex - dec) * f
def near(v, half, pool):                       # equal as rounded there; trailing zeros of a whole number may be rounding too
    return any(abs(abs(p) - abs(v)) <= half + abs(p) * 1e-12 for p in pool)
def zeros(v, half): 
    n = 0
    while v and abs(v) >= 1000 and v % 10 ** (n + 1) == 0: n += 1
    return max(half, 0.5 * 10 ** n) if n else half
marks = []
for r in rows:
    pool = [float(x) for c in r["calls"] for x in re.findall(r"(?<![\w.])-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w])", c["result"] or "") if abs(float(x)) < 1e30]; asked = [v for _, v, _ in numbers(r["ask"])] + [float(x) for x in re.findall(r"\d+", r["ask"])]
    loose = [s for s, v, h in numbers(r["answer"]) if not near(v, zeros(v, h), pool) and not any(abs(v) == a for a in asked)]
    m = dict(id=r["id"], round=r["round"], untraceable=loose)
    if r["id"] in exp:
        got = [(v, zeros(v, h)) for _, v, h in numbers(r["answer"])]; miss = []
        for k, e in exp[r["id"]].items():
            if isinstance(e, (int, float)):
                e = float(e); tol = 0 if e == int(e) and abs(e) < 1000 else 0.005 * abs(e)
                if not any(abs(abs(v) - abs(e)) <= min(h, tol) + 1e-9 * abs(e) for v, h in got): miss.append([k, e])
            elif k == "process":
                if not any(w.removeprefix("ecoli-").replace("-", " ") in re.sub(r"[-_]", " ", r["answer"].lower()) for w in (e if isinstance(e, list) else [e])): miss.append([k, e])
            elif k == "factors":
                if not all(f in r["answer"] and all(w[:6] in r["answer"].lower() for w in ws) for f, ws in e.items()): miss.append([k, e])
        m["missing"] = miss
    marks.append(m)
(A / "chat_marks.json").write_text(json.dumps(marks, indent=0, ensure_ascii=False) + "\n")
print(len(rows), "answers; with an untraceable number:", sum(bool(m["untraceable"]) for m in marks), "; answerable with something missing:", sum(bool(m.get("missing")) for m in marks))
for m in marks:
    if m["untraceable"] or m.get("missing"): print(m["id"], m["round"], m["untraceable"], m.get("missing") or "")
