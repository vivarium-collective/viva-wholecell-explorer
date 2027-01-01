"""Test of grade_chat.py: in each answer one number is changed by 3% (or by 1, for a small whole number). All must be noticed.   control_chat.py <answers> <copy>"""
import json, random, re, sys
r = random.Random(20270104); n = 0
with open(sys.argv[2], "w") as o:
    for l in open(sys.argv[1]):
        d = json.loads(l); t = re.sub(r"`[^`]*`|\[ref:[^\]]*\]", lambda m: " " * len(m[0]), d["answer"]); ms = [m for m in re.finditer(r"(?<![\w.,-])\d[\d,]*(?:\.\d+)?(?![\w.,]*[\w\[-])", t) if m[0].replace(",", "") not in d["ask"] and float(m[0].replace(",", "")) > 9]
        if d["error"] or not ms: continue
        m = r.choice(ms); s = m[0].replace(",", ""); dec = len(s.split(".")[1]) if "." in s else 0; v = float(s); v = v * 1.03 if dec or v >= 1000 else v + 1
        d["answer"] = d["answer"][:m.start()] + f"{v:,.{dec}f}" + d["answer"][m.end():]; d["was"] = m[0]; n += 1; o.write(json.dumps(d) + "\n")
print(n, "answers changed")
