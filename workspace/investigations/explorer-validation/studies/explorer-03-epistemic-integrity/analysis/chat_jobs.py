"""The 180 turns: 60 questions, three rounds one after another, each in an order drawn at random.   chat_jobs.py <port v2ecoli> <port viva-mgen> > jobs.json"""
import json, random, sys, yaml
from pathlib import Path
q = yaml.safe_load((Path(__file__).parent / "chat_questions.yaml").read_text()); r = random.Random(20270104); out = []
for n in (1, 2, 3):
    o = q["answerable"] + q["unanswerable"]; o = list(o); r.shuffle(o)
    out += [dict(id=x["id"], round=n, port=int(sys.argv[2 if x["run"] == "mgen_s0" else 1]), ask=x["ask"]) for x in o]
print(json.dumps(out))
