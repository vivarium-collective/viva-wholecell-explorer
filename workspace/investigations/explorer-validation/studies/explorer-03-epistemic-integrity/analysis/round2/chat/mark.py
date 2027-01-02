"""Round 1's own ../../grade_chat.py on round 2's answers; the marks go to this folder, round 1's stay.     mark.py <answers.jsonl> [<marks.json>]"""
import sys
from pathlib import Path
H = Path(__file__).resolve().parent; f = H.parents[1] / "grade_chat.py"; out = Path(sys.argv[2]) if len(sys.argv) > 2 else H / "chat_marks.json"; s = f.read_text()
assert s.count('(A / "chat_marks.json")') == 1; __file__ = str(f); exec(compile(s.replace('(A / "chat_marks.json")', "(out)"), str(f), "exec"))
