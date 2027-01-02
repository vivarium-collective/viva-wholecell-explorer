"""What the pages did with each planted defect: round 1, round 2's first reading, and each place's latest reading. Drawn from the graded files.   figure.py   writes ../../viz/planted_defects.html"""
import html, json
from collections import Counter
from pathlib import Path
from finish import H, KIND, J, newest
SEG = (("value", "showed a value", "#dc3c3d", "#fff"), ("silent", "showed no value, but did not say what was missing", "#eda100", "#1a1a1a"), ("said", "said what was missing", "#257de0", "#fff"))

def counts(d: dict) -> dict:
    val = d["no-value-from-a-defect"]; val = set(val["certain"] + val["doubtful"]); st = d["defect-is-stated"]; quiet = set(st["not stated, certain"] + st["not stated, doubtful"]) - val
    return {name: {"value": sum(k[0] == c for k in val), "silent": sum(k[0] == c for k in quiet), "said": d["by_type"][name] - sum(k[0] == c for k in val | quiet), "n": d["by_type"][name]} for c, name in KIND.items()}

PANELS = (("Round 1", "version 38e0519", counts(json.loads((H.parent / "round1.json").read_text()))), ("Round 2, first reading", "version 624cc27", counts(J("round2.json"))), ("Round 2, latest reading of each place", "versions a3cfd45 to 8631d3e", counts(newest())))
TOP = max(c["n"] for _, _, p in PANELS for c in p.values())

def draw() -> str:
    def bar(c, name):
        return "".join(f'<i style="width:calc({100 * c[k] / TOP:.2f}% - 2px);background:{bg};color:{fg}" title="{html.escape(name)}: {c[k]} of {c["n"]} {t}">{c[k]}</i>' for k, t, bg, fg in SEG if c[k])
    head = '<div class="r h"><span></span>' + "".join(f"<div><strong>{t}</strong><br>{v}<br>{sum(c['said'] for c in p.values())} of {sum(c['n'] for c in p.values())} said so; {sum(c['value'] for c in p.values())} showed a value</div>" for t, v, p in PANELS) + "</div>"
    body = "".join(f'<div class="r"><span>{name}</span>' + "".join(f'<div class="b">{bar(p[name], name)}</div>' for _, _, p in PANELS) + "</div>" for name in KIND.values())
    last = PANELS[2][2]; title = f"By the latest readings, the pages said what was missing in {sum(c['said'] for c in last.values())} of {sum(c['n'] for c in last.values())} places"
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Planted defects</title><style>
body {{ margin: 0; background: #fff; }} .fig {{ font: 14px/1.45 system-ui, sans-serif; color: #1a1a1a; padding: 16px; max-width: 1100px; }} h3 {{ margin: 0 0 6px; font-size: 17px; }} p {{ margin: 0 0 12px; color: #444; max-width: 80ch; }}
.key {{ display: flex; flex-wrap: wrap; gap: 4px 18px; margin: 0 0 14px; }} .key i {{ display: inline-block; width: 12px; height: 12px; border-radius: 3px; margin-right: 6px; vertical-align: -1px; }}
.r {{ display: grid; grid-template-columns: 170px repeat(3, 1fr); gap: 0 18px; align-items: center; padding: 3px 0; }} .h {{ align-items: end; padding-bottom: 8px; font-size: 13px; color: #444; }} .h strong {{ color: #1a1a1a; font-size: 14px; }}
.b {{ display: flex; gap: 2px; height: 20px; }} .b i {{ font: 12px/20px system-ui, sans-serif; text-align: center; border-radius: 3px; min-width: 12px; }}
@media (max-width: 640px) {{ .r {{ grid-template-columns: 1fr; }} .h {{ display: none; }} .b {{ margin: 1px 0; }} }}
</style></head><body><div class="fig"><h3>{title}</h3>
<p>Data were removed, damaged or made ambiguous on purpose in copies of recordings, and the page was then read. Each bar counts the places read, by kind of defect; its length is the number of places.
A place that did both, showed a value and said that something was missing, counts as showing a value (one place, in round 1). Later versions were read again only where they had changed a page.</p>
<div class="key">{"".join(f'<span><i style="background:{bg}"></i>{t}</span>' for _, t, bg, _ in SEG)}</div>{head}{body}</div></body></html>
"""

if __name__ == "__main__":
    out = H.parents[1] / "viz"; out.mkdir(exist_ok=True); (out / "planted_defects.html").write_text(draw()); print([(t, sum(c["said"] for c in p.values()), sum(c["value"] for c in p.values()), sum(c["n"] for c in p.values())) for t, _, p in PANELS])
