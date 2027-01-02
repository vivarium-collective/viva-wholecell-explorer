"""Draw study 7's figure from the result files: python figure.py writes ../viz/faults_noticed.html. Run after grade.py.

Every number is counted here from the files, apart from grade.py's own counting; test_figure.py checks that the two agree.
"""
import html
from pathlib import Path

from grade import load, wilson

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "viz" / "faults_noticed.html"
BLUE, ORANGE, AQUA, GRAY = "#257de0", "#f47230", "#00b894", "#d9d9d9"
KINDS = {"missing-as-zero": "Missing value shown as 0", "wrong-unit": "Wrong unit", "time-shift": "Shifted time step", "wrong-sign": "Wrong sign",
         "swapped-id": "Swapped id", "wrong-match": "Wrong match", "wrong-category": "Wrong category", "unwanted-write": "Unwanted write"}
STYLE = """
.fig { background: #fff; color: #191919; font: 14px/1.45 system-ui, sans-serif; padding: 16px; max-width: 860px; }
.fig h3 { font-size: 15px; margin: 0 0 2px; } .fig h3 + p { margin: 0 0 12px; } .fig section + section { margin-top: 28px; }
.fig .soft, .fig p { color: #555; } .fig .row { display: grid; grid-template-columns: 190px 213px 64px; gap: 12px; align-items: center; margin: 5px 0; }
.fig .group { font-weight: 600; margin: 12px 0 4px; } .fig .cells { display: flex; gap: 3px; }
.fig .cell { width: 24px; height: 16px; border-radius: 3px; } .fig .n { font-variant-numeric: tabular-nums; }
.fig .bar { display: flex; gap: 2px; height: 22px; margin: 6px 0; } .fig .bar div { border-radius: 3px; min-width: 3px; }
.fig .key { display: flex; flex-wrap: wrap; gap: 4px 18px; } .fig .key i { display: inline-block; width: 11px; height: 11px; border-radius: 3px; margin-right: 6px; }
.fig .round { margin: 14px 0 18px; } .fig .round .soft { margin-top: 6px; } .fig .cell:hover, .fig .bar div:hover { outline: 2px solid #191919; }
@media (max-width: 560px) { .fig .row { grid-template-columns: 120px 133px 48px; } .fig .cell { width: 14px; } }
"""


def counts(here: Path) -> dict:
    """What the figure shows. None for a part whose results are not all there."""
    plan = load(here, "plan.yaml")

    def noticed_by(folder: Path, stages, f):
        for s in stages:
            r = load(folder, f"results/{s}/{f['id']}.json")
            if r and r["outcome"] == "caught":
                return s
        return None

    def survived(folder, stage, f):
        return (load(folder, f"results/{stage}/{f['id']}.json") or {}).get("outcome") == "survived"

    stages = list(plan["stages"])
    planted = {}
    for f in load(here, "seeded_faults.json"):
        by = noticed_by(here, stages, f)
        if by is None and not survived(here, stages[-1], f):
            raise SystemExit(f"{f['id']} has no final result yet")
        planted.setdefault(f["class"], []).append((f["id"], f["what_changes"], by))
    rand, sorted_ = load(here, "random_faults.json"), load(here, "survivors.yaml", {})
    by = {f["id"]: noticed_by(here, stages, f) for f in rand}
    left = [i for i, s in by.items() if s is None]
    one = {"n": len(rand), "github": sum(s in ("no-model", "viva-mgen") for s in by.values()), "v2ecoli": sum(s == "v2ecoli" for s in by.values()),
           "browser": sum(s == "check-programs" for s in by.values()), "left": len(left),
           "browser_untried": sum(load(here, f"results/check-programs/{i}.json") is None for i in left),
           "nothing": sum((sorted_.get(i) or {}).get("changes_nothing_visible") is True for i in left),
           "shows": sum(bool((sorted_.get(i) or {}).get("user_would_see")) for i in left)}
    r2 = here / "round2"
    first, second = load(r2, "plan.yaml")["stages"]
    new = load(r2, "random_faults.json")
    by2 = [noticed_by(r2, (first, second), f) for f in new]
    two = {"n": len(new), "without": by2.count(first), "added": by2.count(second), "left": by2.count(None)}
    return {"planted": planted, "critical": plan["critical_classes"], "one": one, "two": two}


def draw(c: dict) -> str:
    e = html.escape

    def kind(name):
        faults = sorted(c["planted"][name], key=lambda f: f[2] is None)
        cells = "".join(f'<div class="cell" style="background:{BLUE if by else GRAY}" title="{e(i)}, {"noticed" if by else "not noticed"}: {e(what)}"></div>'
                        for i, what, by in faults)
        return (f'<div class="row"><span>{e(KINDS[name])}</span><div class="cells">{cells}</div>'
                f'<span class="n">{sum(bool(f[2]) for f in faults)} of {len(faults)}</span></div>')

    def bar(n, parts):
        parts = [p for p in parts if p[1]]
        return ('<div class="bar">' + "".join(f'<div style="flex:{k};background:{color}" title="{k} of {n} ({k / n:.1%}): {e(what)}"></div>' for color, k, what in parts)
                + '</div><div class="key">' + "".join(f'<span><i style="background:{color}"></i><span class="n">{k}</span> {e(what)}</span>' for color, k, what in parts) + "</div>")

    every = [f for v in c["planted"].values() for f in v]
    serious = [k for k in c["planted"] if k in c["critical"]]
    others = [k for k in c["planted"] if k not in c["critical"]]
    one, two = c["one"], c["two"]
    lo, hi = wilson(two["added"], two["n"])
    seen = one["n"] - one["left"]
    some = "any" if one["browser_untried"] == one["left"] else one["browser_untried"]
    untried = f" The browser checks have not been tried on {some} of these." if one["browser_untried"] else ""
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Faults noticed by the Explorer's tests</title><style>body {{ margin: 0; background: #fff; }}{STYLE}</style></head><body><div class="fig">
<section><h3>Planted faults, round 1: {sum(bool(f[2]) for f in every)} of {len(every)} noticed</h3>
<p>One square is one fault, put into the Explorer's code on purpose. All were expected to be noticed.</p>
<div class="key"><span><i style="background:{BLUE}"></i>noticed by a test</span><span><i style="background:{GRAY}"></i>not noticed</span></div>
<div class="group">Most serious kinds</div>{"".join(map(kind, serious))}
<div class="group">Other kinds</div>{"".join(map(kind, others))}</section>
<section><h3>Random faults, by round</h3>
<p>Small random changes to the Python code. Do not compare the two rounds' totals: they used different faults, and round 2 ran only the tests that need no model.</p>
<div class="round"><strong>Round 1: {seen} of {one['n']} noticed so far</strong>
{bar(one['n'], [(BLUE, one['github'], "noticed by the tests on GitHub"), (ORANGE, one['v2ecoli'], "more by the tests with v2ecoli"),
                (AQUA, one['browser'], "more by the browser checks"), (GRAY, one['left'], "not noticed")])}
<div class="soft">Of the {one['left']} not noticed, judged by reading the code: {one['shows']} would show, {one['nothing']} change nothing a user could see, {one['left'] - one['shows'] - one['nothing']} are not settled.{untried}</div></div>
<div class="round"><strong>Round 2: {two['without'] + two['added']} of {two['n']:,} noticed</strong>
{bar(two['n'], [(BLUE, two['without'], "noticed by the other tests"), (AQUA, two['added'], "more by the tests added in #144"), (GRAY, two['left'], "not noticed")])}
<div class="soft">Gain from the added tests: {two['added'] / two['n']:.1%} (95% interval {lo:.1%} to {hi:.1%}). The faults not noticed have not been sorted; some would change nothing a user could see.</div></div>
</section></div></body></html>
"""


if __name__ == "__main__":
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(draw(counts(HERE)))
    print(f"wrote {OUT.relative_to(HERE.parent)}")
