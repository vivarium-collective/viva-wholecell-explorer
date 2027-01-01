"""Draw study 1's figure from the result files: python figure.py writes ../viz/shown_against_raw.html for round 1 and
../viz/shown_against_raw_round_2.html (and so on) for each later complete round. Run after grade.py.

One row for each kind of number: how many were compared with the raw data, how many differ, and how large the largest difference is.
The result files keep the size of a difference only where it is over the limit, so the others are shown as within the limit, not as zero.
"""
import html
import math
from pathlib import Path

from grade import HERE, results, rounds

OUT = HERE.parent / "viz"
COLOR = {"v2ecoli": "#257de0", "viva-mgen": "#f47230"}
LIMITS = {"counts-match-raw": "Counts", "continuous-values-match-raw": "Continuous values", "changes-shown-as-recorded": "Changes",
          "every-step-drawn": "Steps served for the charts"}
LOW, HIGH = -7, 0          # the axis, in powers of ten
STYLE = """
.fig { background: #fff; color: #191919; font: 14px/1.4 system-ui, sans-serif; padding: 16px; max-width: 900px; }
.fig h3 { font-size: 16px; margin: 0 0 2px; } .fig p { color: #555; margin: 0 0 10px; }
.fig .row { display: grid; grid-template-columns: 300px 1fr 190px; gap: 14px; align-items: center; min-height: 21px; }
.fig .group { font-weight: 600; margin: 14px 0 3px; } .fig .n { font-variant-numeric: tabular-nums; text-align: right; color: #555; }
.fig .off .n { color: #191919; font-weight: 600; } .fig .track { position: relative; height: 21px; background: linear-gradient(#e6e6e6, #e6e6e6) 0 50% / 100% 1px no-repeat; }
.fig .track b { position: absolute; top: 0; bottom: 0; width: 0; border-left: 1px dashed #767676; }
.fig .track i, .fig .key i { display: inline-block; width: 11px; height: 11px; border-radius: 50%; box-sizing: border-box; }
.fig .track i { position: absolute; top: 5px; margin-left: -5px; } .fig .axis { position: relative; height: 18px; color: #555; font-size: 12px; }
.fig .axis span { position: absolute; transform: translateX(-50%); white-space: nowrap; } .fig .key { display: flex; flex-wrap: wrap; gap: 4px 18px; margin: 6px 0 10px; }
.fig .key i { margin-right: 6px; } .fig .pages { margin: 4px 0 0; padding-left: 18px; } .fig .soft { color: #555; }
"""


def rows(here: Path) -> list:
    """(limit, model, quantity, compared, wrong, largest relative difference, largest difference among the examples kept), the recordings
    of a model together."""
    out = {}
    for d in results(here)["server"]:
        for c in d["checks"]:
            r = out.setdefault((c["limit"], d["model"], c["quantity"]), [0, 0, 0.0, 0.0])
            r[0] += c["compared"]
            r[1] += c["wrong"]
            r[2] = max(r[2], c["largest_relative_difference"])
            r[3] = max([r[3], *(abs(x["shown"] - x["raw"]) for x in c["examples"] if not isinstance(x["shown"], str))])
    return [(*k, *v) for k, v in out.items()]


def at(x: float) -> float:
    return 100 * (min(max(math.log10(x), LOW), HIGH) - LOW) / (HIGH - LOW)


def draw(table: list, got: dict, which: str = "") -> str:
    e = html.escape

    def row(r):
        _, model, quantity, n, wrong, size, _ = r
        color = COLOR[model]
        if wrong and size:
            mark, tip = f'<i style="left:{at(size):.1f}%;background:{color}"></i>', f"largest relative difference {size:.2g}"
        elif wrong:
            mark, tip = f'<span class="soft" style="position:absolute;left:{at(2e-6):.1f}%;background:#fff;padding:0 4px;color:{color}">recorded steps missing</span>', "steps missing, so no size"
        else:
            mark, tip = f'<i style="left:{at(1e-7) + 3:.1f}%;border:2px solid {color};background:#fff"></i>', "every value within the limit"
        return (f'<div class="row{" off" if wrong else ""}" title="{e(model)}, {e(quantity)}: {wrong:,} of {n:,} differ; {tip}"><span>{e(quantity)}</span>'
                f'<div class="track"><b style="left:{at(1e-6):.1f}%"></b>{mark}</div><span class="n">{wrong:,} of {n:,}</span></div>')

    groups = ""
    for limit, name in LIMITS.items():
        mine = sorted((r for r in table if r[0] == limit), key=lambda r: (r[1], not r[4], r[2]))
        groups += f'<div class="group">{name}</div>' + "".join(map(row, mine))
    ticks = "".join(f'<span style="left:{at(10.0 ** k):.1f}%">{t}</span>' for k, t in ((-6, "limit, 0.0001%"), (-4, "0.01%"), (-2, "1%"), (0, "100%")))
    wrong, n = sum(r[4] for r in table), sum(r[3] for r in table)
    zero = "; ".join(f"{r[2]} ({r[1]}), {r[6]:.1g}" for r in table if r[5] == 1)
    zero = f"<p>At 100%, one of the two numbers is zero and the other is not. The largest such differences among the examples kept: {e(zero)}.</p>" if zero else ""
    pages = "".join(f"<li><strong>{e(name)}:</strong> {e(got[k][1].split('; ')[0].split(' (')[0])}.</li>" for k, name in
                    (("page-matches-server", "Numbers on the pages"), ("every-step-drawn", "Charts, with the steps above"), ("units-and-basis-stated", "Units")))
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Shown against raw</title><style>body {{ margin: 0; background: #fff; }}{STYLE}</style></head><body><div class="fig">
<h3>{e(which)}{wrong:,} of {n:,} comparisons with the raw data differ</h3>
<p>Each row is one kind of number. A filled dot is the largest relative difference among the values that differ; a ring means that every value is within the limit
(whole numbers equal, others within one part in a million). The right column counts the values that differ. A series checked for its values and for its steps is compared twice.</p>
<div class="key">{"".join(f'<span><i style="background:{c}"></i>{m}</span>' for m, c in COLOR.items())}</div>
<div class="row"><span></span><div class="axis">{ticks}</div><span class="n">differ, of compared</span></div>
{groups}
{zero}
<div class="group">What the pages show</div><ul class="pages">{pages}</ul>
</div></body></html>
"""


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for n, here, version, got in rounds():
        if "pending" in {r for r, _ in got.values()}:
            continue
        out = OUT / ("shown_against_raw.html" if n == 1 else f"shown_against_raw_round_{n}.html")
        out.write_text(draw(rows(here), got, f"Round {n}, version {version}: "))
        print(f"wrote {out.relative_to(HERE.parent)}")
