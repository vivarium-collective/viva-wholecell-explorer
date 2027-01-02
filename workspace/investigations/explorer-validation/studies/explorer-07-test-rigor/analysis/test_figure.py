"""The figure agrees with grade.py, and is the one these results give: python -m pytest test_figure.py"""
from pathlib import Path

import figure
import grade

HERE = Path(__file__).resolve().parent


def test_the_figures_counts_are_the_grades():
    c, said = figure.counts(HERE), {f["id"]: f for f in grade.findings(HERE, grade.grade(HERE) | grade.grade_round_2(HERE / "round2"))["findings"]}
    noticed = {k: sum(bool(f[2]) for f in v) for k, v in c["planted"].items()}
    for k, v in noticed.items():
        assert f"{k.replace('-', ' ')} {v} of {len(c['planted'][k])}" in said["round-1-planted-faults"]["evidence"]["observed"]
    assert f"noticed {sum(noticed.values())} of " in said["round-1-planted-faults"]["summary"]
    one, two = c["one"], c["two"]
    assert f"GitHub noticed {one['github']} and the v2ecoli tests {one['v2ecoli']} more" in said["round-1-random-faults"]["summary"]
    assert f" {one['left']} were not noticed" in said["round-1-random-faults"]["summary"]
    assert one["github"] + one["v2ecoli"] + one["browser"] + one["left"] == one["n"]
    assert f"{one['nothing']} change nothing a user could see, {one['shows']} would show" in said["round-1-random-faults"]["evidence"]["observed"]
    assert f"{two['added']} of {two['n']} (" in said["round-2-gain"]["summary"]
    assert f"Noticed without those tests: {two['without']} of {two['n']}" in said["round-2-gain"]["evidence"]["observed"]


def test_the_figure_on_the_page_is_drawn_from_these_results():
    assert figure.OUT.read_text() == figure.draw(figure.counts(HERE)), "run figure.py again"
