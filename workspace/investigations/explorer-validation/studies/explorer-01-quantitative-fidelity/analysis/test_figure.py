"""The figure agrees with the result files and is the one they give: python -m pytest test_figure.py"""
import json

import figure
import grade


def test_every_comparison_is_in_the_figure():
    n = wrong = 0
    for p in (grade.HERE / "results").glob("*.json"):
        for c in json.loads(p.read_text()).get("checks", []):
            n, wrong = n + c["compared"], wrong + c["wrong"]
            assert c["limit"] in figure.LIMITS
    table = figure.rows(grade.HERE)
    assert (sum(r[3] for r in table), sum(r[4] for r in table)) == (n, wrong)


def test_the_figure_on_the_page_is_drawn_from_these_results():
    assert figure.OUT.read_text() == figure.draw(figure.rows(grade.HERE), grade.grade(grade.HERE)), "run figure.py again"
