"""The figure agrees with the result files and is the one they give: python -m pytest test_figure.py"""
import json

import figure
from grade import rounds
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
    for n, here, version, got in rounds():
        page = figure.OUT / ("shown_against_raw.html" if n == 1 else f"shown_against_raw_round_{n}.html")
        if "pending" not in {r for r, _ in got.values()}:
            assert page.read_text() == figure.draw(figure.rows(here), got, f"Round {n}, version {version}: "), "run python figure.py"
