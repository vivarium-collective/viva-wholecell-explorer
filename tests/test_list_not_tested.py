"""A list beside a saved comparison of variants says when nothing was tested, and the downloaded list says why a q is
empty and how many replicates each side has. Made-up counts, through the real statistics (comparisons.compute)."""
from __future__ import annotations

import csv
import io
from types import SimpleNamespace as NS

import pytest

from viva_wholecell_explorer import catalog, comparisons, server

UP, SAME, RARE = "UP[c]", "SAME[c]", "RARE[c]"


def _result(sizes: dict, design=None, values=None):
    """``sizes``: variant -> replicates. UP is four times higher in every variant but the first."""
    names = list(sizes)
    read = lambda x: (values or {}).get(x["run"]) or {                       # noqa: E731
        UP: (100 if x["run"].startswith(names[0]) else 400) + int(x["run"][-1]), SAME: 50 + int(x["run"][-1]), RARE: 0.5}
    return comparisons.compute({"name": "c", "groups": [{"name": g, "samples": [{"run": f"{g}{i}"} for i in range(n)]} for g, n in sizes.items()],
                                "design": design or {"preset": "reference", "reference": names[0]}}, read)


def _list(res, **kw):
    built = ([catalog.col("name", "Name")], [{"id": "UP"}, {"id": "SAME"}, {"id": "RARE"}, {"id": "ELSEWHERE"}], [], {"total": 4})
    cols, rows, filters, summary = catalog.overlay_comparison(built, res, **kw)
    return {c["key"]: c for c in cols}, {r["id"]: r for r in rows}, [f["key"] for f in filters], summary


def test_one_replicate_per_variant_is_said_to_be_not_tested():
    cols, rows, filters, summary = _list(_result({"wt": 1, "ko": 1}))
    assert summary["cmpg_untested"] == "one replicate per variant" and "cmpg" not in filters
    assert cols["cmpg0_q"]["help"].endswith("not tested: one replicate per variant")
    assert rows["UP"]["cmpg0_lfc"] == pytest.approx(2, abs=0.05) and rows["UP"]["cmpg0_q"] is None      # the change itself stays


def test_a_tested_comparison_keeps_its_number_and_its_filter():
    for sizes in ({"wt": 3, "ko": 3}, {"wt": 2, "ko": 1}):                  # one side alone with replicates can be tested
        cols, _, filters, summary = _list(_result(sizes))
        assert "cmpg_untested" not in summary and "cmpg" in filters
        assert cols["cmpg0_q"]["help"].endswith("empty when not tested")


def test_nothing_significant_is_still_a_number():
    same = {f"{g}{i}": {UP: 100 + i, SAME: 50 + i} for g in ("wt", "ko") for i in range(3)}
    _, _, filters, summary = _list(_result({"wt": 3, "ko": 3}, values=same))
    assert summary["cmpg_called"] == 0 and "cmpg_untested" not in summary and "cmpg" in filters


def test_replicates_that_left_nothing_to_test_are_not_called_one_replicate():
    rare = {f"{g}{i}": {RARE: 0.5, SAME: 0.25} for g in ("wt", "ko") for i in range(3)}
    _, _, filters, summary = _list(_result({"wt": 3, "ko": 3}, values=rare))
    assert summary["cmpg_untested"] == "no molecule could be tested" and "cmpg" not in filters


def test_one_side_with_replicates_is_not_called_one_replicate():
    vals = {x: {RARE: 0.5} for x in ("wt0", "wt1", "ko0")}
    assert _list(_result({"wt": 2, "ko": 1}, values=vals))[3]["cmpg_untested"] == "no molecule could be tested"


def test_the_page_has_no_extra_columns_and_the_download_does():
    res = _result({"wt": 3, "ko": 2})
    cols, rows, _, _ = _list(res)
    assert set(cols) == {"name", "cmpg0_lfc", "cmpg0_q"} and "cmpg0_status" not in rows["UP"]
    cols, rows, _, _ = _list(res, export=True)
    assert list(cols) == ["name", "cmpg0_lfc", "cmpg0_q", "cmpg0_n", "cmpg0_status"]
    assert (cols["cmpg0_n"]["label"], cols["cmpg0_status"]["label"]) == ("n ko vs wt", "status ko vs wt")
    assert (rows["UP"]["cmpg0_n"], rows["UP"]["cmpg0_status"]) == ("2 vs 3", "tested")      # as the contrast is named
    assert rows["RARE"]["cmpg0_status"] == "too rare" and "cmpg0_status" not in rows["ELSEWHERE"]


def test_the_replicates_are_those_that_recorded_the_molecule():
    vals = {f"{g}{i}": {UP: 100 + i, **({SAME: 50 + i} if (g, i) != ("ko", 0) else {})} for g in ("wt", "ko") for i in range(3)}
    _, rows, _, _ = _list(_result({"wt": 3, "ko": 3}, values=vals), export=True)
    assert rows["UP"]["cmpg0_n"] == "3 vs 3" and rows["SAME"]["cmpg0_n"] == "2 vs 3"


def test_a_trend_names_each_variants_replicates():
    res = _result({"low": 2, "mid": 1, "high": 3}, {"preset": "trend", "order": ["low", "mid", "high"]})
    _, rows, _, _ = _list(res, export=True)
    assert rows["UP"]["cmpg0_n"] == "low: 2, mid: 1, high: 3"


@pytest.mark.parametrize("sizes, n, status", [({"wt": 1, "ko": 1}, "1 vs 1", "not tested"), ({"wt": 2, "ko": 2}, "2 vs 2", "tested")])
def test_the_downloaded_list_carries_them(monkeypatch, sizes, n, status):
    res, out = _result(sizes), io.BytesIO()
    monkeypatch.setattr(server.comparison_routes, "store", lambda: NS(get=lambda name: {}))
    monkeypatch.setattr(server.comparison_routes, "results", lambda h, spec: res)
    h = object.__new__(server.Handler)
    built = ([catalog.col("name", "Name")], [{"id": "UP", "name": "up"}], [], {})
    h.__dict__.update(index=None, wfile=out, _catalog=lambda qs: ({"run": "r"}, 200), _recorded_for=lambda qs: (None, None),
                      _catalog_rows=lambda kind, qs: (built, "r"), _per_volume=lambda qs, b, run: b,
                      send_response=lambda s: None, send_header=lambda *a: None, end_headers=lambda: None)
    h._catalog_csv({"kind": "proteins", "comparison": "c"})
    (row,) = csv.DictReader(io.StringIO(out.getvalue().decode()))
    assert (row["n ko vs wt"], row["status ko vs wt"]) == (n, status) and (row["q ko vs wt"] == "") is (status != "tested")
