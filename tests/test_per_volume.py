"""A list's run figures per µm³ of cell (``catalog.per_volume``): each run's figures by its own run's recorded
volume -- Start at the start, End at the end, Net their difference, totals and means by the mean volume -- and
what is not an amount left as it is."""
from __future__ import annotations

import pytest

from viva_wholecell_explorer import catalog as catalog_mod

C = catalog_mod.col
COLS = [C("name", "Protein", "link"), C("start", "Start", "num", True), C("end", "End", "num", True),
        C("net", "Net", "signed", True), C("made", "Made", "num", True),
        dict(C("touched", "Species touched", "num", True), scales=False), C("by", "By", "clip", True),
        C("half_life", "Half-life", "num"),
        dict(C("vs_start", "v", "num", True), vs_of="start"), dict(C("vs_end", "v", "num", True), vs_of="end"),
        dict(C("vs_net", "v", "signed", True), vs_of="net"), dict(C("vs_made", "v", "num", True), vs_of="made")]
#: two runs' volumes (µm³), deliberately unlike each other and not in step
OWN = {"start": 0.37, "end": 0.81, "mean": 0.55}
OTHER = {"start": 1.9, "end": 3.4, "mean": 2.3}
#: this run's and the other run's figures, by row: (start, end, made); not in order of anything
ROWS = {"a": ((31, 12, 7), (400, 950, 66)), "b": ((5, 44, 0), (None, 17, 3)), "c": ((None, None, 2), (80, 61, None))}


def _built():
    rows = []
    for i, ((s, e, m), (vs, ve, vm)) in ROWS.items():
        rows.append({"id": i, "name": i, "start": s, "end": e, "net": e - s if None not in (s, e) else None, "made": m,
                     "touched": 9, "by": "x", "half_life": 4.0,
                     "vs_start": vs, "vs_end": ve, "vs_net": ve - vs if None not in (vs, ve) else None, "vs_made": vm})
    return COLS, rows, [], {}


def test_each_runs_figures_are_divided_by_its_own_runs_volume():
    cols, rows, _, summary = catalog_mod.per_volume(_built(), OWN, OTHER)
    got = {r["id"]: r for r in rows}
    for i, ((s, e, m), (vs, ve, vm)) in ROWS.items():
        r = got[i]
        for key, x, vol, at in (("start", s, OWN, "start"), ("end", e, OWN, "end"), ("made", m, OWN, "mean"),
                                ("vs_start", vs, OTHER, "start"), ("vs_end", ve, OTHER, "end"), ("vs_made", vm, OTHER, "mean")):
            assert r[key] == (None if x is None else pytest.approx(x / vol[at])), (i, key)
        # Net: End's density minus Start's, not Net over one volume
        assert r["net"] == (None if None in (s, e) else pytest.approx(e / OWN["end"] - s / OWN["start"]))
        assert r["vs_net"] == (None if None in (vs, ve) else pytest.approx(ve / OTHER["end"] - vs / OTHER["start"]))
    assert summary["per_volume"] == {"own": OWN, "other": OTHER}
    per = {c["key"] for c in cols if c.get("per")}
    assert per == {"start", "end", "net", "made", "vs_start", "vs_end", "vs_net", "vs_made"}


def test_what_is_not_an_amount_is_left_as_it_is():
    _, rows, _, _ = catalog_mod.per_volume(_built(), OWN, OTHER)
    before = {r["id"]: r for r in _built()[1]}
    for r in rows:
        assert all(r[k] == before[r["id"]][k] for k in ("touched", "by", "half_life", "name"))


def test_a_run_without_a_volume_keeps_its_figures_per_cell():
    built = _built()
    _, rows, _, _ = catalog_mod.per_volume(built, OWN, None)
    before = {r["id"]: r for r in built[1]}
    for r in rows:
        assert all(r[k] == before[r["id"]][k] for k in ("vs_start", "vs_end", "vs_net", "vs_made"))
        assert r["made"] == pytest.approx(before[r["id"]]["made"] / OWN["mean"])
    assert catalog_mod.per_volume(built, None, None) == built


def test_the_order_by_density_can_differ_from_the_order_by_count():
    """Two runs of unlike volume: sorted per µm³, the other run's column orders by its own densities."""
    _, rows, _, _ = catalog_mod.per_volume(_built(), OWN, OTHER)
    _, page = catalog_mod.query(rows, sort="vs_end", desc=True)
    vals = [r["vs_end"] for r in page if r["vs_end"] is not None]
    assert vals == sorted(vals, reverse=True) and len(vals) == sum(1 for _, (_, ve, _) in ROWS.values() if ve is not None)


def test_a_paired_column_is_scaled_as_its_partner_is():
    """The compared run's column (``overlay_model_run``) is what its partner is: a count of species, not
    divided by the volume, in either run."""
    mine = ([c for c in COLS if not c.get("vs_of")],
            [dict({k: v for k, v in r.items() if not k.startswith("vs_")}, vs_match=True, vs_ids=[r["id"]], vs=r["id"])
             for r in _built()[1]], [], {})
    theirs = (mine[0], [{k: v for k, v in r.items()} for r in _built()[1]], [], {})
    paired = catalog_mod.overlay_model_run(mine, theirs, "B", "runB")
    cols, rows, _, _ = catalog_mod.per_volume(paired, OWN, OTHER)
    assert "vs_touched" in [c["key"] for c in cols]
    assert not any(c.get("per") for c in cols if c["key"] in ("touched", "vs_touched"))
    assert all(r["vs_touched"] == r["touched"] for r in rows)        # the same figure, left as it is
