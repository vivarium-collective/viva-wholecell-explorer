"""Which molecules Compare with and Multiseed mark (behaviour.py): the ones Compare variants shows as different."""
from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import comparison_routes as routes
from viva_wholecell_explorer import comparisons as cmp_mod
from viva_wholecell_explorer.behaviour import how, marks

#: per-seed values, three seeds a side: A is steadily ~3x higher here; B differs 3-fold on average but its seeds
#: scatter more than that; GONE is absent here; the rest do not differ
HERE = [{"A[c]": 300.0, "B[c]": 300.0, "GONE[c]": 0.0, "RARE[c]": 0.5}, {"A[c]": 310.0, "B[c]": 40.0, "GONE[c]": 0.0, "RARE[c]": 0.1},
        {"A[c]": 290.0, "B[c]": 900.0, "GONE[c]": 0.0, "RARE[c]": 0.4}]
THERE = [{"A[c]": 100.0, "B[c]": 100.0, "GONE[c]": 50.0, "RARE[c]": 1.1}, {"A[c]": 105.0, "B[c]": 20.0, "GONE[c]": 55.0, "RARE[c]": 1.3},
         {"A[c]": 95.0, "B[c]": 210.0, "GONE[c]": 46.0, "RARE[c]": 1.2}]
_rng = np.random.default_rng(1213)
for _i in range(40):
    _base = float(_rng.lognormal(4, 1.5)) + 5
    for _d in HERE + THERE:
        _d[f"X{_i}[c]"] = _base * float(np.exp(_rng.normal(0, 0.1)))


def _compare(here, there):
    vals = {f"here{i}": d for i, d in enumerate(here)} | {f"there{i}": d for i, d in enumerate(there)}
    spec = {"name": "t", "groups": [{"name": "here", "samples": [{"run": f"here{i}"} for i in range(len(here))]},
                                    {"name": "there", "samples": [{"run": f"there{i}"} for i in range(len(there))]}],
            "design": {"preset": "reference", "reference": "there"}}
    return cmp_mod.compute(spec, lambda x: vals[x["run"]])


def _marked(res):
    return {e for e, m in marks(res).items() if m["differs"]}


@pytest.mark.parametrize("n_here, n_there", [(3, 3), (1, 3), (3, 1), (1, 1)])
def test_the_molecules_marked_are_the_ones_compare_variants_shows(n_here, n_there):
    res = _compare(HERE[:n_here], THERE[:n_there])
    shown = {res["molecules"][i].split("[")[0] for i in res["heat"]["rows"]}         # the heatmap's rows
    listed = {m.split("[")[0] for m, d in zip(res["molecules"], res["differs"][0]) if d}
    assert _marked(res) == shown == listed and {"A", "GONE"} <= shown and "RARE" not in shown
    called = {m.split("[")[0] for m, c in zip(res["molecules"], res["call"][0]) if c}
    assert called <= shown and (called == shown or n_here == 1 or n_there == 1)


def test_the_words_say_how_a_molecule_differs_and_why_another_does_not():
    m = marks(_compare(HERE, THERE))
    a = m["A"]["lines"][0]
    assert m["A"]["tested"] and not marks(_compare(HERE[:1], THERE[:1]))["A"]["tested"]      # drawn as untested
    assert a.startswith("A[c]: mean 300 vs 100 counts per cell (reference); log2 fold change +1.58 (95% CI ") and "q = " in a
    assert "◆ absent here" in m["GONE"]["lines"][0]
    assert (m["A"]["up"], m["A"]["one"]) == (True, False) and (m["GONE"]["up"], m["GONE"]["one"]) == (False, True)
    assert not m["B"]["differs"] and "q = " in m["B"]["lines"][0]
    assert not m["RARE"]["differs"] and "below the minimum abundance (2)" in m["RARE"]["lines"][0]


def test_one_replicate_a_side_is_said_to_be_untested():
    res = _compare(HERE[:1], THERE[:1])
    assert "mean count over the run." in res["methods"]                        # single runs: no generations to average
    assert how(res).startswith("Mean count over the run; n = 1 vs 1, not tested: at least 2-fold apart")
    assert "n = 3 vs 3; moderated t-test, q < 0.05" in how(_compare(HERE, THERE))
    assert not res["contrasts"][0]["tested"] and "not tested" in marks(res)["A"]["lines"][0]
    far = {m for m, l in zip(res["molecules"], res["lfc"][0]) if abs(l) >= 1 and m != "RARE[c]"}
    assert _marked(res) == {m.split("[")[0] for m in far}


def test_a_molecule_only_a_single_replicate_has_is_marked_untested():
    here = [dict(HERE[0], NEW=30.0)]
    line = marks(_compare(here, [dict(d, NEW=0.0) for d in THERE]))["NEW"]
    assert line["differs"] and not line["tested"] and "◇ absent in the reference" in line["lines"][0] and "not tested (one replicate)" in line["lines"][0]


def test_a_gene_symbol_finds_its_protein():
    index = SimpleNamespace(entries={"A": {"gene": {"symbol": "aaaA"}}})
    m = marks(_compare(HERE, THERE), index)
    assert m["gene:aaaa"] == m["A"] and m["A"]["differs"]


VOL = "listeners__mass__volume"


def _lineage(d, divided=(True, True), volume=True, means=(20.0, 100.0)):
    """A distilled lineage of two generations, ``divided`` saying what is known of each."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    d.mkdir(parents=True, exist_ok=True)
    if not (d / "distilled.pq").exists():
        cols = {"global_time": [0.0, 60.0, 0.0], "generation": [1, 1, 2], "agent_id": ["0", "0", "00"],
                "x_count": [means[0] - 10, means[0] + 10, means[1]]}
        pq.write_table(pa.table(dict(cols, **({VOL: [2.0, 2.0, 2.0]} if volume else {}))), d / "distilled.pq")
        (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"x_count": "X[c]"}}))
    (d / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": d.name, "seed": 0},
        "gens": [{"gen": g, "agent_id": "0" * g, "divided": v} for g, v in zip((1, 2), divided)]}))
    return d


def _sides(*lineages):
    return {"groups": [{"name": n, "samples": [{"lineage": str(p)} if not isinstance(p, str) else {"run": p}]}
                       for n, p in zip(("here", "there"), lineages)]}


def test_the_sides_are_compared_with_compare_variants_defaults(tmp_path, monkeypatch):
    monkeypatch.setattr(routes, "_volume", lambda h, lin: (VOL, "fL"))
    a, b = _lineage(tmp_path / "a"), _lineage(tmp_path / "b")
    spec = routes.side_spec(None, _sides(a, b))
    plain = cmp_mod.normalize({**spec, "stats": None, "value": None})
    assert spec["stats"] == plain["stats"] and spec["design"]["reference"] == "there"
    assert spec["value"] == dict(plain["value"], per="um3")                      # concentrations, complete generations
    monkeypatch.setattr(routes, "_run_decl", lambda h, run: (VOL, "fL"))
    from viva_wholecell_explorer import samples
    monkeypatch.setattr(samples, "run_volume", lambda run, vol: np.ones(3) if run.name == "kept" else None)
    h = SimpleNamespace(_run=lambda q: SimpleNamespace(name=q["run"]))
    assert routes.side_spec(h, _sides(a, "kept"))["value"]["per"] == "um3"          # a single run that kept its volume
    assert routes.side_spec(h, _sides(a, "without"))["value"]["per"] == "cell"
    assert routes.side_spec(None, _sides(a, _lineage(tmp_path / "c", volume=False)))["value"]["per"] == "cell"
    cut = _lineage(tmp_path / "d", divided=(None, None))
    assert routes.side_spec(None, _sides(a, cut))["value"]["incomplete"] is True    # a side with no complete one


def test_values_are_kept_on_disk_until_the_lineage_or_its_complete_generations_change(tmp_path, monkeypatch):
    from viva_wholecell_explorer import samples
    monkeypatch.setattr(routes, "_volume", lambda h, lin: None)
    h = SimpleNamespace(models=SimpleNamespace(default=SimpleNamespace(index_dir=str(tmp_path / "index"))))
    calls, real = [], samples.lineage_values
    monkeypatch.setattr(samples, "lineage_values", lambda *a: calls.append(a) or real(*a))
    x, s = {"lineage": str(_lineage(tmp_path / "lin", divided=(True, None)))}, samples.settings(None)
    assert routes._lineage_values(h, x, s)[0] == routes._lineage_values(h, x, s)[0] == {"X[c]": 20.0} and len(calls) == 1
    _lineage(tmp_path / "lin", divided=(True, True))         # the summary is written; the data files did not change
    assert routes._lineage_values(h, x, s)[0] == {"X[c]": 60.0} and len(calls) == 2
    assert routes._lineage_values(h, x, samples.settings({"at": "division"}))[0] == {"X[c]": 65.0}     # its own file


def test_a_side_with_one_complete_lineage_is_compared_over_complete_generations(tmp_path, monkeypatch):
    monkeypatch.setattr(routes, "_volume", lambda h, lin: (VOL, "fL"))
    sides = _sides(_lineage(tmp_path / "a"), _lineage(tmp_path / "b"))
    sides["groups"][0]["samples"].append({"lineage": str(_lineage(tmp_path / "cut", divided=(None, None)))})
    assert routes.side_spec(None, sides)["value"] == routes.side_spec(None, _sides(tmp_path / "a", tmp_path / "b"))["value"]
