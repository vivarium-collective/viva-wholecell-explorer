"""Which molecules came out differently in two runs (behaviour.py)."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from viva_wholecell_explorer.behaviour import by_entity, compare_samples, species_means


def test_one_run_a_side_is_not_tested_and_shows_only_what_is_far_apart():
    mine = {"A[c]": 300.0, "B[c]": 1.0, "C[c]": 100.0, "D[c]": 50.0, "ONLY_MINE[c]": 5.0}
    ref = {"A[c]": 100.0, "B[c]": 2.0, "C[c]": 120.0, "D[c]": 0.0}
    res = compare_samples([mine], [ref])
    assert res["compared"] == len(set(mine) & set(ref))       # recorded by both
    assert not res["tested"] and "not tested" in res["methods"]
    assert set(res["species"]) == {"A[c]", "D[c]"}            # far apart; and present vs none
    assert "B[c]" not in res["species"]                       # 1 -> 2 is not a difference
    assert res["species"]["D[c]"]["how"] == "on/off"
    ents = by_entity(res)
    assert ents["A"][0].startswith(f"A[c]: mean {mine['A[c]']:.0f} vs {ref['A[c]']:.0f} (reference); fold change {mine['A[c]'] / ref['A[c]']:.2g}")
    assert "not tested" in ents["A"][0] and "absent in the reference" in ents["D"][0]


def test_species_means_from_a_full_history_and_from_a_distilled_run():
    full = SimpleNamespace(_bulk=np.array([[1, 3], [10, 30]]), bulk_ids=["A[c]", "B[c]"])
    assert species_means(full) == {"A[c]": 2.0, "B[c]": 20.0}
    distilled = SimpleNamespace(_bulk=None, bulk_ids=[], column_of={"A[c]": "a_count"},
                                bulk_counts=lambda s: np.array([4, 6]) if s == "A[c]" else None)
    assert species_means(distilled) == {"A[c]": 5.0}


#: per-seed averages, three seeds a side, in no order: A is steadily ~3x higher; B differs 3-fold on average but
#: its seeds scatter more than that; C is the same on both sides; the rest give the test its variance prior
MINE = [{"A[c]": 300.0, "B[c]": 300.0, "C[c]": 52.0}, {"A[c]": 310.0, "B[c]": 40.0, "C[c]": 47.0},
        {"A[c]": 290.0, "B[c]": 900.0, "C[c]": 55.0}]
REF = [{"A[c]": 100.0, "B[c]": 100.0, "C[c]": 50.0}, {"A[c]": 105.0, "B[c]": 20.0, "C[c]": 53.0},
       {"A[c]": 95.0, "B[c]": 210.0, "C[c]": 46.0}]
_rng = np.random.default_rng(1213)
for _i in range(40):
    _base = float(_rng.lognormal(4, 1.5))
    for _d in MINE + REF:
        _d[f"X{_i}[c]"] = _base * float(np.exp(_rng.normal(0, 0.1)))


def test_seed_sets_are_tested_and_mark_only_what_stands_out_from_the_seeds_own_spread():
    res = compare_samples(MINE, REF)
    assert res["tested"] and "moderated t" in res["methods"] and "Benjamini-Hochberg" in res["methods"]
    assert "A[c]" in res["species"] and "B[c]" not in res["species"] and "C[c]" not in res["species"]
    a = res["species"]["A[c]"]
    assert a["how"] == "tested" and a["q"] < 0.05 and a["ci"][0] < a["fold"] < a["ci"][1]
    line = by_entity(res)["A"][0]
    assert f"({len(MINE)} seeds)" in line and "q = " in line and "95% CI" in line


def test_one_seed_against_several_borrows_the_variance_of_the_side_with_seeds():
    res = compare_samples(MINE[:1], REF)
    assert res["tested"] and f"n = 1 (this run) vs {len(REF)} (reference)" in res["methods"]


def test_a_whole_distilled_lineage_is_averaged_per_generation(tmp_path):
    import json
    import pyarrow as pa
    import pyarrow.parquet as pq
    from viva_wholecell_explorer.behaviour import lineage_species_means
    d = tmp_path / "lin"
    d.mkdir()
    pq.write_table(pa.table({"global_time": [0.0, 60.0, 0.0, 60.0, 0.0], "generation": [1, 1, 2, 2, 2],
                             "agent_id": ["0", "0", "00", "00", "01"], "x_count": [10.0, 30.0, 100.0, 100.0, 999.0]}),
                   d / "distilled.pq")
    (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"x_count": "X[c]"}}))
    (d / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": "lin", "seed": 0},
        "gens": [{"gen": 1, "agent_id": "0", "divided": True}, {"gen": 2, "agent_id": "00", "divided": True}]}))
    assert lineage_species_means(d) == {"X[c]": 60.0}  # (20 + 100) / 2; the sibling cell is not counted


def _two_generations(d, divided):
    """A distilled lineage of two generations (means 20 and 100), ``divided`` saying what is known of each."""
    import json
    import pyarrow as pa
    import pyarrow.parquet as pq
    d.mkdir(exist_ok=True)
    if not (d / "distilled.pq").exists():
        pq.write_table(pa.table({"global_time": [0.0, 60.0, 0.0], "generation": [1, 1, 2], "agent_id": ["0", "0", "00"],
                                 "x_count": [10.0, 30.0, 100.0]}), d / "distilled.pq")
        (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"x_count": "X[c]"}}))
    (d / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": "lin", "seed": 0},
        "gens": [{"gen": g, "agent_id": "0" * g, "divided": v} for g, v in zip((1, 2), divided)]}))
    return d


def test_a_generation_cut_off_before_division_is_not_averaged(tmp_path):
    from viva_wholecell_explorer.behaviour import lineage_species_means, lineage_value
    d = _two_generations(tmp_path / "lin", (True, False))
    assert lineage_species_means(d) == {"X[c]": 20.0}
    assert "1 incomplete generation excluded" in lineage_value([d])
    d = _two_generations(d, (True, True))
    assert lineage_species_means(d) == {"X[c]": 60.0} and "excluded" not in lineage_value([d])


def test_a_lineage_with_no_complete_generation_is_still_compared_and_the_methods_say_so(tmp_path):
    from viva_wholecell_explorer.behaviour import lineage_species_means, lineage_value
    d = _two_generations(tmp_path / "lin", (False, False))
    assert lineage_species_means(d) == {"X[c]": 60.0}
    assert "1 lineage with no complete generation" in lineage_value([d]) and "excluded" not in lineage_value([d])


def test_a_saved_average_is_read_again_once_the_last_generation_is_known_to_have_divided(tmp_path):
    from viva_wholecell_explorer.behaviour import lineage_species_means_saved
    store = tmp_path / "means"
    d = _two_generations(tmp_path / "lin", (True, False))
    assert lineage_species_means_saved(d, 1.0, store) == {"X[c]": 20.0}
    _two_generations(d, (True, True))                        # the summary is written; the data did not change
    assert lineage_species_means_saved(d, 1.0, store) == {"X[c]": 60.0}
