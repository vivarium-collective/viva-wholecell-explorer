"""Which molecules came out differently in two runs (behaviour.py)."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from viva_wholecell_explorer.behaviour import by_entity, compare, species_means


def test_only_molecules_both_runs_recorded_and_far_apart_are_marked():
    mine = {"A[c]": 300.0, "B[c]": 1.0, "C[c]": 100.0, "D[c]": 50.0, "ONLY_MINE[c]": 5.0}
    ref = {"A[c]": 100.0, "B[c]": 2.0, "C[c]": 120.0, "D[c]": 0.0}
    diff, n = compare(mine, ref)
    assert n == 4                                             # recorded by both
    assert set(diff) == {"A[c]", "D[c]"}                      # x3; and 50 vs none
    assert "B[c]" not in diff                                 # 1 -> 2 is not a difference
    ents = by_entity(diff)
    assert ents["A"] == ["A[c]: mean 300 here vs 100 (×3)"] and "none in the compared run" in ents["D"][0]


def test_species_means_from_a_full_history_and_from_a_distilled_run():
    full = SimpleNamespace(_bulk=np.array([[1, 3], [10, 30]]), bulk_ids=["A[c]", "B[c]"])
    assert species_means(full) == {"A[c]": 2.0, "B[c]": 20.0}
    distilled = SimpleNamespace(_bulk=None, bulk_ids=[], column_of={"A[c]": "a_count"},
                                bulk_counts=lambda s: np.array([4, 6]) if s == "A[c]" else None)
    assert species_means(distilled) == {"A[c]": 5.0}


def test_seed_sets_mark_only_what_stands_out_from_the_seeds_own_spread():
    from viva_wholecell_explorer.behaviour import by_entity_sets, compare_sets
    mine = [{"A[c]": 300.0, "B[c]": 300.0}, {"A[c]": 310.0, "B[c]": 40.0}, {"A[c]": 290.0, "B[c]": 900.0}]
    ref = [{"A[c]": 100.0, "B[c]": 100.0}, {"A[c]": 105.0, "B[c]": 20.0}, {"A[c]": 95.0, "B[c]": 210.0}]
    diff, n = compare_sets(mine, ref)
    assert n == 2
    assert set(diff) == {"A[c]"}                      # B differs 3-fold on average, but the seeds scatter more
    line = by_entity_sets(diff)["A"][0]
    assert "± 10 (3 seeds)" in line and "± 5 (3 seeds)" in line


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
