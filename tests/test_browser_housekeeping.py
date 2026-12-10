"""The Explorer's derived copies of runs that are gone are deleted; nothing else is."""
from __future__ import annotations

import json
import os
import time

import pytest
from pathlib import Path

from viva_wholecell_explorer import behaviour, housekeeping, stores
from viva_wholecell_explorer.recorded import RecordedRun


def _old(p: Path):
    t = time.time() - housekeeping.STALE_TEMP_S - 60
    os.utime(p, (t, t))


def test_copies_of_sources_that_are_gone_are_removed_and_the_rest_kept(tmp_path):
    idx = tmp_path / "browser"
    conv = idx / "converted"
    live_src, gone_src = tmp_path / "live.zarr", tmp_path / "gone.zarr"
    live_src.mkdir()
    for name, src in (("live_1", live_src), ("gone_1", gone_src)):
        lin = conv / name / "history" / "experiment_id=e" / "variant=0" / "lineage_seed=0"
        lin.mkdir(parents=True)
        (lin / stores._STAMP).write_text(json.dumps({"source": str(src), "mtime": 1.0}))
        _old(conv / name)
    (conv / ".converting_crashed").mkdir()
    _old(conv / ".converting_crashed")
    (conv / ".converting_running").mkdir()                    # a conversion going on now

    rec = idx / "recorded"
    for name, lineage in (("kept_g1", tmp_path), ("gone_g1", tmp_path / "nope")):
        (rec / name).mkdir(parents=True)
        (rec / name / "source.json").write_text(json.dumps({"lineage": str(lineage)}))
    (rec / "kept_g1" / "bulk_counts.npy").write_bytes(b"x" * 10)   # the superseded int32 copy
    (rec / "unstamped_g1").mkdir()                                  # no stamp: left alone

    means = idx / "means"
    means.mkdir()
    (means / "a_v1.json").write_text(json.dumps({"source": str(tmp_path / "nope")}))
    (means / "b_v1.json").write_text(json.dumps({"source": str(tmp_path)}))

    removed = {p.relative_to(idx).as_posix() for p, _ in housekeeping.tidy(idx)}
    assert removed == {"converted/gone_1/history/experiment_id=e/variant=0/lineage_seed=0", "converted/gone_1",
                       "converted/.converting_crashed", "recorded/kept_g1/bulk_counts.npy", "recorded/gone_g1",
                       "means/a_v1.json"}
    assert (conv / "live_1").is_dir() and (conv / ".converting_running").is_dir()
    assert (rec / "kept_g1" / "source.json").exists() and (rec / "unstamped_g1").is_dir()
    assert housekeeping.tidy(idx) == []                                 # nothing left to do


def _lineage(root: Path, counts):
    import pyarrow as pa
    import pyarrow.parquet as pq
    d = root / "history" / "experiment_id=x" / "variant=0" / "lineage_seed=0" / "generation=1" / "agent_id=0"
    d.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table({"global_time": [0.0, 1.0], "bulk__id": [["A[c]"]] * 2,
                             "bulk__count": [[c] for c in counts]}), d / "0.pq")
    return d.parent.parent


def test_a_lineage_rewritten_under_the_same_name_shows_its_new_counts(tmp_path, monkeypatch):
    # workflow output records nothing that tells a re-run from an edit (integrity.run_signature):
    # data rewritten in place is refused until the re-run is accepted with --forget; then the
    # derived copy follows the new output, not the old one
    from viva_wholecell_explorer import integrity
    monkeypatch.setattr(integrity, "ROOT", tmp_path / "fingerprints")
    lin = _lineage(tmp_path / "out" / "x", [5, 6])
    assert RecordedRun(lin, 1, tmp_path / "derived").species("A[c]")["count"] == [5, 6]
    time.sleep(0.01)
    lin = _lineage(tmp_path / "out" / "x", [50, 60])
    os.utime(next(lin.rglob("0.pq")), (time.time() + 5, time.time() + 5))
    with pytest.raises(integrity.ChangedOutput):
        RecordedRun(lin, 1, tmp_path / "derived")
    integrity.forget(lin)
    assert RecordedRun(lin, 1, tmp_path / "derived").species("A[c]")["count"] == [50, 60]


def test_a_lineage_average_is_kept_on_disk_until_the_lineage_changes(tmp_path, monkeypatch):
    calls = []
    real = behaviour.lineage_species_means
    monkeypatch.setattr(behaviour, "lineage_species_means", lambda x: calls.append(x) or real(x))
    lin = _lineage(tmp_path / "out" / "x", [4, 6])
    store = tmp_path / "means"
    assert behaviour.lineage_species_means_saved(lin, 1.0, store) == {"A[c]": 5.0}
    assert behaviour.lineage_species_means_saved(lin, 1.0, store) == {"A[c]": 5.0}
    assert len(calls) == 1                                    # the second read came from disk
    behaviour.lineage_species_means_saved(lin, 2.0, store)
    assert len(calls) == 2                                    # changed since: read again


def test_only_the_newest_baseline_reference_per_model_is_kept(tmp_path):
    for i, name in enumerate(["baseline_output_aaaa_c1_v1.json", "baseline_output_aaaa_c2_v1.json",
                              "baseline_output_bbbb_c1_v1.json"]):
        f = tmp_path / name
        f.write_text("{}")
        os.utime(f, (time.time() - 100 + i, time.time() - 100 + i))
    removed = {p.name for p, _ in housekeeping.tidy(tmp_path)}
    assert removed == {"baseline_output_aaaa_c1_v1.json"}
    assert {p.name for p in tmp_path.glob("baseline_output_*")} == {"baseline_output_aaaa_c2_v1.json",
                                                                    "baseline_output_bbbb_c1_v1.json"}
