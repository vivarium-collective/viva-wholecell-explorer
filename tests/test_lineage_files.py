"""A lineage kept as one parquet file (not a folder's ``distilled.pq``) opens like a distilled lineage.

Two forms are read: columns named as the Explorer names recorded paths (``listeners__mass__dry_mass``),
read through a link to the file; and the same paths joined by dots (``listeners.mass.dry_mass``), read
through a copy with the dots made ``__``. A table of hand-named columns is not a lineage: nothing says
which recorded value each column is.
"""
from __future__ import annotations

import os
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import lineages, stores, workbench_runs

# per generation: ticks and its dry mass at birth; non-monotone so no value follows from another
GENS = {1: (3, 410.0), 2: (5, 380.0), 3: (2, 455.0)}


def _table(dry_col: str, clock: str) -> pa.Table:
    gen, t, m = [], [], []
    for g, (n, m0) in GENS.items():
        for i in range(n):                       # each generation's clock starts at 0
            gen.append(g), t.append(60.0 * i), m.append(m0 + 7.0 * i)
    return pa.table({"generation": gen, clock: t, dry_col: m})


@pytest.fixture
def folder(tmp_path):
    d = tmp_path / "distilled"
    d.mkdir()
    pq.write_table(_table("listeners__mass__dry_mass", "global_time"), d / "arm_a_s0_full.parquet")
    pq.write_table(_table("listeners.mass.dry_mass", "time"), d / "arm_b_s1.parquet")
    pq.write_table(pa.table({"generation": [1, 1], "global_time": [0.0, 60.0], "dry_mass": [1.0, 2.0]}),
                   d / "hand_named_ticks.parquet")
    (d / "grade.json").write_text("{}")
    return d


def test_only_files_of_recorded_paths_are_lineages(folder):
    assert [f.name for f in lineages.lineage_files_in(folder)] == ["arm_a_s0_full.parquet", "arm_b_s1.parquet"]


@pytest.mark.parametrize("name", ["arm_a_s0_full.parquet", "arm_b_s1.parquet"])
def test_a_lineage_file_opens_with_its_generations_and_values(folder, tmp_path, name):
    (lin,) = stores.readable_lineages(folder / name, tmp_path / "index", {})
    meta = lineages.lineage_meta(lin)
    assert meta["kept"] == "distilled" and meta["name"] == Path(name).stem
    assert [g["gen"] for g in meta["gens"]] == list(GENS)
    want = {g: m0 + 7.0 * (n - 1) for g, (n, m0) in GENS.items()}       # its last tick's dry mass
    assert {g["gen"]: g["final_dry_mass_fg"] for g in meta["gens"]} == want
    series = __import__("viva_wholecell_explorer.run_view", fromlist=["x"]).lineage_series(
        lin, "listeners__mass__dry_mass")
    assert len(series["values"]) == sum(n for n, _ in GENS.values())


def test_a_file_named_as_the_explorer_names_paths_is_linked_not_copied(folder, tmp_path):
    (lin,) = stores.readable_lineages(folder / "arm_a_s0_full.parquet", tmp_path / "index", {})
    assert os.path.islink(Path(lin) / "distilled.pq")


def test_removing_the_read_copy_leaves_the_file(folder, tmp_path):
    from viva_wholecell_explorer import housekeeping
    index = tmp_path / "index"
    src = folder / "arm_a_s0_full.parquet"
    (lin,) = stores.readable_lineages(src, index / "converted", {})
    before = src.read_bytes()
    src.rename(folder / "moved.parquet")            # the source is gone: its copy is tidied away
    removed = [Path(p) for p, _ in housekeeping.tidy(index)]
    assert Path(lin) in removed and not Path(lin).exists()
    assert (folder / "moved.parquet").read_bytes() == before


def test_a_study_run_whose_out_dir_holds_lineage_files_opens_them(folder, tmp_path, monkeypatch):
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [])
    monkeypatch.setattr(workbench_runs, "STORE_READER",
                        lambda p, rid: stores.readable_lineages(p, tmp_path / "index", {}))
    sd = tmp_path / "workspace" / "studies" / "st"
    sd.mkdir(parents=True)
    import yaml
    (sd / "study.yaml").write_text(yaml.safe_dump({"title": "st", "runs": [
        {"run_id": "group", "emitter": "parquet", "out_dir": str(folder)},
        {"run_id": "one", "emitter": {"kind": "parquet", "path": str(folder / "arm_b_s1.parquet")}}]}))
    workbench_runs._REG.clear()
    rows = {r["run_id"]: r for r in workbench_runs.workspace_runs(tmp_path)}
    assert rows["group"]["data"] == "opens" and len(rows["group"]["lineages"]) == 2
    (one,) = rows["one"]["lineages"]                 # a location naming one file opens that file only
    assert lineages.lineage_meta(one)["name"] == "arm_b_s1"
