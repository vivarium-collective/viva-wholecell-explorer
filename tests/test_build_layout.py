"""A run's per-gene records are read with another model build when the two builds lay out their genes, units,
proteins and factors the same way (regulation.layout_of), not only when they are the same file: a rebuild writes
a different file even from the same inputs. A reordering is never read as the same."""
from __future__ import annotations

import copy
import json
from types import SimpleNamespace

import pytest

from viva_wholecell_explorer import anomalies, ledger, regulation, server


def _reg():
    """A small regulation table: three units, four genes, three proteins, two factors, each with values."""
    return {
        "n_tu": 3, "n_cistron": 4, "n_monomer": 3,
        "tus": [{"id": f"TU-{k}[c]", "cistrons": [k], "half_life_min": 1.5 * (k + 1), "basal_prob": 0.01 * (k + 2)}
                for k in range(3)],
        "cistrons": [{"id": f"G{k}_RNA", "tus": [min(k, 2)], "mrna_pos": k, "rrna_pos": -1, "mature_pos": -1,
                      "half_life_min": 2.0 + k} for k in range(4)],
        "monomers": {f"P{k}": {"index": k, "id": f"P{k}[c]", "cistron": k, "half_life_min": 600.0 / (k + 1)}
                     for k in range(3)},
        "tfs": [{"index": k, "id": f"TF{k}", "bound_id": f"TF{k}-bound", "targets": [{"tu": k, "delta": 0.1 * k}]}
                for k in range(2)],
        "tf_parts": {"TF0": [[0, 2.0]]}, "attenuated": [1],
    }


def test_the_same_places_with_other_values_are_the_same_layout():
    a, b = _reg(), _reg()
    b["tus"][0]["half_life_min"] *= 3
    b["monomers"]["P1"]["half_life_min"] += 1
    b["tfs"][1]["targets"][0]["delta"] = -1
    assert regulation.layout_of(a) == regulation.layout_of(b)


@pytest.mark.parametrize("change", ["swap_units", "new_gene", "protein_moved", "factor_renamed", "attenuated"])
def test_anything_that_moves_or_renames_a_listed_thing_is_another_layout(change):
    a, b = _reg(), _reg()
    if change == "swap_units":
        b["tus"][0], b["tus"][1] = b["tus"][1], b["tus"][0]
    elif change == "new_gene":
        b["cistrons"].append(dict(b["cistrons"][-1], id="GNEW_RNA")); b["n_cistron"] += 1
    elif change == "protein_moved":
        b["monomers"]["P0"]["index"], b["monomers"]["P1"]["index"] = 1, 0
    elif change == "factor_renamed":
        b["tfs"][0]["id"] = "TF-OTHER"
    elif change == "attenuated":
        b["attenuated"] = [2]
    assert regulation.layout_of(a) != regulation.layout_of(b)


def _handler(sha, reg):
    return SimpleNamespace(index=SimpleNamespace(meta={"sim_data_sha256": sha}), regulation=lambda: reg)


def test_a_run_is_read_with_its_own_build_or_one_of_the_same_layout_only():
    reg = _reg()
    h = _handler("build-now", reg)
    run = lambda **m: SimpleNamespace(meta=m)                                    # noqa: E731
    same = server.Handler._same_layout
    assert same(h, run(sim_data_sha256="build-now"))
    assert same(h, run(sim_data_sha256="build-before", layout=regulation.layout_of(reg)))
    moved = copy.deepcopy(reg); moved["tus"].reverse()
    assert not same(h, run(sim_data_sha256="build-before", layout=regulation.layout_of(moved)))
    assert not same(h, run(sim_data_sha256="build-before")), "no layout kept: not known to be the same"


def test_the_rebuilt_warning_says_whether_the_per_gene_records_are_read():
    meta = {"cache_dir": "out/cache", "sim_data_sha256": "b" * 64, "seed": 0}
    read = anomalies.rebuilt_flag(meta, "a" * 64, "r", same_layout=True)
    hidden = anomalies.rebuilt_flag(meta, "a" * 64, "r", same_layout=False)
    text = lambda f: json.dumps(f)                                              # noqa: E731
    assert "records are read" in text(read) and "hidden" not in text(read)
    assert "records are hidden" in text(hidden)


def _run_dir(tmp_path, sha, **extra):
    d = tmp_path / "run"
    d.mkdir()
    (d / "meta.json").write_text(json.dumps({"sim_data_sha256": sha, "git_commit": "abc", **extra}), encoding="utf-8")
    return d


def test_backfill_takes_the_layout_from_the_runs_own_builds_kept_table(tmp_path):
    sha = "f" * 64
    views = tmp_path / "index" / "views"
    views.mkdir(parents=True)
    reg = _reg()
    (views / f"regulation_{sha[:16]}_aaaa_bbbb_v5.json").write_text(json.dumps(reg), encoding="utf-8")
    (views / f"regulation_{'0' * 16}_aaaa_bbbb_v5.json").write_text(json.dumps({**reg, "tus": reg["tus"][::-1]}),
                                                                     encoding="utf-8")   # another build's: not taken
    d = _run_dir(tmp_path, sha)
    got = ledger.backfill_layout(d, tmp_path / "index")
    meta = json.loads((d / "meta.json").read_text(encoding="utf-8"))
    assert meta["layout"] == regulation.layout_of(reg) == got["layout"] and not got["kept"]
    assert "own build" in meta["layout_from"]["how"]
    again = ledger.backfill_layout(d, tmp_path / "index")
    assert again["kept"], "a layout the run has is not replaced"


def test_backfill_writes_nothing_it_cannot_stand_behind(tmp_path):
    sha = "e" * 64
    views = tmp_path / "index" / "views"
    views.mkdir(parents=True)
    d = _run_dir(tmp_path, sha)
    with pytest.raises(SystemExit):                                  # no table of its build, no build given
        ledger.backfill_layout(d, tmp_path / "index")
    reg = _reg()
    (views / f"regulation_{sha[:16]}_a_b_v5.json").write_text(json.dumps(reg), encoding="utf-8")
    (views / f"regulation_{sha[:16]}_c_d_v5.json").write_text(json.dumps({**reg, "attenuated": [0]}), encoding="utf-8")
    with pytest.raises(SystemExit):                                  # its tables disagree
        ledger.backfill_layout(d, tmp_path / "index")
    assert "layout" not in json.loads((d / "meta.json").read_text(encoding="utf-8"))
