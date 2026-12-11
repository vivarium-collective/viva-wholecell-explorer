"""A model installed as a package in an environment (as the workbench installs v2ecoli, viva-mgen, and vEcoli
under v2ecoli's vecoli composite) is read as a checkout is: ``checkout.installed_root`` makes a folder that
links to the installed package and names the Python it runs with, and every reader takes that folder.

Also what an installed model's runs need: a run's copy of its model's build is that model's (by content),
the build a run kept beside its output is found, and a distilled table whose clock is "time" reads.
"""
from __future__ import annotations

import json
import os
import stat
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import builders, checkout
from viva_wholecell_explorer_builders import FAMILIES, FAMILY_INFO


def _site(tmp_path, package):
    """An environment's site folder with ``package`` installed in it, and a Python that finds it there."""
    site = tmp_path / "site"
    (site / package).mkdir(parents=True)
    (site / package / "__init__.py").write_text("")
    py = tmp_path / "python"
    # no site-packages (-S): it finds only what the test installed, whatever the test's own environment has
    py.write_text(f"#!/bin/sh\nPYTHONPATH={site} exec {sys.executable} -S \"$@\"\n")
    py.chmod(py.stat().st_mode | stat.S_IEXEC)
    return site, py


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_an_installed_package_is_read_as_its_family(tmp_path, family):
    package = FAMILIES[family]
    site, py = _site(tmp_path, package)
    root = checkout.installed_root(package, py, tmp_path / "index")
    assert checkout.family_of(root) == family and checkout.is_checkout(root) and checkout.is_installed(root)
    assert (root / package).resolve() == (site / package).resolve()          # the installed code, not a copy
    assert builders.checkout_python(root) == py                              # run with its environment's Python
    assert builders.source_ref(root) is None                                 # no git of its own: no links
    assert checkout.model_name(root) == FAMILY_INFO[family]["name"]
    # where its build is by default: inside the installed package if the family ships it there, else beside
    # the source the package is installed from (here neither exists: the first place is named)
    places = ([root / FAMILY_INFO[family]["installed_build"]] if FAMILY_INFO[family].get("installed_build") else []) \
        + ([site / FAMILY_INFO[family]["build"]] if FAMILY_INFO[family].get("build") else [])
    assert checkout.default_build(root) == (places[0] if places else None)
    # named the way the command line and a workspace name it
    assert checkout.resolve(f"package:{package}@{py}", tmp_path / "index") == root


@pytest.mark.parametrize("family", sorted(f for f, i in FAMILY_INFO.items() if i.get("build")))
def test_an_editable_installs_build_is_found_beside_its_source(tmp_path, family):
    """An editable install (pip install -e) runs the package from its source tree, which keeps the build
    where a checkout of the model does: found there when the package itself carries none."""
    package = FAMILIES[family]
    site, py = _site(tmp_path, package)
    (site / FAMILY_INFO[family]["build"]).mkdir(parents=True)
    root = checkout.installed_root(package, py, tmp_path / "index")
    assert checkout.default_build(root) == site / FAMILY_INFO[family]["build"]


def test_a_package_no_builders_read_or_not_installed_is_refused(tmp_path):
    site, py = _site(tmp_path, "some_other_model")
    with pytest.raises(checkout.NoCheckout, match="no builders read"):
        checkout.installed_root("some_other_model", py, tmp_path / "index")
    package = next(iter(FAMILIES.values()))
    with pytest.raises(checkout.NoCheckout, match="not installed"):
        checkout.installed_root(package, py, tmp_path / "index")             # this Python does not have it


def test_a_reinstalled_package_is_followed(tmp_path):
    package = next(iter(FAMILIES.values()))
    site, py = _site(tmp_path, package)
    root = checkout.installed_root(package, py, tmp_path / "index")
    moved = tmp_path / "site2"
    (site).rename(moved)
    py.write_text(f"#!/bin/sh\nPYTHONPATH={moved} exec {sys.executable} -S \"$@\"\n")
    again = checkout.installed_root(package, py, tmp_path / "index")
    assert again == root and (root / package).resolve() == (moved / package).resolve()


def test_a_runs_copy_of_a_compared_models_build_is_that_models(tmp_path):
    from viva_wholecell_explorer import server
    name = next(i["build_file"] for i in FAMILY_INFO.values() if i.get("build_file"))
    build, copy, other = tmp_path / "kb", tmp_path / "run" / "parca" / "kb", tmp_path / "elsewhere"
    for d, body in ((build, b"the fitted model"), (copy, b"the fitted model"), (other, b"another fit!!!!!")):
        d.mkdir(parents=True)
        (d / name).write_bytes(body)                 # the same size, so only the content tells them apart
    model = SimpleNamespace(cache=build.resolve(), checkout=None)
    assert server._same_build(copy.resolve(), model)
    assert not server._same_build(other.resolve(), model)


def test_the_build_a_run_kept_beside_its_output_is_found(tmp_path):
    from viva_wholecell_explorer.lineages import kept_build
    name = next(i["build_file"] for i in FAMILY_INFO.values() if i.get("build_file"))
    run = tmp_path / "run"
    run.mkdir()
    assert kept_build(run) is None                    # kept none
    (run / "parca" / "kb").mkdir(parents=True)
    (run / "parca" / "kb" / name).write_bytes(b"x")
    assert kept_build(run) == str((run / "parca" / "kb").resolve())
    (run / "variant" / "kb").mkdir(parents=True)
    (run / "variant" / "kb" / name).write_bytes(b"y")
    assert kept_build(run) is None                    # two kept: which one it ran is not known, so none


def test_a_distilled_table_whose_clock_is_time_reads_as_one_named_global_time(tmp_path):
    """A study's own distilled table (vEcoli's runs, distilled by the study) names its clock ``time`` and keeps
    no agent_id. It reads exactly as the same table with the runner's ``global_time`` does: the same
    generations, times and values, none dropped or filled."""
    from viva_wholecell_explorer.lineages import lineage_meta
    from viva_wholecell_explorer.run_view import lineage_series
    gens = [1, 1, 1, 2, 2]
    times = [0.0, 1.0, 2.0, 2.0, 3.0]
    vals = [5.0, 3.0, 4.0, 9.0, None]                # not monotone, with a gap
    got = {}
    for clock in ("global_time", "time"):
        lin = tmp_path / clock
        lin.mkdir()
        pq.write_table(pa.table({clock: times, "generation": pa.array(gens, pa.int32()),
                                 "listeners__mass__dry_mass": pa.array(vals, pa.float64())}), lin / "distilled.pq")
        meta = lineage_meta(lin)
        got[clock] = ([g["gen"] for g in meta["gens"]], lineage_series(lin, "listeners__mass__dry_mass"))
    (gens_a, a), (gens_b, b) = got["global_time"], got["time"]
    assert gens_a == gens_b == sorted(set(gens))
    assert a["time"] == b["time"] and a["values"] == b["values"]
    assert sorted(x for x in b["values"] if x is not None) == sorted(x for x in vals if x is not None)
    assert b["values"].count(None) == vals.count(None)
