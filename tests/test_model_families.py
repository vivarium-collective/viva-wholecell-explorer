"""Model families: a checkout says which model it holds (its package folder), the builders are told,
and the viewer copes with a model build that keeps no starting state. No model needed."""
import os
import sys
from pathlib import Path

from viva_ecoli_explorer import builders, checkout
from viva_ecoli_explorer.name_index import NameIndex


def _repo(root: Path, package: "str | None", git=True) -> Path:
    d = root / f"repo_{package}_{git}"
    d.mkdir()
    if git:
        (d / ".git").mkdir()
    if package:
        (d / package).mkdir()
        (d / package / "__init__.py").write_text("")
    return d


def test_a_checkout_says_which_model_family_it_holds(tmp_path):
    for fam, pkg in checkout.FAMILY_PACKAGES.items():
        d = _repo(tmp_path, pkg)
        assert checkout.family_of(d) == fam and checkout.package_of(d) == pkg and checkout.is_checkout(d)
    assert checkout.family_of(_repo(tmp_path, "something_else")) is None
    assert checkout.family_of(_repo(tmp_path, "ecoli", git=False)) is None      # not a checkout without git
    assert not checkout.is_checkout(_repo(tmp_path, None))


def test_the_builders_are_told_a_checkouts_family(tmp_path, monkeypatch):
    monkeypatch.setattr(builders, "staged", lambda index_dir: tmp_path / "staged")
    monkeypatch.setattr(builders, "source_ref", lambda repo: None)
    for fam, pkg in checkout.FAMILY_PACKAGES.items():
        d = _repo(tmp_path, pkg)
        (d / ".venv" / "bin").mkdir(parents=True)
        os.symlink(sys.executable, d / ".venv" / "bin" / "python")
        cmd, _ = builders.command("name_index", tmp_path / "cache", d, tmp_path / "out.json", tmp_path / "idx")
        said = cmd[cmd.index("--family") + 1] if "--family" in cmd else "v2ecoli"     # the builders' default
        assert said == fam, (fam, cmd)


def _entry(name, total):
    return {"name": name, "short": name, "kind": "protein", "in_model": True, "in_medium": False,
            "n_reactions": 0, "total_count": total, "compartments": [], "medium_mM": None,
            "texts": [["name", name]]}


def test_search_works_when_starting_counts_are_unknown():
    """A model build that keeps no starting state (vEcoli's) has unknown counts (None): search still
    ranks, and puts a molecule with a known positive count before one with an unknown count."""
    idx = NameIndex(entries={"A": _entry("thing alpha", None), "B": _entry("thing beta", 7),
                             "C": _entry("thing gamma", 0)})
    got = [r["id"] for r in idx.search("thing", 10)]
    assert set(got) == {"A", "B", "C"} and got[0] == "B"


def test_the_explorer_is_named_after_the_model_it_reads(tmp_path, monkeypatch):
    for fam, pkg in checkout.FAMILY_PACKAGES.items():
        d = _repo(tmp_path, pkg)
        assert checkout.model_name(d) == checkout.FAMILY_NAMES[fam]
    assert checkout.model_name(_repo(tmp_path, "something_else")) == checkout.PACKAGE   # no family: the default
