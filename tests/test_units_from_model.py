"""Every unit on the pages is read from the model's own code: change or remove it there, and the pages follow."""
import sys
from pathlib import Path

import pytest

from viva_wholecell_explorer import builders, checkout, measurements, run_view, units
from viva_wholecell_explorer_builders import _units
from viva_wholecell_explorer_builders.mgen import units as described

COL = "listeners__growth__rate"
FREE = "listeners__dnaA_binding__free_DnaA_ATP_nM"


def _write(repo: Path, rate: str, free: str = "overwrite[float]"):
    """A stand-in model with one process that declares what it writes, as v2ecoli's do."""
    (repo / ".git").mkdir(parents=True, exist_ok=True)
    (repo / "v2ecoli" / "processes").mkdir(parents=True, exist_ok=True)
    (repo / "v2ecoli" / "__init__.py").write_text("")
    (repo / "v2ecoli" / "processes" / "__init__.py").write_text("")
    (repo / "v2ecoli" / "processes" / "grow.py").write_text(
        "class Grow:\n    def outputs(self):\n"
        f"        return {{'listeners': {{'growth': {{'rate': {{'_type': '{rate}', '_default': 0.0}}, 'plain': 'overwrite[float]'}},\n"
        f"                                'dnaA_binding': {{'free_DnaA_ATP_nM': '{free}'}}}}}}\n"
        "class Sized(Grow):\n    def outputs(self):\n"
        "        return {'listeners': {'sizes': {'mass': f'overwrite[array[{self.n_rows},float[uM]]]', 'bad': f'float[{self.what}]'}}}\n")


@pytest.fixture
def model(tmp_path, monkeypatch):
    repo = tmp_path / "model"
    _write(repo, "overwrite[array[float[mM]]]")
    monkeypatch.setattr(builders, "checkout_python", lambda r: Path(sys.executable))
    monkeypatch.setenv("PYTHONDONTWRITEBYTECODE", "1")     # its file is rewritten within a second, at the same length:
                                                           # Python would take its cached copy for the new one
    monkeypatch.setattr(builders, "INDEX_DIR", str(tmp_path / "index"))
    monkeypatch.setattr(units, "_READ", {})
    monkeypatch.setattr(checkout, "default", lambda: repo)
    return repo


def _again(repo, *a):
    _write(repo, *a)
    builders._HASHES.clear()                     # the code's fingerprint is kept for half a minute


def _shown(catalog=None):
    """The unit the Measurements page gives the column."""
    cat = catalog or {"processes": {}, "listener_fields": [{"listener": "growth", "column": COL, "array": False}]}
    return next(f["unit"] for a in measurements.measurements(cat, None)["areas"] for x in a["listeners"] for f in x["fields"])


def test_a_unit_changed_or_removed_in_the_model_changes_on_the_page(model):
    assert units.of(model)[COL] == "mM" and _shown() == "mM"
    assert units.sources(model)[COL] == "Grow, v2ecoli/processes/grow.py"
    _again(model, "overwrite[array[float[uM]]]")
    assert _shown() == "µM"
    _again(model, "overwrite[array[float]]")
    assert COL not in units.of(model) and _shown() == ""


def test_a_class_that_needs_its_set_up_still_says_its_units_and_nothing_made_up(model):
    got = units.view(model)
    assert got["units"]["listeners__sizes__mass"]["unit"] == "µM" and "listeners__sizes__bad" not in got["units"]
    assert got["unread"] == {}


def test_an_exception_ends_when_the_model_states_the_unit(model):
    """The eight columns of v2ecoli's issue #1109: used while the model is silent, spare once it is not."""
    got = units.view(model)
    assert got["exceptions"][FREE]["unit"] == "nM" and units.of(model)[FREE] == "nM"
    _again(model, "overwrite[float]", "overwrite[float[pM]]")
    got = units.view(model)
    assert FREE in got["spare"] and FREE not in got["exceptions"] and units.of(model)[FREE] == "pM"


def test_two_classes_that_disagree_give_no_unit():
    got = _units.view([("c", "mM", "A"), ("c", "uM", "B"), ("d", "uM", "A"), ("d", None, "B"), ("d", "µM", "C")], {}, {})
    assert got["units"] == {"d": {"unit": "µM", "from": "A"}} and "mM (A)" in got["unread"]["c"]


@pytest.mark.parametrize("declared, unit", [
    ("overwrite[array[float[mM]]]", "mM"), ("quantity[float,fg]", "fg"), ("quantity[array[float],mmol/L]", "mmol/L"),
    ("integer[nt]", "nt"), ("overwrite[float[g*s/L]]", "g*s/L"), ("overwrite[array[float]]", None), ("float", None),
    ("overwrite[array[integer]]", None), (None, None)])
def test_the_unit_in_a_declared_type(declared, unit):
    assert _units.type_unit(declared) == unit


def test_how_a_unit_is_written():
    assert [_units.written(u) for u in ("uM", "uM/s", "amino_acid/s", "g*s/L", "fg", "1/s", "unit")] == \
        ["µM", "µM/s", "aa/s", "g·s/L", "fg", "1/s", "unit"]


def test_a_unit_in_a_description():
    """viva-mgen's processes describe their outputs in words."""
    said = described.outputs_described("""Mass.

Inputs
------
mass : float
    Current mass (pg).

Outputs
-------
mass : float
    Dry-mass delta this interval (fg) — additive.
width, height : overwrite[float]
    Current size in nm, shrinking
    toward 0.
both : float
    Mass (fg) and volume (fL).
share : overwrite[float]   fraction (current snapshot)
growth : float
    Flux (raw units), in order.

Notes
-----
other : float
    Not an output (fg).""")
    assert {k: described.text_unit(v) for k, v in said.items()} == {
        "mass": "fg", "width": "nm", "height": "nm", "both": None, "share": None, "growth": None}


def test_a_panel_has_the_unit_its_quantities_share():
    spec = {"panels": [{"title": "a", "series": [{"key": "x", "label": "x", "column": "c1"}, {"key": "y", "label": "y", "column": "c2"}]},
                       {"title": "b", "series": [{"key": "z", "label": "z", "column": "c3"}, {"key": "w", "label": "w", "column": "c4"}]}],
            "extra": [{"key": "e", "label": "e", "column": "c1"}], "metabolism_map": {"flux_column": "c5"}}
    got = units.fill(spec, {"c1": "fg", "c2": "fg", "c3": "nm", "c5": "mmol/L/s"})
    assert [p["unit"] for p in got["panels"]] == ["fg", ""] and got["extra"][0]["unit"] == "fg"
    assert [x["label"] for x in got["panels"][1]["series"]] == ["z (nm)", "w"]
    assert got["metabolism_map"]["flux_unit"] == "mmol/L/s"
    assert "unit" not in spec["panels"][0] and "flux_unit" not in spec["metabolism_map"]      # the declaration is left alone


def test_a_model_that_cannot_be_read_gives_no_units(model, monkeypatch):
    def fail(*a, **k):
        raise builders.BuildFailed("no Python")
    monkeypatch.setattr(builders, "build_now", fail)
    assert units.of(model) == {} and _shown() == ""
    assert units.of(None) == {} and units.whole_cell("v2ecoli", model)["panels"][0]["unit"] == ""


def test_the_models_own_units_and_no_exception_outlives_its_reason():
    """With the real model: what the whole-cell charts need is stated. When this names a spare exception, the model
    has been corrected (v2ecoli's issue #1109): take those lines out of the family's ``units.EXCEPTIONS``."""
    repo = units.default_repo()
    if repo is None or checkout.family_of(repo) != "v2ecoli" or builders.checkout_python(repo) is None:
        pytest.skip("needs a v2ecoli checkout with its Python")
    got = units.view(repo)
    assert got["spare"] == [], f"no longer needed, remove from EXCEPTIONS: {got['spare']}"
    spec = units.whole_cell("v2ecoli", repo)
    shown = {x["key"]: x["unit"] for p in spec["panels"] for x in p["series"]}
    assert (shown["dry_mass"], shown["volume"], shown["ppgpp"], shown["elongation_rate"]) == ("fg", "fL", "µM", "aa/s")
    assert spec["metabolism_map"]["flux_unit"] == "mmol/L/s"
    assert run_view._column_unit("listeners__enzyme_kinetics__target_aa_conc") == "count"
