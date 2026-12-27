"""Model families: a checkout says which model it holds (its package folder), the builders are told,
and the viewer copes with a model build that keeps no starting state. No model needed."""
import os
import sys
from pathlib import Path

from viva_wholecell_explorer import builders, checkout
from viva_wholecell_explorer.name_index import NameIndex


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


def test_a_family_uses_its_own_builder_only_where_it_has_one():
    from viva_wholecell_explorer_builders import VIEWS, view_module
    assert view_module("process_catalog", "vecoli") == "viva_wholecell_explorer_builders.vecoli.process_catalog"
    assert view_module("name_index", "vecoli") == VIEWS["name_index"][0]          # shared: same ParCa lineage
    for view in VIEWS:
        assert view_module(view, "v2ecoli") == VIEWS[view][0]


class _Stub:
    """Stands in for a vivarium-core process: its declared ports schema."""
    def __init__(self, schema):
        self._schema = schema

    def ports_schema(self):
        return self._schema


def test_vecoli_listener_fields_follow_the_ports_wiring():
    """A process's listener fields come from its declared ports schema, followed through its wiring
    into ``listeners``: nested fields joined by __, arrays told apart, other ports ignored."""
    import numpy as np
    from viva_wholecell_explorer_builders.vecoli.process_catalog import _writes
    stub = _Stub({
        "listeners": {"mass": {"cell_mass": {"_default": 0.0, "_emit": True},
                               "per_compartment": {"_default": np.zeros(3), "_emit": True}},
                      "rnap_data": {"counts": {"inner": {"_default": [1, 2], "_updater": "set"}}}},
        "bulk": {"_default": np.zeros(5)},
        "own_listener": {"tally": {"_default": 0}},
    })
    topology = {"listeners": ("listeners",), "bulk": ("bulk",), "own_listener": ("listeners", "special")}
    names, fields, rows = _writes(stub, topology)
    assert names == ["mass", "rnap_data", "special"]
    got = {r["column"]: r["array"] for r in rows}
    assert got == {"listeners__mass__cell_mass": False, "listeners__mass__per_compartment": True,
                   "listeners__rnap_data__counts__inner": True, "listeners__special__tally": False}
    assert fields["mass"] == ["listeners__mass__cell_mass", "listeners__mass__per_compartment"]


def test_a_recording_uses_the_models_own_recorder(tmp_path):
    """Recording a new run of a model starts that model's recorder, in its checkout's environment:
    v2ecoli's ledger, or vivarium-core's (ledger_vecoli) for a vEcoli checkout. A family without a
    recorder refuses, saying so, rather than start another model's."""
    import pytest
    from viva_wholecell_explorer.replays import RECORDERS, can_record, record_command
    for fam, pkg in checkout.FAMILY_PACKAGES.items():
        d = _repo(tmp_path, pkg)
        (d / ".venv" / "bin").mkdir(parents=True)
        os.symlink(sys.executable, d / ".venv" / "bin" / "python")
        if not can_record(fam):
            assert fam not in RECORDERS
            with pytest.raises(ValueError, match="cannot be recorded"):
                record_command(d, tmp_path / "cache", tmp_path / "out" / f"run_{fam}", 120.0, 3)
            continue
        cmd = record_command(d, tmp_path / "cache", tmp_path / "out" / f"run_{fam}", 120.0, 3)
        assert cmd[cmd.index("-m") + 1] == RECORDERS[fam]
        assert cmd[0] == str(d / ".venv" / "bin" / "python")
        assert cmd[cmd.index("--seed") + 1] == "3" and cmd[cmd.index("--duration") + 1] == "120.0"
        if fam == "vecoli":
            assert cmd[cmd.index("--repo") + 1] == str(d.resolve())


def test_the_environment_names_a_checkout_under_the_new_or_the_earlier_name(tmp_path, monkeypatch):
    """VIVA_WHOLECELL_EXPLORER_MODEL_REPO names the checkout; the package's earlier name for it
    (VIVA_ECOLI_EXPLORER_MODEL_REPO) still works, and the new one wins when both are set."""
    (tmp_path / "new").mkdir()
    (tmp_path / "old").mkdir()
    new, old = _repo(tmp_path / "new", "v2ecoli"), _repo(tmp_path / "old", "v2ecoli")
    monkeypatch.setattr(checkout, "_DEFAULT", None)
    monkeypatch.delenv(checkout.ENV, raising=False)
    monkeypatch.setenv(checkout.LEGACY_ENV, str(old))
    assert checkout.env_repo() == str(old) and checkout.default() == old.resolve()
    monkeypatch.setattr(checkout, "_DEFAULT", None)
    monkeypatch.setenv(checkout.ENV, str(new))
    assert checkout.env_repo() == str(new) and checkout.default() == new.resolve()


def test_a_family_without_a_build_file_is_built_from_its_whole_folder(tmp_path):
    """The E. coli models' build is one file (simData.cPickle); viva-mgen's is the folder of datasets it
    reads, every file in it. A build is there when all of its files are."""
    data = tmp_path / "datasets"
    data.mkdir()
    names = ["genes.csv", "network.xml", "complexes.json"]
    for n in names:
        (data / n).write_text(n)
    (data / ".hidden").write_text("not part of the build")
    mgen = _repo(tmp_path, checkout.FAMILY_PACKAGES["mgen"])
    assert [f.name for f in checkout.build_files(data, mgen)] == sorted(names)
    assert checkout.has_build(data, mgen)
    v2 = _repo(tmp_path, "v2ecoli")
    assert [f.name for f in checkout.build_files(data, v2)] == [checkout.BUILD_FILE["v2ecoli"]]
    assert not checkout.has_build(data, v2)                      # no simData.cPickle there
    assert not checkout.has_build(tmp_path / "empty_or_missing", mgen)


def test_a_family_outside_the_parca_lineage_gets_only_the_views_it_builds():
    """vEcoli shares v2ecoli's builders where it has none of its own; a family outside that lineage
    never falls back to them (they would read a ParCa build it does not have): it says it has no such view."""
    import pytest
    from viva_wholecell_explorer_builders import NotProvided, PARCA_LINEAGE, VIEWS, view_module
    assert "mgen" not in PARCA_LINEAGE
    for view in VIEWS:
        own = f"viva_wholecell_explorer_builders.mgen.{view}"
        try:
            got = view_module(view, "mgen")
        except NotProvided:
            continue
        assert got == own, (view, got)
    with pytest.raises(NotProvided):
        view_module("cache_check", "mgen")
    assert view_module("model_facts", "vecoli") == VIEWS["model_facts"][0]


def test_the_page_gets_a_models_identity_or_nothing():
    """The page names the model's organism, draws its logo and links its database from the model's own
    identity view; a model without one gives nothing, never another model's."""
    from viva_wholecell_explorer import server
    keys = ("organism", "logo_svg", "cell_icon", "database", "examples")

    class Model:
        def __init__(self, got):
            self.got = got

        def identity(self):
            return self.got

    given = {"organism": {"name": "Genus species", "short": "G. species"}, "logo_svg": "<svg/>",
             "database": None, "examples": [["x", "X"]], "extra": "not for the page"}
    assert server._identity_of(Model(given)) == {k: given.get(k) for k in keys}
    assert server._identity_of(Model({})) == {k: None for k in keys}
    assert server._identity_of(None) == {k: None for k in keys}


def test_the_e_coli_models_identity_names_e_coli_and_links_ecocyc():
    from viva_wholecell_explorer_builders.v2ecoli import model_identity
    got = model_identity.build()
    assert got["organism"]["name"] == "Escherichia coli" and got["database"]["name"] == "EcoCyc"
    assert got["logo_svg"].startswith("<svg") and got["examples"]


def test_the_page_is_told_what_a_model_supports(tmp_path, monkeypatch):
    """Runs where the family has a recorder; media and ParCa's tables only for the ParCa lineage; the model
    pipeline for the ParCa lineage (ParCa's) and for a family that builds its own (model_pipeline); the
    whole-cell page for a family that declares its panels (whole_cell); the Metabolism page's maps for one that
    declares maps of its metabolism and whose runs can be opened, its network of all reactions for every family (its
    name index lists them). The page hides what is not supported."""
    import importlib.util
    from viva_wholecell_explorer import server
    from viva_wholecell_explorer.replays import can_record
    from viva_wholecell_explorer_builders import PARCA_LINEAGE, whole_cell
    for fam, pkg in checkout.FAMILY_PACKAGES.items():
        (tmp_path / fam).mkdir()
        monkeypatch.setattr(checkout, "_DEFAULT", _repo(tmp_path / fam, pkg))
        parca = fam in PARCA_LINEAGE
        own = importlib.util.find_spec(f"viva_wholecell_explorer_builders.{fam}.model_pipeline") is not None
        assert server._supports() == {"runs": can_record(fam), "pipeline": parca or own, "media": parca, "parca": parca,
                                      "cell": whole_cell(fam) is not None, "replays": parca,
                                      "genome": bool(((whole_cell(fam) or {}).get("chromosome") or {}).get("origin")),
                                      "metabolism": bool((whole_cell(fam) or {}).get("metabolism_map")) and can_record(fam),
                                      "network": True}, fam
    # the families differ: the ParCa lineage's pages are not every family's
    assert {f in PARCA_LINEAGE for f in checkout.FAMILY_PACKAGES} == {True, False}


def test_each_family_has_its_own_longest_recording():
    """A recording's length is capped per model: the E. coli models' 4 h, a light model's longer, so a
    whole viva-mgen cell cycle can be recorded."""
    from viva_wholecell_explorer.replays import RECORD_MAX_DEFAULT_S, RECORD_MAX_S, record_max_s
    for fam in checkout.FAMILY_PACKAGES:
        assert record_max_s(fam) == RECORD_MAX_S.get(fam, RECORD_MAX_DEFAULT_S)
    assert record_max_s("mgen") > record_max_s("v2ecoli") == RECORD_MAX_DEFAULT_S


def test_each_whole_cell_declaration_names_each_quantity_once_and_where_it_is_read():
    """A family's whole-cell panels (``whole_cell``): every quantity a key of its own, a label, and either a
    recorded column or a unique molecule the ledger counts; a family of the ParCa lineage without its own
    reads v2ecoli's."""
    from viva_wholecell_explorer.run_view import CellSeries
    from viva_wholecell_explorer_builders import PARCA_LINEAGE, whole_cell
    for fam in checkout.FAMILY_PACKAGES:
        spec = whole_cell(fam)
        if spec is None:
            assert fam not in PARCA_LINEAGE, fam
            continue
        qs = CellSeries.quantities(spec)
        keys = [q["key"] for q in qs]
        assert qs and len(keys) == len(set(keys)), fam
        assert all(q.get("label") and bool(q.get("column")) != bool(q.get("unique")) for q in qs), fam
        assert all(p.get("title") and p["series"] for p in spec["panels"]), fam
