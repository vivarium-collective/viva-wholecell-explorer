"""Comparing two models: any model with any model, or two builds (branches) of one (``compare.py``, and the
server's ``--compare-with``, ``/api/models`` and ``/api/compare``)."""
from __future__ import annotations

import json
import os
import urllib.parse
from pathlib import Path
from types import SimpleNamespace

import pytest

from viva_wholecell_explorer import catalog as catalog_mod
from viva_wholecell_explorer import checkout as checkout_mod
from viva_wholecell_explorer import compare


def _fake_checkout(root: Path, package: str) -> Path:
    """A folder the Explorer recognises as a checkout of the family whose package is ``package``."""
    (root / ".git").mkdir(parents=True)
    (root / package).mkdir()
    (root / package / "__init__.py").write_text("")
    return root


def _model(entries, reactions, monomers, tus, tfs, processes, family="fam"):
    """What compare reads of a server.Model: its views (index, regulation, catalog), code and build."""
    index = SimpleNamespace(entries=entries, reactions=reactions)
    reg = {"monomers": monomers, "tus": tus, "tfs": tfs}
    cat = {"processes": processes}
    return SimpleNamespace(index=index, regulation=lambda: reg, catalog=lambda: cat, identity=lambda: {},
                           code=lambda: {"name": "a-checkout", "branch": "a-branch", "commit": "0123456789abc"},
                           cache=Path("/builds/a-build"), family=family)


@pytest.fixture
def stubbed_lists(monkeypatch):
    """The front page's complex list and parameter counts, as plain functions of the fixture's views."""
    monkeypatch.setattr(catalog_mod, "complexes",
                        lambda index, reg, *a, **k: ([], [e for e in index.entries.values() if e["kind"] == "complex"],
                                                     [], {}))
    monkeypatch.setattr(catalog_mod, "param_counts",
                        lambda reg, cat, index=None: {"half_lives": len(reg["monomers"]), "settings": len(cat["processes"])})


def _fixture_model():
    entries = {"glc": {"kind": "metabolite", "in_model": True}, "gone": {"kind": "metabolite", "in_model": False},
               "P1": {"kind": "protein", "in_model": True}, "C1": {"kind": "complex", "in_model": True},
               "C2": {"kind": "complex", "in_model": True}, "unique:replisome": {"kind": "unique molecule", "in_model": True}}
    processes = {"fam-metabolism": {"label": "Metabolism", "process_class": "x.Metabolism"},
                 "decay": {"label": "decay", "class": "x.Decay"}}
    return _model(entries, {"R1": {}, "R2": {}, "R3": {}}, {"P1": {}, "P2": {}}, [{"id": "TU1"}], {"TF1": {}},
                  processes), entries, processes


def test_sizes_are_counted_as_the_front_page_counts_them(stubbed_lists):
    m, entries, processes = _fixture_model()
    got = compare.sizes(m)
    in_model = [e for e in entries.values() if e.get("in_model")]
    assert got["metabolites"] == sum(1 for e in in_model if e["kind"] in catalog_mod.METABOLITE_KINDS)
    assert got["complexes"] == sum(1 for e in entries.values() if e["kind"] == "complex")
    assert got["unique"] == sum(1 for k in entries if k.startswith("unique:"))
    assert got["proteins"] == len(m.regulation()["monomers"]) and got["tus"] == len(m.regulation()["tus"])
    assert got["reactions"] == len(m.index.reactions) and got["processes"] == len(processes)
    assert got["parameters"] == sum(catalog_mod.param_counts(m.regulation(), m.catalog()).values())
    assert set(got) == {k for k, _ in compare.SIZES}


def test_a_model_is_described_by_its_own_views_code_and_build(stubbed_lists):
    m, _, processes = _fixture_model()
    org = {"name": "Genus species", "short": "G. species", "strain": "X1"}
    supports = {"runs": True, "parca": False}
    d = compare.describe(m, "k", "a-model", supports, organism=org)
    assert d["organism"] == org and d["family"] == m.family
    assert d["checkout"] == m.code()["name"] and d["branch"] == m.code()["branch"]
    assert d["commit"] == m.code()["commit"][:9] and d["build"] == m.cache.name
    assert d["supports"] == {k: bool(supports.get(k)) for k, _ in compare.FEATURES}
    labels = [p["label"] for p in d["processes"]]
    assert sorted(labels, key=str.lower) == labels and len(labels) == len(processes)


def _described(name, labels, sizes, supports):
    return {"name": name, "sizes": sizes, "supports": supports,
            "processes": [{"name": f"{name}-{i}", "label": label, "class": None} for i, label in enumerate(labels)]}


def test_the_overview_lines_two_models_up():
    keys = [k for k, _ in compare.SIZES]
    a = _described("a", ["Metabolism", "allocator", "Translation"], {k: i for i, k in enumerate(keys)},
                   {k: i % 2 == 0 for i, (k, _) in enumerate(compare.FEATURES)})
    b = _described("b", ["metabolism", "ftsZ"], {k: 2 * i + 1 for i, k in enumerate(keys)},
                   {k: True for k, _ in compare.FEATURES})
    o = compare.overview(a, b)
    assert [r["key"] for r in o["sizes"]] == keys
    assert all(r["a"] == a["sizes"][r["key"]] and r["b"] == b["sizes"][r["key"]] for r in o["sizes"])
    assert all(r["a"] == a["supports"][r["key"]] and r["b"] == b["supports"][r["key"]] for r in o["features"])
    P = o["processes"]
    # by the name the pages show, whatever case and whatever each model's own key for it
    assert [(x["a"]["label"], x["b"]["label"]) for x in P["same_name"]] == [("Metabolism", "metabolism")]
    assert [p["label"] for p in P["a_only"]] == ["allocator", "Translation"]
    assert [p["label"] for p in P["b_only"]] == ["ftsZ"]


def test_two_builds_of_one_model_share_every_process():
    labels = ["Metabolism", "Translation"]
    sizes = {k: 1 for k, _ in compare.SIZES}
    feats = {k: True for k, _ in compare.FEATURES}
    o = compare.overview(_described("main", labels, sizes, feats), _described("branch", labels, sizes, feats))
    assert len(o["processes"]["same_name"]) == len(labels) and not o["processes"]["a_only"] and not o["processes"]["b_only"]


# ---- the server's side: a model given its checkout, the models to compare with, what each supports

def test_a_model_given_its_checkout_is_read_by_that_checkouts_code(tmp_path):
    from viva_wholecell_explorer.server import Model
    other = _fake_checkout(tmp_path / "other-model", checkout_mod.FAMILY_PACKAGES["mgen"])
    m = Model(tmp_path / "a-build", checkout=other)
    code = m.code()
    assert Path(code["checkout"]) == other.resolve() and code["name"] == other.name and code["other"]
    assert m.family == "mgen"


def test_models_to_compare_with_get_their_own_keys(tmp_path, monkeypatch):
    from viva_wholecell_explorer import server
    monkeypatch.setattr(server.Model, "warm", lambda self: None)       # no views built in the background
    other = _fake_checkout(tmp_path / "other-model", checkout_mod.FAMILY_PACKAGES["mgen"])
    models = server.Models(server.Model(tmp_path / "this-build"))
    k1 = models.add_compared(other, tmp_path / "build-1")
    k2 = models.add_compared(other, tmp_path / "build-1")
    name = checkout_mod.model_name(other)
    assert k1.startswith(f"{name}@") and k2 != k1 and k2.startswith(k1)
    assert list(models.compared) == [k1, k2] and models.compared[k1].checkout == other.resolve()


def test_each_family_says_what_the_explorer_can_show_for_it():
    from viva_wholecell_explorer import replays
    from viva_wholecell_explorer.server import _supports
    from viva_wholecell_explorer_builders import PARCA_LINEAGE
    for fam in list(checkout_mod.FAMILY_PACKAGES) + [None]:
        s = _supports(fam)
        assert s["runs"] == replays.can_record(fam)
        assert s["parca"] == s["pipeline"] == s["media"] == (fam in PARCA_LINEAGE)


def test_a_family_keeps_its_build_where_it_says(tmp_path):
    for fam, rel in checkout_mod.DEFAULT_BUILD.items():
        root = _fake_checkout(tmp_path / fam, checkout_mod.FAMILY_PACKAGES[fam])
        assert checkout_mod.default_build(root) == root.resolve() / rel
    no_default = [f for f in checkout_mod.FAMILY_PACKAGES if f not in checkout_mod.DEFAULT_BUILD]
    for fam in no_default:
        assert checkout_mod.default_build(_fake_checkout(tmp_path / f"x-{fam}", checkout_mod.FAMILY_PACKAGES[fam])) is None


# ---- end to end: v2ecoli compared with viva-mgen, each counted as its own front page counts it

MGEN = Path(os.environ["VIVA_MGEN_REPO"]).expanduser() if os.environ.get("VIVA_MGEN_REPO") else None


@pytest.mark.needs_model
@pytest.mark.skipif(MGEN is None, reason="set VIVA_MGEN_REPO to a viva-mgen checkout")
def test_v2ecoli_beside_viva_mgen(tmp_path):
    from viva_wholecell_explorer import conformance as cf
    try:
        repo = checkout_mod.default()
    except checkout_mod.NoCheckout:
        pytest.skip("no v2ecoli checkout")
    cache = Path(os.environ.get("V2ECOLI_CACHE_DIR") or repo / "out" / "cache")
    if checkout_mod.family_of(repo) != "v2ecoli" or not checkout_mod.has_build(cache, path=repo):
        pytest.skip("no v2ecoli checkout with its model build")
    with cf.explorer_server(repo, cache, index_dir=tmp_path / "idx",
                            extra_args=["--compare-with", MGEN]) as base:
        code, models = cf._get(base, "/api/models")
        assert code == 200 and len(models["compare"]) == 1
        key = models["compare"][0]["key"]
        code, d = cf._get(base, f"/api/compare?with={urllib.parse.quote(key)}")
        assert code == 200, d
        code, own = cf._get(base, "/api/catalog?kind=counts")
        assert all(r["a"] == own[r["key"]] for r in d["sizes"])     # this model: as its own front page counts
        # a matched protein's counterpart, and its page served from the other model
        code, prots = cf._get(base, f"/api/catalog?kind=proteins&vsmodel={urllib.parse.quote(key)}&f=vs_both&size=1")
        assert code == 200 and prots["summary"]["vs_both"] == d["matched"]["proteins"]["both"] > 0
        row = prots["rows"][0]
        code, vs = cf._get(base, f"/api/vs-entity?id={urllib.parse.quote(row['id'])}&with={urllib.parse.quote(key)}")
        assert code == 200 and vs["pair"]["id"] == row["vs_id"] and vs["pair"]["basis"] == row["vs_basis"]
        code, theirs_e = cf._get(base, f"/api/entity?id={urllib.parse.quote(row['vs_id'])}&model={urllib.parse.quote(key)}")
        assert code == 200 and theirs_e["id"] == row["vs_id"]
        code, mine_e = cf._get(base, f"/api/entity?id={urllib.parse.quote(row['vs_id'])}")
        assert code == 404                                          # not this model's: only through ?model=
        assert d["models"][1]["organism"]["short"] == models["compare"][0]["organism"]["short"]
    with cf.explorer_server(MGEN, MGEN / "datasets", index_dir=tmp_path / "idx-mgen") as base:
        code, theirs = cf._get(base, "/api/catalog?kind=counts")
    assert all(r["b"] == theirs[r["key"]] for r in d["sizes"])        # the other: as its own front page counts



LINEAGES = os.environ.get("V2ECOLI_LINEAGES_DIR")
TOTAL_RUN = os.environ.get("V2ECOLI_TOTAL_RUN")          # e.g. recorded:main_baseline_21gen_s0:5


@pytest.mark.needs_model
@pytest.mark.skipif(not (LINEAGES and TOTAL_RUN), reason="set V2ECOLI_LINEAGES_DIR and V2ECOLI_TOTAL_RUN (a generation)")
def test_a_proteins_total_is_its_models_own_protein_count(tmp_path):
    """The total over a protein's forms equals what v2ecoli's own monomer_counts listener records for it, tick
    for tick: the same quantity, built for any model from its own forms."""
    from viva_wholecell_explorer import conformance as cf
    try:
        repo = checkout_mod.default()
    except checkout_mod.NoCheckout:
        pytest.skip("no v2ecoli checkout")
    cache = Path(os.environ.get("V2ECOLI_CACHE_DIR") or repo / "out" / "cache")
    with cf.explorer_server(repo, cache, index_dir=tmp_path / "idx", extra_args=["--lineages-dir", LINEAGES]) as base:
        run = urllib.parse.quote(TOTAL_RUN)
        code, prots = cf._get(base, "/api/catalog?kind=proteins&size=500")
        assert code == 200
        checked = 0
        for row in prots["rows"]:
            code, expr = cf._get(base, f"/api/expression?id={urllib.parse.quote(row['id'])}&run={run}")
            mine = ((expr or {}).get("monomer") or {}).get("run") or {}
            if code != 200 or mine.get("first") is None:
                continue
            code, tot = cf._get(base, f"/api/protein-total?id={urllib.parse.quote(row['id'])}&run={run}")
            assert code == 200, row["id"]
            c = tot["count"]                                    # the listener's series is binned: its first,
            assert c[0] == pytest.approx(mine["first"]), row["id"]      # last and mean are exact
            assert c[-1] == pytest.approx(mine["last"]), row["id"]
            assert sum(c) / len(c) == pytest.approx(mine["mean"]), row["id"]
            checked += 1
            if checked >= 25:
                break
        assert checked
