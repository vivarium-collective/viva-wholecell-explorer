"""Comparing two models: any model with any model, or two builds (branches) of one (``compare.py``, and the
server's ``--compare-with``, ``/api/models`` and ``/api/compare``)."""
from __future__ import annotations

import importlib.util
import json
import os
import subprocess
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
        assert s["parca"] == s["media"] == (fam in PARCA_LINEAGE)
        own = importlib.util.find_spec(f"viva_wholecell_explorer_builders.{fam}.model_pipeline") is not None if fam else False
        assert s["pipeline"] == ((fam in PARCA_LINEAGE) or own)


def test_a_family_keeps_its_build_where_it_says(tmp_path):
    for fam, rel in checkout_mod.DEFAULT_BUILD.items():
        root = _fake_checkout(tmp_path / fam, checkout_mod.FAMILY_PACKAGES[fam])
        assert checkout_mod.default_build(root) == root.resolve() / rel
    no_default = [f for f in checkout_mod.FAMILY_PACKAGES if f not in checkout_mod.DEFAULT_BUILD]
    for fam in no_default:
        assert checkout_mod.default_build(_fake_checkout(tmp_path / f"x-{fam}", checkout_mod.FAMILY_PACKAGES[fam])) is None


# ---- end to end: v2ecoli compared with viva-mgen, each counted as its own front page counts it

MGEN = Path(os.environ["VIVA_MGEN_REPO"]).expanduser() if os.environ.get("VIVA_MGEN_REPO") else None


def _record_mgen(runs_dir):
    """A short recording of viva-mgen, by its own environment (its name), or None without one."""
    py = MGEN / ".venv" / "bin" / "python"
    if not py.exists():
        return None
    from viva_wholecell_explorer import ledger_mgen
    src = Path(ledger_mgen.__file__).resolve().parents[1]
    subprocess.run([str(py), "-W", "ignore", "-m", "viva_wholecell_explorer.ledger_mgen", "--cache", str(MGEN / "datasets"),
                    "--out", str(runs_dir / "mgen_run"), "--duration", "120"],
                   cwd=MGEN, env=dict(os.environ, PYTHONPATH=os.pathsep.join([str(MGEN), str(src)])),
                   check=True, capture_output=True)
    return "mgen_run"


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
    mgen_run = _record_mgen(tmp_path / "runs")
    with cf.explorer_server(repo, cache, runs_dir=tmp_path / "runs", index_dir=tmp_path / "idx",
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
        # what only the other model has: its own rows, with its own list's columns
        code, procs = cf._get(base, f"/api/catalog?kind=processes&vsmodel={urllib.parse.quote(key)}")
        only = procs["vs_only_other"]
        code, their_procs = cf._get(base, f"/api/catalog?kind=processes&model={urllib.parse.quote(key)}&size=1")
        assert only["table"]["columns"] == their_procs["columns"]
        assert {r["id"] for r in only["table"]["rows"]} == {x["id"] for x in only["items"]}
        # a parameter list both models have: each pair's value is the other model's own, as its list says
        k = urllib.parse.quote(key)
        code, mine_p = cf._get(base, f"/api/catalog?kind=parameters&sub=protein_half_life&vsmodel={k}&f=vs_both&size=500")
        code, their_p = cf._get(base, f"/api/catalog?kind=parameters&sub=protein_half_life&model={k}&size=500")
        theirs_v = {r["id"]: r["value"] for r in their_p["rows"]}
        assert mine_p["summary"]["vs_both"] > 0 and mine_p["rows"]
        assert all(r["vs_value"] == theirs_v[r["vs_id"]] for r in mine_p["rows"])
        assert mine_p["vs_only_other"]["n"] == their_p["total"] - len({r["vs_id"] for r in mine_p["rows"]})
        # a transcription unit of the other model on its own chromosome: its genes placed, its replichores
        code, their_tus = cf._get(base, f"/api/catalog?kind=tus&model={urllib.parse.quote(key)}&size=1")
        tid = their_tus["rows"][0]["id"]
        code, st = cf._get(base, f"/api/tu-structure?id={urllib.parse.quote(tid)}&model={urllib.parse.quote(key)}")
        assert code == 200 and st["genes"] and st["type"] and st["replichores"]
        assert all(st["from"] <= g["from"] < g["to"] <= st["to"] for g in st["genes"])
        assert all(abs(c) <= max(st["replichores"]) for c in (st["from"], st["to"]))
        # every request can be about the compared model: its own name, supported pages and parts
        code, own_meta = cf._get(base, "/api/meta")
        code, their_meta = cf._get(base, f"/api/meta?model={urllib.parse.quote(key)}")
        assert code == 200 and their_meta["model_name"] == models["compare"][0]["name"] != own_meta["model_name"]
        for meta, m in ((own_meta, d["models"][0]), (their_meta, d["models"][1])):      # what the comparison lists (FEATURES), as each says it
            assert m["supports"] == {k: meta["supports"][k] for k, _ in compare.FEATURES}
        assert [(r["a"], r["b"]) for r in d["features"] if r["key"] == "metabolism"] == [(True, False)]   # Escher maps
        assert their_meta["part_kinds"] and sum(their_meta["part_kinds"].values()) == d["models"][1]["sizes"]["processes"]
        assert d["models"][1]["organism"]["short"] == models["compare"][0]["organism"]["short"]
        # a card switched to a run of the other model asks about this model's molecule: answered for its
        # counterpart there (the run's own species), so each card's run switch switches the model
        if mgen_run is not None:
            code, got = cf._get(base, f"/api/run-molecule?id={urllib.parse.quote(row['id'])}&run={mgen_run}")
            assert code == 200, got
            assert {x["species"] for x in got["species"]} == {c["species"] for c in theirs_e["compartments"]}
            # its whole cell, as its builder declares it: every quantity found in its run, over the run
            from viva_wholecell_explorer.run_view import CellSeries
            from viva_wholecell_explorer_builders import whole_cell
            code, cell = cf._get(base, f"/api/cell?run={mgen_run}")
            assert code == 200, cell
            assert set(cell["series"]) == {q["key"] for q in CellSeries.quantities(whole_cell("mgen"))}
            assert all(len(v) == len(cell["time"]) and any(x is not None for x in v) for v in cell["series"].values())
            assert [p["title"] for p in cell["panels"]] == [p["title"] for p in whole_cell("mgen")["panels"]]
    with cf.explorer_server(MGEN, MGEN / "datasets", index_dir=tmp_path / "idx-mgen") as base:
        code, theirs = cf._get(base, "/api/catalog?kind=counts")
    assert all(r["b"] == theirs[r["key"]] for r in d["sizes"])        # the other: as its own front page counts

