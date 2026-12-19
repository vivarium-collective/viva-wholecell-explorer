"""Which ParCa the Explorer's model comes from (viva_wholecell_explorer.parca_source): the shipped fixture,
or a fresh ParCa run (a full v2ecoli-parca build with its default options, kept in any folder), and
whether main's ParCa inputs have moved on since. Read from what the cache records: build_cache.py's
cache_version.json and the provenance sidecar v2ecoli-parca writes."""
from __future__ import annotations

import json

import pytest

from viva_wholecell_explorer import parca_source as ps

import parca_inputs as pi      # the tests' own inputs check (tests/parca_inputs.py)


def _cache(root, path, provenance=None, name="cache", build_params=None):
    d = root / name
    d.mkdir(parents=True)
    entry = {"layer": "chassis", "path": str(path),
             "provenance": provenance or {"available": False, "reason": "no sidecar"}}
    (d / "cache_version.json").write_text(json.dumps({"derived_from": [entry], "build_params": build_params or {}}))
    return d


def _sidecar(commit, dirty=False, **build):
    """The shape v2ecoli-parca writes (run_provenance.chassis_provenance), with its default options."""
    b = {"mode": "full", "new_genes": "off", "bundle_manifest": "", "bundle_overrides": [],
         "rnaseq_source": "reference", "argv": ["v2ecoli-parca", "--mode", "full", "-o", "out/anywhere"]}
    b.update(build)
    return {"schema": "chassis-provenance/1", "layer": "chassis", "created_at": "2026-11-07T14:40:00Z",
            "code": {"v2ecoli": {"commit": commit, "dirty": dirty, "source": "git"}}, "build": b}


@pytest.mark.needs_model
def test_inputs_are_fingerprinted_by_git():
    got = ps.inputs("HEAD")
    assert len(got["parca_tree"]) == 40                       # a git tree hash
    assert len(got["ecoli_sources"]) >= 7                     # the pinned commit


def test_a_cache_from_the_shipped_fixture_says_so(tmp_path):
    d = ps.describe(_cache(tmp_path, ps.SHIPPED_FIXTURE))
    assert d["kind"] == "shipped" and d["label"] == "bundled ParCa"
    assert "v2ecoli-parca" in d["detail"]                      # how to make a fresh one


def test_a_fresh_cache_is_current_until_mains_parca_inputs_change(tmp_path, monkeypatch):
    now = {"parca_tree": "t1", "ecoli_sources": "s1"}
    monkeypatch.setattr(ps, "main_commit", lambda: "abc1234def")
    monkeypatch.setattr(ps, "inputs", lambda ref: {"parca_tree": "t1", "ecoli_sources": "s1"} if ref == "abc1234def"
                        else dict(now))
    d = ps.describe(_cache(tmp_path, tmp_path / "my_parca" / "parca_state.pkl", _sidecar("abc1234def")))
    assert d["kind"] == "fresh" and d["label"] == "default ParCa build" and d["on_main"] and not d["stale"]
    assert "from main at abc1234de" in d["detail"] and d["date"] == "7 Nov 2026"
    # the checkout moves on (main pulled, say) to a commit whose ParCa code or data differ
    monkeypatch.setattr(ps, "main_commit", lambda: "fedcba9876")
    monkeypatch.setattr(ps, "_git", lambda *a, **k: "")       # merge-base --is-ancestor: yes
    now["parca_tree"] = "t2"
    d = ps.describe(tmp_path / "cache")
    assert d["stale"] and "ParCa's code or data" in d["stale_why"] and "v2ecoli-parca" in d["stale_why"]


def test_a_fresh_parca_from_a_branch_says_so(tmp_path, monkeypatch):
    monkeypatch.setattr(ps, "main_commit", lambda: "f" * 40)
    d = ps.describe(_cache(tmp_path, tmp_path / "p" / "parca_state.pkl", _sidecar("0" * 40, dirty=True)))   # not a commit here
    assert d["kind"] == "fresh" and not d["on_main"]
    assert "a commit not on main" in d["detail"] and "uncommitted changes" in d["detail"]


def test_a_fresh_parca_is_known_by_its_record_in_any_folder(tmp_path):
    """No folder is special: the label comes from the build the cache records."""
    for i, folder in enumerate(("out/cache", "elsewhere/whatever", "out/cache_fresh")):
        d = ps.describe(_cache(tmp_path / str(i), tmp_path / "p" / "parca_state.pkl", _sidecar("abc"), name=folder))
        assert d["kind"] == "fresh" and d["label"] == "default ParCa build", folder


@pytest.mark.parametrize("build, params", [
    ({"bundle_overrides": ["dnaA.tsv"]}, None),                       # a variant's overrides
    ({"bundle_manifest": "my_manifest.yaml"}, None),
    ({"new_genes": "gfp"}, None),
    ({"rnaseq_source": "experimental"}, None),
    ({"mode": "something-else"}, None),                                # not a mode v2ecoli-parca has
    ({"argv": ["v2ecoli-parca", "--mode", "full", "--no-operons"]}, None),
    ({}, {"perturbations": {"x": 1}}),                                 # baked in by build_cache.py
    ({}, {"new_genes": "gfp"}),
])
def test_any_other_build_is_named_by_its_folder(tmp_path, build, params):
    d = ps.describe(_cache(tmp_path, tmp_path / "parca_state.pkl", _sidecar("abc", **build),
                           name="cache_variant", build_params=params))
    assert d["kind"] == "other" and d["label"] == "cache_variant"


@pytest.mark.parametrize("mode", ["fast", "full"])
def test_a_fresh_parca_in_either_mode_is_fresh_and_says_which(tmp_path, mode):
    """fast is v2ecoli-parca's default, full fits every condition: both are the model's own ParCa."""
    d = ps.describe(_cache(tmp_path, tmp_path / "parca_state.pkl", _sidecar("abc", mode=mode)))
    assert d["kind"] == "fresh" and f"({mode} mode)" in d["detail"]


def test_a_build_with_no_record_is_named_by_its_folder(tmp_path):
    d = ps.describe(_cache(tmp_path, tmp_path / "parca_state.pkl", name="cache_old"))
    assert d["kind"] == "other" and d["label"] == "cache_old" and "recorded no commit" in d["detail"]


def test_the_default_cache_is_build_caches_default():
    assert ps.DEFAULT_CACHE == ps.REPO / "out" / "cache"
    assert not hasattr(ps, "default_cache")                            # no folder looked for first


def test_a_run_differs_only_by_its_parca_when_both_are_mains():
    shipped, fresh = {"kind": "shipped"}, {"kind": "fresh", "commit": "abc"}
    variant = {"kind": "other", "commit": "abc"}
    assert ps.only_parca_differs(shipped, fresh, False, [])                       # shipped vs fresh
    assert ps.only_parca_differs(fresh, {"kind": "fresh", "commit": "def"}, False, [])   # two fresh runs
    assert not ps.only_parca_differs(shipped, fresh, True, [])                    # the same build
    assert not ps.only_parca_differs(shipped, fresh, False, [{"entity": "TU1"}])  # a perturbed run
    assert not ps.only_parca_differs(variant, fresh, False, [])                   # a variant's own ParCa


# --- inputs_current: does a cache hold what this checkout's ParCa inputs make? ------------------

@pytest.fixture
def version_ok(monkeypatch):
    """The cache matches the fixture and code it was built from (verify_cache_version passes)."""
    import v2ecoli.library.cache_version as cv
    monkeypatch.setattr(cv, "verify_cache_version", lambda *a, **k: None)


def test_a_cache_older_than_its_inputs_is_not_current(tmp_path, monkeypatch):
    import v2ecoli.library.cache_version as cv

    def stale(*a, **k):
        raise cv.StaleCacheError("inputs_hash mismatch\nmore detail")
    monkeypatch.setattr(cv, "verify_cache_version", stale)
    got = pi.inputs_current(_cache(tmp_path, ps.SHIPPED_FIXTURE))
    assert got["current"] is False and "inputs_hash mismatch" in got["why"] and "rebuild" in got["why"]


@pytest.mark.parametrize("fixture_state", [(True, ""), (False, "regenerate the fixture"), (None, "no lock")])
def test_a_shipped_cache_is_as_current_as_its_fixture(tmp_path, monkeypatch, version_ok, fixture_state):
    monkeypatch.setattr(pi, "fixture_matches_inputs", lambda: fixture_state)
    got = pi.inputs_current(_cache(tmp_path, ps.SHIPPED_FIXTURE))
    assert (got["current"], got["why"]) == fixture_state


def test_a_fresh_parca_is_current_until_its_inputs_change(tmp_path, monkeypatch, version_ok):
    now = {"parca_tree": "t1", "ecoli_sources": "s1"}
    monkeypatch.setattr(ps, "main_commit", lambda: "abc1234def")
    monkeypatch.setattr(ps, "inputs", lambda ref: {"parca_tree": "t1", "ecoli_sources": "s1"} if ref == "abc1234def"
                        else dict(now))
    d = _cache(tmp_path, tmp_path / "my_parca" / "parca_state.pkl", _sidecar("abc1234def"))
    assert pi.inputs_current(d) == {"current": True, "why": ""}
    now["ecoli_sources"] = "s2"
    got = pi.inputs_current(d)
    assert got["current"] is False and got["why"] == ps.describe(d)["stale_why"]


def test_a_variant_build_cannot_say(tmp_path, version_ok):
    d = _cache(tmp_path, tmp_path / "p" / "parca_state.pkl", _sidecar("abc1234def"),
               build_params={"perturbations": {"x": 1}})
    assert pi.inputs_current(d)["current"] is None


@pytest.mark.needs_model
def test_the_shipped_fixture_check_is_cis_own():
    """_fixture_matches_inputs gives the verdict scripts/parca_fixture.py check gives (CI's drift gate)."""
    import subprocess
    import sys
    ok, _ = pi.fixture_matches_inputs()
    rc = subprocess.run([sys.executable, str(ps.REPO / "scripts" / "parca_fixture.py"), "check"],
                        capture_output=True).returncode
    assert ok is (rc == 0)
