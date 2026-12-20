"""Whether a comparison's replicates ran the same version of the model (versions.py), on a small real git checkout."""
from __future__ import annotations

import json
import subprocess
from types import SimpleNamespace

import pytest

from viva_wholecell_explorer import behaviour, replays, versions

PATHS = ("model", ":(exclude)model/viewer.py")


@pytest.fixture
def commits(tmp_path, monkeypatch):
    """A checkout with five commits: the model, its docs changed, its viewer changed, its code changed, and again."""
    repo = tmp_path / "repo"
    (repo / "model").mkdir(parents=True)
    git = lambda *a: subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t", *a],   # noqa: E731
                                    check=True, capture_output=True, text=True).stdout.strip()
    git("init", "-q")
    out = {}
    for name, f, text in (("first", "model/a.py", "1"), ("docs", "README.md", "x"), ("viewer", "model/viewer.py", "v"),
                          ("code", "model/a.py", "2"), ("later", "model/a.py", "3")):
        (repo / f).write_text(text)
        git("add", "-A")
        git("commit", "-q", "-m", name)
        out[name] = git("rev-parse", "HEAD")
    monkeypatch.setattr(replays, "REPO", repo)
    versions.between.cache_clear()
    versions._day.cache_clear()
    yield out
    versions.between.cache_clear()
    versions._day.cache_clear()


def v(commit, dirty=False, diff=None, saved=None):
    return {"commit": commit, "dirty": dirty, "diff": diff, "saved": saved}


def _check(a, b, paths=PATHS):
    return versions.check([("wt", a), ("ko", b)], [("ko vs wt", ["ko", "wt"])], paths)


def test_the_same_code_is_one_version_whatever_else_changed(commits):
    assert _check([v(commits["first"])], [v(commits["first"])])["warning"] is None
    for other in ("docs", "viewer"):
        got = _check([v(commits["first"])], [v(commits[other])])
        assert got["warning"] is None and commits[other][:9] in got["row"]        # said, but not warned about


def test_changed_code_is_warned_about_with_how_many_commits(commits):
    got = _check([v(commits["first"])], [v(commits["later"])])
    assert "(2 commits)" in got["warning"] and got["affected"] == ["ko vs wt"] and got["brief"]
    assert "(1 commit)" in _check([v(commits["code"])], [v(commits["later"])])["warning"]
    # replicates of one variant that differ among themselves
    assert _check([v(commits["first"]), v(commits["code"])], [v(commits["first"])])["warning"]


def test_a_model_without_the_declared_folders_is_compared_whole(commits):
    assert _check([v(commits["first"])], [v(commits["docs"])], ("elsewhere",))["warning"]
    assert _check([v(commits["first"])], [v(commits["docs"])], ())["warning"]


def test_uncommitted_changes_count_when_both_say(commits):
    c = commits["code"]
    assert "different uncommitted changes" in _check([v(c, True, "d1")], [v(c)])["warning"]
    assert "different uncommitted changes" in _check([v(c, True, "d1")], [v(c, True, "d2")])["warning"]
    assert _check([v(c, True, "d1")], [v(c, True, "d1")])["warning"] is None
    assert _check([v(c, True, "d1")], [v(c, None)])["warning"] is None          # one did not record it


def test_commits_the_checkout_does_not_have_are_not_called_the_same(commits):
    got = _check([v("a" * 40)], [v("b" * 40)])
    assert "is not known" in got["warning"]
    assert _check([v("a" * 40)], [v("a" * 40)])["warning"] is None


def test_only_the_contrasts_that_mix_versions_are_named(commits):
    a, b = v(commits["first"]), v(commits["code"])
    got = versions.check([("wt", [a]), ("x", [a]), ("y", [b])], [("x vs wt", ["x", "wt"]), ("y vs wt", ["y", "wt"])], PATHS)
    assert got["affected"] == ["y vs wt"] and got["warning"].endswith("Affected: y vs wt.")


def test_a_version_not_recorded_is_said_and_never_warned_about(commits):
    got = _check([v(commits["first"])], [None])
    assert got["warning"] is None and "ko: not recorded" in got["row"]
    assert _check([None], [None]) == {"row": None, "warning": None, "brief": None, "affected": []}


def _write(d, name, rid):
    d.mkdir(parents=True, exist_ok=True)
    (d / name).write_text(json.dumps(rid))


def test_a_lineages_version_is_found_in_its_folder_or_above_its_history(tmp_path):
    code = {"commit": "c" * 40, "dirty": True, "diff_sha256": "d"}
    want = v("c" * 40, True, "d")
    _write(tmp_path / "flat", "x_summary.json", {"run_config": {"run_identity": {"code": code}, "code_snapshot": {"diff_sha256": "s"}}})
    assert versions.of_lineage(tmp_path / "flat") == dict(want, saved="s")
    deep = tmp_path / "seed0" / "e0" / "history" / "experiment_id=e0" / "variant=0" / "lineage_seed=0"
    deep.mkdir(parents=True)
    assert versions.of_lineage(deep) is None
    _write(tmp_path / "seed0", "run_identity.json", {"code": code, "design": {"experiment_id": "another"}})
    assert versions.of_lineage(deep) is None                                     # another experiment's record
    _write(tmp_path / "seed0", "run_identity.json", {"code": code, "design": {"experiment_id": "e0"}})
    assert versions.of_lineage(deep) == want
    # a plain folder does not take its parent's
    (tmp_path / "seed0" / "plain").mkdir()
    assert versions.of_lineage(tmp_path / "seed0" / "plain") is None


def test_a_recorded_runs_version_is_its_commit():
    h = SimpleNamespace(_run=lambda q: SimpleNamespace(meta={"git_commit": "c" * 40} if q["run"] == "r" else {}))
    assert versions.of(h, {"run": "r"}) == v("c" * 40, None)
    assert versions.of(h, {"run": "old"}) is None


def test_a_replays_uncommitted_changes_are_its_codes(commits):
    c = commits["code"]
    code = {"commit": c, "dirty": True, "root": f"/runs/.replay_code/{c[:12]}_160699ee"}
    h = SimpleNamespace(_run=lambda q: SimpleNamespace(meta={"git_commit": c, "replay": {"code": code}}))
    got = versions.of(h, {"run": "r"})
    assert got == v(c, True, None, "160699ee")
    assert versions.same(got, v(c, True, "other", "160699ee" + "0" * 56), PATHS)  # the lineage it replays
    assert versions.same(got, v(c, True, "other"), PATHS)                         # no fingerprint of the same kind
    assert not versions.same(got, v(c, True, "other", "e76783fc"), PATHS) and not versions.same(got, v(c), PATHS)
    assert versions.same(got, v(c, True, None), PATHS)                            # which changes is not recorded


def test_compare_withs_line_says_it_too():
    res = {"groups": [{"n": 1, "samples": []}, {"n": 1, "samples": []}], "contrasts": [{"tested": 0}], "alpha": 0.05,
           "spec": {"value": {"per": "um3", "at": "mean"}}, "versions": {"brief": "Model versions differ: x."}}
    assert behaviour.how(res).endswith("Model versions differ: x.") and "versions" not in behaviour.how(dict(res, versions={}))


def test_without_a_model_checkout_the_commits_are_still_said(commits, monkeypatch):
    from viva_wholecell_explorer.checkout import NoCheckout

    def none(*a):
        raise NoCheckout("no model checkout")
    monkeypatch.setattr(replays, "_git", none)
    got = _check([v("a" * 40)], [v("b" * 40)])
    assert got["row"] == "wt: aaaaaaaaa; ko: bbbbbbbbb" and "is not known" in got["warning"]
    assert _check([v("a" * 40)], [v("a" * 40)])["warning"] is None


# -- the key beside a list whose rows are marked --------------------------------------------------------------------

def test_the_keys_counts_are_the_marks_on_the_rows():
    from viva_wholecell_explorer import catalog
    ent = lambda differs=True, tested=True, up=True, one=False: {                # noqa: E731
        "differs": differs, "tested": tested, "up": up, "one": one, "lines": ["x"]}
    ents = {"a": ent(), "b": ent(), "c": ent(up=False), "d": ent(one=True, tested=False), "e": ent(up=False, one=True), "f": ent(False)}
    rows = [{"id": k} for k in (*ents, "not compared")]
    _, out, _, summary = catalog.overlay_behaviour(([], rows, [], {}), ents, "ref", 6)
    assert summary["behav_marks"] == [["up", True, 2], ["down", True, 1], ["here", False, 1], ["there", True, 1]]
    assert sum(m[2] for m in summary["behav_marks"]) == summary["behav"] == sum(bool(r.get("behav_diff")) for r in out)


def test_the_key_says_how_the_sides_were_compared():
    side = lambda n: {"n": n, "samples": [{"ok": True, "key": "run:x"}]}         # noqa: E731
    res = {"groups": [side(1), side(1)], "contrasts": [{"tested": 0}], "alpha": 0.05,
           "spec": {"value": {"per": "um3", "at": "mean"}}}
    got = {k: v for k, v, _ in behaviour.key(res)}
    assert got == {"Value": "Mean concentration over the run (molecules/µm³)", "Replicates": "1 vs 1",
                   "Criterion": "at least 2-fold apart; not tested"}
    res = dict(res, groups=[side(3), side(2)], contrasts=[{"tested": 9}])
    assert {k: v for k, v, _ in behaviour.key(res)}["Criterion"] == "moderated t-test, q < 0.05"
