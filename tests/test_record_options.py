"""Record a run: the options a model's builder declares, as the recorder applies them and the server offers them.

Model-agnostic: each test reads what a builder declares and checks the plumbing against it; nothing here names
an option of a particular model.
"""
import importlib
import pkgutil

import pytest

import viva_wholecell_explorer_builders as builders
from viva_wholecell_explorer import ledger
from viva_wholecell_explorer.replays import record_command


def _families():
    return [m.name for m in pkgutil.iter_modules(builders.__path__) if m.ispkg]


def _declared():
    """(family, its RECORD) for every family whose own builder declares one."""
    out = []
    for fam in _families():
        name = f"viva_wholecell_explorer_builders.{fam}.whole_cell"
        if importlib.util.find_spec(name) and getattr(importlib.import_module(name), "RECORD", None):
            out.append((fam, importlib.import_module(name).RECORD))
    return out


def test_every_declared_option_says_what_it_adds_and_costs_and_how_it_is_turned_on():
    for fam, rec in _declared():
        keys = [o["key"] for o in rec["options"]]
        assert len(keys) == len(set(keys)), f"{fam}: an option key twice"
        for o in rec["options"]:
            assert o.get("label") and o.get("adds") and o.get("size"), f"{fam}.{o['key']}: label, adds and size"
            assert bool(o.get("emit_paths")) != bool(o.get("config")), f"{fam}.{o['key']}: store paths or settings"
            for path in (o.get("config") or {}):
                proc, _, key = path.partition(".")
                assert proc and key and "." not in key, f"{fam}.{o['key']}: '<process>.<key>', got {path!r}"


def test_options_resolve_to_the_paths_and_settings_declared_each_once():
    for fam, rec in _declared():
        keys = [o["key"] for o in rec["options"]]
        got = ledger.resolve_options(fam, keys + keys[:1])          # one asked for twice
        assert [o["key"] for o in got["options"]] == keys
        want_paths = [list(p) for o in rec["options"] for p in o.get("emit_paths") or []]
        assert got["emit_paths"] == (want_paths or None)
        want_cfg = {k: v for o in rec["options"] for k, v in (o.get("config") or {}).items()}
        assert got["config"] == (want_cfg or None)
        assert ledger.resolve_options(fam, []) == {"emit_paths": None, "config": None, "options": []}


def test_an_option_the_model_does_not_declare_is_refused():
    for fam in _families():
        offered = {o["key"] for o in ledger.record_options(fam)["options"]}
        bogus = "x" + "".join(sorted(offered))                       # not one of them
        with pytest.raises(ValueError, match="offers no recording option"):
            ledger.resolve_options(fam, [bogus])


def test_only_a_familys_own_builder_offers_options():
    """A family drawing with another's panels (the ParCa lineage) records with its own recorder: it is offered
    nothing it did not declare itself."""
    own = dict(_declared())
    for fam in _families():
        want = [o["key"] for o in (own.get(fam) or {}).get("options", [])]
        assert [o["key"] for o in ledger.record_options(fam)["options"]] == want


def test_the_record_command_passes_each_option_and_the_medium(tmp_path, monkeypatch):
    import viva_wholecell_explorer.replays as replays
    for fam, rec in _declared():
        monkeypatch.setattr(replays, "model_python", lambda code=None: "python")
        monkeypatch.setattr(replays, "can_record", lambda f: True)
        from viva_wholecell_explorer import checkout
        monkeypatch.setattr(checkout, "family_of", lambda code: fam)
        keys = [o["key"] for o in rec["options"]]
        medium = "a_medium_" + fam
        cmd = record_command(tmp_path, tmp_path / "cache", tmp_path / "out", 60.0, 0, keys, medium)
        asked = [cmd[i + 1] for i, x in enumerate(cmd) if x == "--option"]
        assert asked == keys
        assert cmd[cmd.index("--media") + 1] == medium
        plain = record_command(tmp_path, tmp_path / "cache", tmp_path / "out", 60.0, 0)
        assert "--option" not in plain and "--media" not in plain


@pytest.mark.parametrize("fam", ["v2ecoli", "mgen", "vecoli"])
def test_a_models_condition_caches_are_declared_with_their_blanks(fam):
    """Where a model declares how to build a condition's cache: the cache's place names the condition, and the command
    names where to put it."""
    decl = ledger.record_options(fam)["conditions"]
    if decl is None:
        return
    assert "{condition}" in decl["cache"] and not decl["cache"].startswith("/")
    assert any("{cache}" in a for a in decl["build"]) and any("{condition}" in a for a in decl["build"])
