"""A process' page in process-bigraph's words (process_face): inputs and outputs as ports wired to stores, its config,
and whether it is a Step or a Process."""
from __future__ import annotations

import textwrap

from viva_wholecell_explorer import process_face as face

BOTH = {"counts": "bulk", "clock": "time", "log": "listeners/a"}                # every port wired both ways
PROCS = {
    "c/maker": {"label": "maker", "kind": "process", "inputs": BOTH, "outputs": BOTH,
                "contract": {"inputs": {"counts": "reads the monomers", "clock": "reads dt"},
                             "outputs": {"counts": "adds the complexes", "grant": "asks for more"}}},
    "c/eater": {"label": "eater", "kind": "process", "inputs": {"b": "bulk"}, "outputs": {"b": "bulk"},
                "contract": {"inputs": {"b": "reads"}, "outputs": {}}},
    "c/quiet": {"label": "quiet", "kind": "infrastructure", "inputs": {"b": "bulk"}, "outputs": {}, "contract": None},
    "c/elsewhere": {"label": "elsewhere", "kind": "process", "inputs": {"b": "other"}, "outputs": {}, "contract": None},
    "c/logger": {"label": "logger", "kind": "listener", "inputs": {"b": "bulk"}, "outputs": {"b": "bulk"}, "contract": None},
}


def test_a_port_described_on_both_sides_keeps_both_descriptions():
    p = face.ports(PROCS["c/maker"])
    assert {x["port"]: x["for"] for x in p["inputs"]}["counts"] == "reads the monomers"
    assert {x["port"]: x["for"] for x in p["outputs"]}["counts"] == "adds the complexes"


def test_a_port_is_listed_on_a_side_only_where_the_process_describes_it():
    """Wired both ways, ``clock`` is an input only; ``log``, described on neither side, is set apart."""
    p = face.ports(PROCS["c/maker"])
    assert "clock" not in {x["port"] for x in p["outputs"]}
    assert [x["port"] for x in p["wired"]["inputs"]] == ["log"]
    assert [x["port"] for x in p["wired"]["outputs"]] == ["clock", "log"]


def test_a_port_described_but_not_wired_has_no_store():
    assert {x["port"]: x["store"] for x in face.ports(PROCS["c/maker"])["outputs"]}["grant"] is None


def test_who_uses_a_store_goes_by_what_they_describe():
    u = face.users(PROCS, "c/maker", "bulk")
    assert [x["label"] for x in u["reads"]] == ["eater"] and u["writes"] == []         # wired to write it too
    assert [x["label"] for x in u["wired"]] == ["quiet"]
    assert [x["label"] for x in face.users(PROCS, "c/eater", "bulk/ATP")["writes"]] == ["maker"]   # a part of the store


def test_a_unit_is_a_step_or_a_process_by_its_parents_in_the_code(tmp_path):
    pkg = tmp_path / "model"
    (pkg / "parts").mkdir(parents=True)
    files = {"model/__init__.py": "", "model/base.py": """
                from process_bigraph import Step as PBStep
                import process_bigraph
                class Own(PBStep): pass
                class Timed(process_bigraph.Process): pass
             """, "model/parts/__init__.py": "from .grow import Grow", "model/parts/grow.py": """
                from ..base import Own, Timed
                class Helper: pass
                class Grow(Helper, Own): pass
                class Clock(Timed): pass
                class Loop(Loop): pass
             """}
    for name, text in files.items():
        (tmp_path / name).write_text(textwrap.dedent(text))
    kind = lambda c: face.step_or_process(c, tmp_path)  # noqa: E731
    assert kind("model.parts.grow.Grow") == kind("model.parts.Grow") == "Step"
    assert kind("model.parts.grow.Clock") == "Process"
    assert kind("model.parts.grow.Helper") is None and kind("model.parts.grow.Loop") is None
    assert kind("nowhere.X") is None and kind(None) is None
    halves = {"class": "model.parts.grow.Grow", "process_class": "model.parts.grow.Clock", "partitioned_as": "evolver"}
    assert face.type_of(halves, tmp_path) == {"type": "Step", "written_as": "Process"}


def test_the_config_says_which_parameter_a_setting_comes_from():
    feeds = [{"name": "rate", "hash": "#param=scalars:rate", "settings": ["k"], "via": [], "when": [], "setting_when": {}},
             {"name": "slow", "hash": "#param=scalars:slow", "settings": ["k", "rates"], "via": ["part.made"], "when": [],
              "setting_when": {"k": "self.slow"}}]
    got = face.config({"k": 4.0, "a_flag": True, "on": False}, feeds)
    assert [r["setting"] for r in got] == ["k", "rates", "a_flag", "on"]           # those traced first
    rows = {r["setting"]: r for r in got}
    assert [f["name"] for f in rows["k"]["from"]] == ["rate", "slow"] and rows["k"]["value"] == 4.0
    assert rows["k"]["from"][1]["when"] == ["self.slow"] and rows["rates"]["from"][0]["when"] == []
    assert rows["on"]["from"] == [] and not rows["on"]["table"]
    assert rows["rates"]["table"] and rows["rates"]["value"] is None


def test_the_halves_of_a_process_share_its_config():
    assert face.same_process("a/x_requester", "a/x_evolver") and face.same_process("a/x", "a/x")
    assert not face.same_process("a/x_evolver", "a/y_evolver")
