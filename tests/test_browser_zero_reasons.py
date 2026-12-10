"""Each reason the Explorer gives for a measurement reading zero rests on a setting of the model's
code (a feature or an output off by default). The v2ecoli builder (zero_reasons) checks each
setting with the model's own code and gives a reason only while its check holds; here, with the
model checkout's code, every reason has a check and every check holds -- a failure means a setting
changed, and its reason (and check) in viva_wholecell_explorer_builders/v2ecoli/zero_reasons.py needs updating.
"""
from __future__ import annotations

import pytest

pytest.importorskip("v2ecoli")
from viva_wholecell_explorer_builders.v2ecoli.zero_reasons import PREMISES, ZERO_WHY, applicable  # noqa: E402


def test_every_reason_has_a_premise_check():
    names = {name for name, *_ in ZERO_WHY}
    assert names == set(PREMISES), f"no check for {names - set(PREMISES)}; no reason for {set(PREMISES) - names}"


@pytest.mark.parametrize("name", sorted(PREMISES))
def test_the_reason_still_holds(name):
    PREMISES[name]()


def test_a_reason_whose_setting_changed_is_not_given(monkeypatch):
    """A branch that turns a feature on by default gives no reason saying it is off."""
    from viva_wholecell_explorer_builders.v2ecoli import zero_reasons
    def changed():
        raise AssertionError("trna_attenuation is a default feature now")
    monkeypatch.setitem(zero_reasons.PREMISES, "attenuation", changed)
    got = applicable()
    assert "attenuation" not in {r["name"] for r in got["reasons"]}
    assert "default feature now" in got["not_given"]["attenuation"]
    assert {r["name"] for r in got["reasons"]} == {n for n, *_ in ZERO_WHY} - {"attenuation"}
