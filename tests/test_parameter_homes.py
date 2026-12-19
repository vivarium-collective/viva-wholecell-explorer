"""Where a scalar parameter is found on sim_data (provenance.parameters): a part's attribute as the table names it,
leading underscore and all; the same without it; a process' own part; a dict of named numbers a part keeps. A name
found nowhere is said to be so. Synthetic tables and sim_data, values chosen not to coincide."""
from __future__ import annotations

from types import SimpleNamespace

from viva_wholecell_explorer_builders.v2ecoli import provenance as pv


class Sources:
    def __init__(self, tables):
        self._t = {k: [dict(r, _line=i + 2) for i, r in enumerate(rows)] for k, rows in tables.items()}

    def table(self, key):
        return self._t.get(key, [])

    def ref(self, key, line=None):
        return {"file": key, "line": line}


def test_each_parameter_is_found_where_the_model_keeps_it():
    rows = {"parameters": [{"name": "kept_plain", "value": 3.25}, {"name": "_kept_bare", "value": 0.61},
                           {"name": "nowhere", "value": 9.0}],
            "mass_parameters": [{"name": "_kept_underscored", "value": 0.047}],
            "dna_supercoiling": [{"name": "per_process", "value": 11.5}],
            "new_gene_data__new_gene_baseline_expression_parameters": [{"name": "in_a_dict", "value": 2.2e-9}]}
    sim_data = SimpleNamespace(
        constants=SimpleNamespace(kept_plain=3.25, kept_bare=0.61),
        mass=SimpleNamespace(_kept_underscored=0.047),
        process=SimpleNamespace(structure=SimpleNamespace(per_process=11.5),
                                transcription=SimpleNamespace(baselines={"in_a_dict": 2.2e-9})))
    got = {r["name"]: (r["model_at"], r["status"]) for r in pv.parameters(Sources(rows), sim_data)}
    assert got == {
        "kept_plain": ("sim_data.constants.kept_plain", "as in the file"),
        "_kept_bare": ("sim_data.constants.kept_bare", "as in the file"),
        "nowhere": (None, "not in sim_data under this name"),
        "_kept_underscored": ("sim_data.mass._kept_underscored", "as in the file"),
        "per_process": ("sim_data.process.structure.per_process", "as in the file"),
        "in_a_dict": ("sim_data.process.transcription.baselines['in_a_dict']", "as in the file"),
    }


def test_a_value_the_model_changed_says_so():
    rows = {"parameters": [{"name": "changed", "value": 4.0}]}
    sim_data = SimpleNamespace(constants=SimpleNamespace(changed=4.4), mass=None, process=SimpleNamespace())
    assert [r["status"] for r in pv.parameters(Sources(rows), sim_data)] == ["differs from the file"]
