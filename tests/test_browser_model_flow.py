"""The Explorer's "How the model works" page: everything on it is read from the code."""
from __future__ import annotations

import pytest

import ast

from viva_wholecell_explorer import model_flow as mf


@pytest.mark.needs_model
def test_parca_steps_are_read_from_the_steps_in_order():
    steps = mf.parca_steps()
    assert [s["n"] for s in steps] == list(range(1, 11))
    six = steps[5]
    assert six["name"] == "promoter binding" and six["summary"]
    # what it reads and writes are its declared ports: parts of sim_data, less the plumbing
    assert "transcription_regulation" in six["writes"]["sim_data"]
    assert not any(p.startswith("tick_") for p in six["writes"]["sim_data"] + six["writes"]["working"])
    assert "``" not in " ".join(s["detail"] for s in steps)


@pytest.mark.needs_model
def test_a_steps_ports_built_from_other_constants_are_resolved():
    """Step 1's outputs are {**_SUBSYSTEM_PORTS, **_DATA_LEAF_PORTS}: they must not read as none."""
    assert len(mf.parca_steps()[0]["writes"]["sim_data"]) >= 10
    tree = ast.parse("A = {'x': 'sim_data.x'}\nB = {'t': 'overwrite', **A}\nC = {**D}\n")
    assert mf._literal(tree, "B") == {"t": "overwrite", "x": "sim_data.x"}
    assert mf._literal(tree, "C") is None          # a name it can't resolve: nothing, not a guess


def test_ports_split_into_model_parts_and_working_values():
    got = mf._ports({"tick_3": "overwrite", "mass": "sim_data.mass", "cell_specs": "overwrite", "getter": "overwrite"})
    assert got == {"sim_data": ["mass"], "working": ["cell_specs"]}


def test_the_data_files_are_the_ones_parca_resolves_grouped_by_prefix():
    s = mf.sources()
    assert s["n_files"] == sum(len(g["files"]) for g in s["groups"]) > 0
    names = [g["name"] for g in s["groups"]]
    assert names[-1] == "core tables"              # the ungrouped files come last
    assert all("__" not in f or f.startswith(g["name"] + "__") for g in s["groups"] for f in g["files"]
               if g["name"] != "core tables")
    assert "dna_sites" in s["overrides"]


def test_the_cell_counts_its_processes_by_kind():
    c = mf.cell({"processes": {"a": {"kind": "process"}, "b": {"kind": "listener"}, "c": {"kind": "process"}},
                 "listener_fields": [1, 2, 3]})
    assert c == {"composite": "ecoli_baseline", "n_processes": 3, "kinds": {"process": 2, "listener": 1},
                 "n_listener_fields": 3}


def test_each_part_says_what_it_is_who_writes_it_and_who_uses_it(tmp_path):
    P = mf.parts(mf.parca_steps())
    assert set(P) >= {"transcription", "translation", "rna_decay"} and all(v["desc"] for v in P.values())
    assert 1 in P["transcription"]["written_by"]
    # read from the configuration code: a field through the part, or through a local alias of it
    src = tmp_path / "sim_data.py"
    src.write_text(
        "class LoadSimData:\n"
        "    def get_rna_degradation_config(self, time_step=1):\n"
        "        return {'k': self.sim_data.process.rna_decay.kcats, 'p': self.sim_data.process.rna_decay._x}\n"
        "    def get_transcript_initiation_config(self, time_step=1):\n"
        "        tx = self.sim_data.process.transcription\n"
        "        return {'r': tx.rna_data, 'c': self.sim_data.constants.n_avogadro}\n")
    got = mf.part_users(src)
    assert got["rna_decay"] == {"rna_degradation": ["kcats"]}          # private fields left out
    assert got["transcription"] == {"transcript_initiation": ["rna_data"]}
    assert got["constants"] == {"transcript_initiation": ["n_avogadro"]}


def test_each_followed_value_goes_where_the_code_takes_it():
    """Every hop of "Follow this value" is checked against the code: each step reads or writes the
    part (its ports), the process's configuration reads that part (sim_data.py), and the field is
    the one the configuration hands the process and the Explorer reads the value from."""
    import re
    steps = {s["n"]: s for s in mf.parca_steps()}
    users = mf.part_users()
    cfg = mf.SIM_DATA_PY.read_text()
    import viva_wholecell_explorer_builders.v2ecoli as fam          # the regulation and provenance builders
    reg_src = (mf.Path(fam.__file__).parent / "regulation.py").read_text()
    for what, f in mf.FOLLOW.items():
        part, field = f["part"], f["field"].split("[")[0]
        for n, _ in f["steps"]:
            st = steps[n]
            assert n == 1 or part in st["reads"]["sim_data"] + st["writes"]["sim_data"], (what, n)
        # the process may read a value fitted from this one in another part (basal_prob, from expression)
        cpart = f.get("config_part", part)
        assert f["process"] in users.get(cpart, {}), (what, f["process"])
        body = cfg[cfg.index(f"def get_{f['process']}_config"):]
        body = body[:body.index("\n    def ", 1)]
        if "config_part" in f:
            assert f'{cpart}.{f["config"]}' in body, (what, cpart, f["config"])
        else:
            assert f'"{f["config"]}"' in body and field in body or field in reg_src, (what, field)
        assert re.search(rf'["\']{f["config"]}["\']', body), (what, f["config"])
    # and the four kinds are the ones the source panels label so
    prov = (mf.Path(fam.__file__).parent / "provenance.py").read_text()
    for what in mf.FOLLOW:
        assert f'"{what}"' in prov or what == "TF effect" and '"TF effect"' in prov, what


def test_a_part_is_described_in_its_own_classs_words_when_it_says_something(tmp_path):
    """A part whose ParCa class's docstring describes it is described in those words (a model adding
    a part documents it in its code, not in the Explorer); a docstring that says nothing ("Foo",
    "SimulationData for X", none) is passed over, for the Explorer's own line where it has one."""
    d = tmp_path / "dataclasses"
    (d / "process").mkdir(parents=True)
    said = "Reactions that turn one form of a protein into another, with their rates."
    (d / "process" / "new_part.py").write_text(f'"""module text"""\n\nclass NewPart:\n    """{said}\n\n    More detail.\n    """\n')
    (d / "process" / "terse.py").write_text('class Terse:\n    """Terse"""\n')
    (d / "boiler.py").write_text('class Boiler:\n    """SimulationData for the Boiler process"""\n')
    (d / "bare.py").write_text("class Bare:\n    pass\n")
    assert mf.part_doc("new_part", [d]) == said
    for name in ("terse", "boiler", "bare", "absent"):
        assert mf.part_doc(name, [d]) == "", name
