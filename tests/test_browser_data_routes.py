"""'Follow this file': every data file ParCa could read is placed, from the code, never by hand."""
from __future__ import annotations

import ast

import pytest

from viva_wholecell_explorer import data_routes as dr
from viva_wholecell_explorer import model_flow as mf


@pytest.fixture(scope="module")
def routes():
    return dr.file_routes(mf.sources(), mf.parca_steps(), mf.part_users())


def test_every_file_is_placed_or_says_why_not(routes):
    files = routes["files"]
    assert len(files) == mf.sources()["n_files"]
    for key, r in files.items():
        assert r["status"] in {"read", "merged", "option off", "not loaded", "unread"}, key
        if r["status"] in ("read", "merged"):
            assert r["into"], f"{key} is read but goes nowhere"
        else:
            assert r.get("why"), f"{key} is unused with no reason"


def test_the_loader_and_its_merges_are_the_real_ones(routes):
    f = routes["files"]
    assert f["genes"]["status"] == "read" and f["genes"]["attr"] == "genes"
    assert f["sequence"]["attr"] == "genome_sequence"
    assert {"how": "rows added to", "into": "complexation_reactions", "into_key": "complexation_reactions"} in f["complexation_reactions_added"]["merged"]
    # the special attribute names are the loader's own lines
    src = dr.KB_PY.read_text()
    assert "self.genome_sequence = self._load_sequence(" in src and f"self.{dr.TPM_ATTR}[key] =" in src


def test_options_step_1_switches_off_are_named(routes):
    f = routes["files"]
    r = f["rrna_options__remove_rrff__genes_removed"]
    assert r["status"] == "option off" and "remove_rrff" in r["why"] and "False" in r["why"]
    assert f["new_gene_data__gfp__genes"]["status"] == "option off"
    # step 1 does pass these literals
    assert dr.step1_options()["remove_rrff"] is False


def test_a_method_building_many_things_only_credits_what_a_table_reaches(routes):
    f = routes["files"]
    defs = {x["attr"] for x in f["condition__condition_defs"]["into"]}
    assert "conditions" in defs and "tf_to_fold_change" not in defs
    fc = {x["attr"] for x in f["fold_changes"]["into"]}
    assert "tf_to_fold_change" in fc and "conditions" not in fc
    ntp = [r for r in f["base_codes__ntp"]["readers"] if r["where"].startswith("SimulationDataEcoli")]
    assert ntp and ntp[0]["into"] == ["ntp_code_to_id_ordered"]


def test_each_reader_line_reads_the_table(routes):
    for key in ("protein_half_lives_measured", "metabolite_concentrations", "condition__media__MIX0-57"):
        r = routes["files"][key]
        for rd in r["readers"]:
            path, line = rd["code"].rsplit(":", 1)
            text = open(path).read().splitlines()[int(line) - 1]
            assert "raw_data" in text, (key, rd)


def test_ports_come_from_step_1s_scatter(routes):
    ports = dr.step1_ports()
    assert ports["process.transcription"] == "transcription"
    assert ports["internal_state.bulk_molecules"] == "bulk_molecules"
    tree = ast.parse(dr.STEP1_PY.read_text())
    assert any(isinstance(n, ast.Constant) and n.value == "tf_to_fold_change" for n in ast.walk(tree))


def test_source_refs_carry_the_bundle_key():
    from viva_wholecell_explorer.provenance import Sources
    assert Sources().ref("genes")["key"] == "genes"


def test_a_file_reaches_the_column_its_values_go_to(routes):
    f = routes["files"]
    mono = next(r for r in f["protein_half_lives_measured"]["readers"] if r["where"] == "Translation._build_monomer_data")
    assert mono["columns"] == {"monomer_data": ["deg_rate"]}
    # protein degradation reads that column; polypeptide initiation only takes the whole table
    assert mono["procs"]["protein_degradation"] == ['monomer_data["deg_rate"]']
    assert mono["procs"]["polypeptide_initiation"] == ["monomer_data"]
    rna = next(r for r in f["rna_half_lives"]["readers"] if r["where"] == "Transcription._build_rna_data")
    assert "deg_rate" in rna["columns"]["rna_data"]
    assert rna["procs"]["rna_degradation"] == ['rna_data["deg_rate"]']


def test_the_meaning_lines_name_real_readers_and_processes(routes):
    readers = {x["where"] for r in routes["files"].values() for x in r.get("readers", [])}
    assert set(dr.READER_DESC) <= readers, set(dr.READER_DESC) - readers
    docs = routes["process_docs"]
    assert docs["rna_degradation"].startswith("Endonucleolytic cleavage")
    assert all(v and not v.endswith(":") for v in docs.values())


def test_a_file_says_what_it_holds(routes):
    i = routes["files"]["protein_half_lives_measured"]["info"]
    assert i["rows"] > 0 and "id" in i["columns"]
    assert "Macklin" in " ".join(i["comments"]) and i.get("schema")
