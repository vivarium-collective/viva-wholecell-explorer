"""The front page names the strain the way the genome file ParCa reads names it, never a guess."""
from __future__ import annotations

from viva_wholecell_explorer.server import _organism


def test_the_strain_comes_from_the_genome_header(tmp_path):
    (tmp_path / "sequence.fasta").write_text(
        ">U00096.3 Escherichia coli str. K-12 substr. MG1655, complete genome\nAGCT\n")
    o = _organism(tmp_path)
    assert o["accession"] == "U00096.3" and o["strain"] == "K-12 MG1655"
    assert o["name"] == "Escherichia coli str. K-12 substr. MG1655"


def test_no_file_or_no_header_names_no_strain(tmp_path):
    assert _organism(None) is None
    assert _organism(tmp_path) is None
    (tmp_path / "sequence.fasta").write_text("AGCT\n")
    assert _organism(tmp_path) is None
