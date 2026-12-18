"""A parameter's name opens the page of what the parameter is of, and is plain text when there is none: never a
link to a page the Explorer does not have."""
from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from viva_wholecell_explorer import catalog

# five genes: g0 and g2 share a unit, so their mRNAs have no page of their own; g1's is a unit by itself, and has
# one; g3 makes no protein, g4 neither a protein nor an RNA with a page
CIS = ["g0_RNA", "g1_RNA", "g2_RNA", "g3_RNA", "g4_RNA"]
PROTEIN = {"P0": 0, "P1": 1, "P2": 2}
PAGES = [*PROTEIN, "g1_RNA", "g3_RNA", "TU02"]


@pytest.fixture
def model():
    half_life = {c: {"half_life": {"model": 3.0 + (7 * i) % 5, "kind": "measured"}} for i, c in enumerate(CIS)}
    kin = {r: {"used_in_fba": True, "kcat_range": [1.0, 2.0, 4.0], "rows": []} for r in ("R1", "R2 (reverse)", "GONE")}
    reg = {"tus": [{"id": "TU02[c]", "cistrons": [0, 2], "is_mRNA": True, "is_rRNA": False, "is_tRNA": False,
                    "basal_prob": 0.2, "ppgpp_fold": 1.4, "attenuation_adj": 0.01, "tfs": []}],
           "monomers": {m: {"index": i, "id": f"{m}[c]", "cistron": c, "half_life_min": 20.0, "translation_efficiency": 0.7}
                        for i, (m, c) in enumerate(PROTEIN.items())},
           "cistrons": [{"id": c, "gene_id": c.split("_")[0]} for c in CIS], "tfs": [], "attenuated": [],
           "sources": {"cistrons": half_life, "kinetics": kin}}
    return SimpleNamespace(entries={p: {"short": p.lower(), "name": p} for p in PAGES},
                           reactions={"R1": {"type": "metabolic"}, "R2": {"type": "metabolic"}}, meta={}), reg


def _links(model, sub):
    _, rows, _, _ = catalog.parameters(*model, {"processes": {}}, sub)
    return {r["id"]: r["href_id"] for r in rows}


def test_an_mrna_half_life_opens_its_genes_protein_else_the_rna_else_nothing(model):
    assert _links(model, "mrna_half_life") == {"g0_RNA": "P0", "g1_RNA": "P1", "g2_RNA": "P2", "g3_RNA": "g3_RNA",
                                               "g4_RNA": None}


def test_a_constraint_on_the_reverse_direction_opens_the_reaction(model):
    assert _links(model, "kinetics") == {"R1": "reaction:R1", "R2 (reverse)": "reaction:R2", "GONE": None}


@pytest.mark.parametrize("sub, page", [("protein_half_life", "P2"), ("translation_efficiency", "P2"),
                                       ("basal_prob", "TU02"), ("ppgpp", "TU02"), ("attenuation", "TU02")])
def test_a_parameter_of_a_protein_or_unit_opens_it(model, sub, page):
    links = _links(model, sub)
    assert links[page] == page and all(k == v for k, v in links.items())


@pytest.mark.skipif(shutil.which("node") is None, reason="needs node")
def test_a_table_file_on_github_opens_as_its_lines():
    """GitHub's preview heads many of them with an error about columns; any other link is left as it is."""
    page = (Path(catalog.__file__).parent / "static" / "index.html").read_text(encoding="utf-8")
    fn = re.search(r"^const plainTable = .*$", page, re.M).group(0)
    blob = "https://github.com/o/r/blob/abc/flat"
    want = {f"{blob}/p.tsv#L8": f"{blob}/p.tsv?plain=1#L8", f"{blob}/p.csv": f"{blob}/p.csv?plain=1",
            f"{blob}/p.tsv?plain=1#L8": f"{blob}/p.tsv?plain=1#L8", f"{blob}/m.py#L3": f"{blob}/m.py#L3",
            "http://127.0.0.1:8322/x.tsv": "http://127.0.0.1:8322/x.tsv"}
    for href, to in want.items():
        out = subprocess.run(["node", "-e", f"{fn} process.stdout.write(plainTable(process.argv[1]))", href],
                             capture_output=True, text=True, check=True).stdout
        assert out == to


def test_a_gene_symbol_is_shown_without_its_databases_markup():
    from viva_wholecell_explorer.name_index import NameIndex
    entry = lambda symbol: {"name": "a", "short": "a", "kind": "RNA", "texts": [], "gene": symbol and {"id": "G", "symbol": symbol}}  # noqa: E731
    idx = NameIndex(entries={"A": entry("3'ETS-<i>leuZ</i>"), "B": entry("dnaA"), "C": entry(None)})
    assert [(idx.entity(i)["gene"] or {}).get("symbol") for i in "ABC"] == ["3'ETS-leuZ", "dnaA", None]
