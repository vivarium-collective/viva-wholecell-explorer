"""viva-mgen's builders, run as the Explorer runs them: in a viva-mgen checkout, with its own Python.

Set ``VIVA_MGEN_REPO`` to a viva-mgen checkout that has its ``.venv``; without one these tests skip. Every
expected value is read from the checkout's own data files (stdlib only), not written here.
"""
from __future__ import annotations

import csv
import json
import os
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from viva_wholecell_explorer import builders, checkout

REPO = Path(os.environ.get("VIVA_MGEN_REPO", "")).expanduser() if os.environ.get("VIVA_MGEN_REPO") else None
pytestmark = pytest.mark.skipif(
    REPO is None or checkout.family_of(REPO) != "mgen" or builders.checkout_python(REPO) is None,
    reason="set VIVA_MGEN_REPO to a viva-mgen checkout with its .venv")


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    idx = tmp_path_factory.mktemp("idx")
    data = REPO / "datasets"
    return {v: builders.build_now(v, data, REPO, idx)
            for v in ("name_index", "process_catalog", "regulation", "model_identity")}


def _rows(name):
    with open(REPO / "datasets" / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_every_gene_has_its_rna_and_every_mrna_its_protein(built):
    entries = built["name_index"]["entries"]
    genes = _rows("genes.csv")
    kinds = {r["gene_id"]: r["rna_type"] for r in _rows("karr_gene_expression.csv")}
    assert all(g["gene_id"] in entries for g in genes)
    mrna = [g["gene_id"] for g in genes if kinds.get(g["gene_id"], "mRNA") == "mRNA"]
    assert all(f"{gid}_MONOMER" in entries for gid in mrna)
    assert sum(1 for e in entries.values() if e["kind"] == "protein") == len(mrna)


def test_every_complex_is_there_with_the_reaction_that_forms_it(built):
    c = json.loads((REPO / "datasets" / "karr_complexes.json").read_text(encoding="utf-8"))
    ids = set(c["monomer_only_complexes"]) | set(c["rna_or_subcomplex_complexes"]) | set(c["ribosome"])
    entries, reactions = built["name_index"]["entries"], built["name_index"]["reactions"]
    assert all(entries[i]["kind"] == "complex" for i in ids)
    assert all(reactions[f"{i}_RXN"]["type"] == "complexation" for i in ids)


def test_every_metabolic_reaction_of_the_network_is_there(built):
    root = ET.parse(REPO / "datasets" / "ips189.sbml.xml").getroot()
    ns = {"s": root.tag.split("}")[0].strip("{")}
    sbml = {r.get("id").removeprefix("R_") for r in root.iterfind(".//s:listOfReactions/s:reaction", ns)}
    got = {rid for rid, r in built["name_index"]["reactions"].items() if r["type"] == "metabolic"}
    assert got == sbml


def test_the_organism_is_the_models_own_word_for_it(built):
    root = ET.parse(REPO / "datasets" / "ips189.sbml.xml").getroot()
    title = next(m.get("name") for m in root.iter() if m.tag.endswith("}model"))
    org = built["model_identity"]["organism"]
    assert org and org["name"] in title and org["short"].endswith(org["name"].split()[1])
    assert built["model_identity"]["database"] is None          # no database uses Karr's ids as they are


def test_every_example_opens(built):
    entries, reactions = built["name_index"]["entries"], built["name_index"]["reactions"]
    processes = built["process_catalog"]["processes"]
    examples = built["model_identity"]["examples"]
    assert examples
    for _, target in examples:
        kind, _, rest = target.partition(":")
        ok = (rest in reactions) if kind == "reaction" else (rest in processes) if kind == "process" else (target in entries)
        assert ok, target


def test_the_regulation_view_gives_no_value_the_model_does_not_have(built):
    reg = built["regulation"]
    assert all(t["basal_prob"] is None and t["ppgpp_fold"] is None for t in reg["tus"])
    assert all(m["translation_efficiency"] is None for m in reg["monomers"].values())
    assert len(reg["tus"]) == len(_rows("karr_gene_expression.csv"))
