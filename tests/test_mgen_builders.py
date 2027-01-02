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
    assert sum(1 for e in entries.values() if e["kind"] == "protein" and not e.get("kept_as")) == len(mrna)


def test_a_protein_amount_that_is_no_one_genes_has_a_page_that_says_so(built):
    """Each amount the cell starts with is a gene's own protein's or has a page under the model's name for it."""
    entries = built["name_index"]["entries"]
    kept = {i: e["kept_as"] for i, e in entries.items() if e.get("kept_as")}
    genes = {g["gene_id"]: g["symbol"] for g in _rows("genes.csv")}
    shared = {s: [g for g, x in genes.items() if x == s] for s in genes.values() if s}
    for s, ids in shared.items():
        if len(ids) > 1:
            assert kept[f"{s}_MONOMER"]["genes"] == ids and str(len(ids)) in kept[f"{s}_MONOMER"]["why"]
    for i, k in kept.items():
        assert entries[i]["gene"] is None and k["why"] and entries[i]["total_count"] is not None
        assert all(i in entries[g]["see_kept"] for g in k["genes"])          # and each gene's page leads to it
        assert all(f"{g}_MONOMER" == i or f"{g}_MONOMER" not in entries or i in entries[f"{g}_MONOMER"]["see_kept"] for g in k["genes"])
    assert not set(kept) & set(built["regulation"]["monomers"])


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


def test_a_genes_rna_is_of_the_kind_the_model_gives_it(built):
    entries = built["name_index"]["entries"]
    kinds = {r["gene_id"]: r["rna_type"] or "mRNA" for r in _rows("karr_gene_expression.csv")}
    assert len(set(kinds.values())) > 2
    assert {g for g, k in kinds.items() if k == "mRNA"} == {g for g in kinds if entries[g]["kind"] == "mRNA"}


def test_a_molecule_without_an_initial_count_has_no_total_rather_than_0(built):
    entries = built["name_index"]["entries"].values()
    unknown = [e for e in entries if all(c["count"] is None for c in e["compartments"])]
    assert unknown and all(e["total_count"] is None for e in unknown)
    assert all(e["total_count"] is not None for e in entries if any(c["count"] is not None for c in e["compartments"]))


def test_a_proteins_half_life_is_the_time_half_of_it_takes_to_go(built):
    import math
    import subprocess
    got = subprocess.run([str(builders.checkout_python(REPO)), "-c", "import json; from viva_mgen.expression_defaults import "
                          "protein_decay_rates as r; print(json.dumps(r()))"], cwd=REPO, capture_output=True, text=True, check=True)
    rate = json.loads(got.stdout.strip().splitlines()[-1])                    # per second, by gene symbol or id
    symbol = {g["gene_id"]: g["symbol"] for g in _rows("genes.csv")}
    left = [rate[k] * m["half_life_min"] * 60 for mid, m in built["regulation"]["monomers"].items() if m["half_life_min"]
            for k in [next((x for x in (symbol.get(mid.removesuffix("_MONOMER")), mid.removesuffix("_MONOMER")) if x in rate), None)] if k]
    assert len(left) > 100 and all(math.exp(-x) == pytest.approx(0.5) for x in left)
