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

# five genes: g0 and g2 share a unit; g1 is on two, the second transcribed more; g3 is on none and its RNA has a page;
# g4's unit has no page
CIS = ["g0_RNA", "g1_RNA", "g2_RNA", "g3_RNA", "g4_RNA"]
UNITS = {"TU02": ([0, 2], 0.2), "TU1a": ([1], 0.05), "TU1b": ([1], 0.4), "TUx": ([4], 0.1)}
PROTEIN = {"P0": 0, "P1": 1, "P2": 2}
PAGES = [*PROTEIN, "g3_RNA", "TU02", "TU1a", "TU1b"]


@pytest.fixture
def model():
    half_life = {c: {"half_life": {"model": 3.0 + (7 * i) % 5, "kind": "measured"}} for i, c in enumerate(CIS)}
    kin = {r: {"used_in_fba": True, "kcat_range": [1.0, 2.0, 4.0], "rows": []} for r in ("R1", "R2 (reverse)", "GONE")}
    reg = {"tus": [{"id": f"{u}[c]", "cistrons": c, "is_mRNA": True, "is_rRNA": False, "is_tRNA": False,
                    "basal_prob": p, "ppgpp_fold": 1.4, "attenuation_adj": 0.01, "tfs": [{"tf": 0, "fold_bound": 2.0, "delta": 0.1}]}
                   for u, (c, p) in UNITS.items()],
           "monomers": {m: {"index": i, "id": f"{m}[c]", "cistron": c, "half_life_min": 20.0, "translation_efficiency": 0.7,
                            "te_percentile": 0.5, "length": 100}
                        for i, (m, c) in enumerate(PROTEIN.items())},
           "cistrons": [{"id": c, "gene_id": c.split("_")[0], "tus": [k for k, (on, _) in enumerate(UNITS.values()) if i in on]}
                        for i, c in enumerate(CIS)],
           "tfs": [{"id": "TF1", "gene": "tfA"}], "attenuated": [],
           "sources": {"cistrons": half_life, "kinetics": kin}}
    return SimpleNamespace(entries={p: {"short": p.lower(), "name": p} for p in PAGES},
                           reactions={"R1": {"type": "metabolic"}, "R2": {"type": "metabolic"}}, meta={}), reg


def _links(model, sub):
    _, rows, _, _ = catalog.parameters(*model, {"processes": {}}, sub)
    return {r["id"]: r["href_id"] for r in rows}


def test_an_mrna_half_life_opens_the_unit_most_of_it_is_made_on(model):
    """A gene on no unit opens its RNA, and one whose unit has no page opens nothing."""
    assert _links(model, "mrna_half_life") == {"g0_RNA": "TU02", "g1_RNA": "TU1b", "g2_RNA": "TU02", "g3_RNA": "g3_RNA",
                                               "g4_RNA": None}


def test_a_link_goes_to_a_place_the_page_has(model):
    """Each row says where on the page its value is, by a name the page's markup carries (data-at)."""
    page = (Path(catalog.__file__).parent / "static" / "index.html").read_text(encoding="utf-8")
    at = lambda sub: {r.get("at") for r in catalog.parameters(*model, {"processes": {}}, sub)[1]}  # noqa: E731
    assert at("mrna_half_life") == {f"mrna_half_life:{c}" for c in CIS}
    assert at("tf_effects") == {"tf_effects:TF1"}
    assert at("basal_prob") == {"basal_prob"}
    for sub in (*catalog.ON_PAGE, "mrna_half_life:", "tf_effects:"):
        assert f'data-at="{sub}' in page or f', "{sub}"]' in page, sub


def test_a_constraint_on_the_reverse_direction_opens_the_reaction(model):
    assert _links(model, "kinetics") == {"R1": "reaction:R1", "R2 (reverse)": "reaction:R2", "GONE": None}


@pytest.mark.parametrize("sub, page", [("protein_half_life", "P2"), ("translation_efficiency", "P2"),
                                       ("basal_prob", "TU02"), ("ppgpp", "TU02"), ("attenuation", "TU02")])
def test_a_parameter_of_a_protein_or_unit_opens_it(model, sub, page):
    links = _links(model, sub)
    assert links[page] == page and all(v in (k, None) for k, v in links.items())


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


def test_a_setting_opens_its_process(model):
    index, reg = model
    cat = {"processes": {"agents/0/p": {"label": "p", "settings": {"b": 2, "a": False}}}}
    _, rows, _, _ = catalog.parameters(index, reg, cat, "settings")
    assert {(r["name"], r["href_id"], r["at"]) for r in rows} == {("b", "process:agents/0/p", "settings:b"), ("a", "process:agents/0/p", "settings:a")}


def test_an_amino_acids_page_lists_its_constants(model):
    """Every row of the list has its place in its molecule's Parameters panel, with the same value."""
    index, reg = model
    reg["sources"]["amino_acids"] = [{"id": "P0", "kcat_fwd": 7.5, "ki": 3e-4}, {"id": "P2", "kcat_fwd": 2.5}]
    lists = {k: catalog.parameters(index, reg, {"processes": {}}, k)[1] for k in catalog.OWN_LISTS}
    assert all(lists.values())
    for r in (r for rows in lists.values() for r in rows):
        assert {x["at"]: x["value"] for x in catalog.own_parameters(lists, r["href_id"])}[r["at"]] == r["value"]
    assert catalog.own_parameters(lists, "P1") == []


def test_an_rnas_own_decay_is_on_its_units_card(model):
    """The whole transcript's half-life and Km, beside its genes' own half-lives; a mature RNA's on its own page."""
    from viva_wholecell_explorer import regulation
    index, reg = model
    for t in reg["tus"]:
        t.update(half_life_min=6.0, coordinate=0, forward=True, attenuation_pos=-1)
    for c in reg["cistrons"]:
        c.update(half_life_min=5.0, is_mRNA=c["id"] != "g3_RNA", mrna_pos=-1)
    reg.update(tu_index={t["id"][:-3]: k for k, t in enumerate(reg["tus"])}, complexes={},
               cistron_index={c["id"]: k for k, c in enumerate(reg["cistrons"])})
    reg["tfs"][0].update(index=0, bound_id="TF1b", type_label="", targets=[], listed_unfitted=[])
    reg["cistrons"][3]["tus"] = [3]
    reg["sources"]["rna_decay"] = [{"id": "TU1b[c]", "km": 12.0, "kind": "mRNA", "half_life_min": 91.0, "mature": False},
                                   {"id": "g3_RNA[c]", "km": 5.0, "kind": "mature tRNA", "half_life_min": 2880.0, "mature": True}]
    _, rows, _, _ = catalog.parameters(index, reg, {"processes": {}}, "rna_decay")
    assert len(rows) == 2
    for r in rows:
        v = regulation.expression_view(reg, r["href_id"])
        assert r["at"] in {f"rna_decay:{x['decay']['id']}" for x in v["tus"] + v["cistrons"] if x.get("decay")}


def test_a_units_mrna_is_counted_apart_from_its_genes():
    """A gene on two units: each unit's mRNA has its own count, and the gene's is every mRNA carrying it."""
    import numpy as np

    from viva_wholecell_explorer.regulation import ExpressionSeries
    units, have = np.array([[3, 0, 2, 5], [1, 4, 0, 0]]), np.array([True, True, False, True])
    s = ExpressionSeries.__new__(ExpressionSeries)
    s.a = {"mrna": units.sum(axis=0)[None], "mrna_tu": units}
    s._series = lambda key, pos: (s.a[key][pos].astype(float), have)
    s._bins = lambda x, h, n, how="mean", **k: x[h].tolist()
    one, two, gene = s.unit_mrna(0, 4), s.unit_mrna(1, 4), s.mrna(0, 4)
    assert one["count"] == [3, 0, 5] and two["count"] == [1, 4, 0]             # the tick not recorded counts for nothing
    assert np.add(one["count"], two["count"]).tolist() == gene["count"]
    assert one["zero_frac"] == two["zero_frac"] == 1 / 3 and gene["zero_frac"] == 0
    assert s.unit_mrna(-1, 4) is None                                          # not an mRNA
    del s.a["mrna_tu"]
    assert s.unit_mrna(0, 4) is None                                           # a run that did not record it


def test_a_value_on_no_molecules_page_still_opens_where_it_is(model):
    """The complexation rate is one of the scalar parameters: it opens that page. A dry-mass fraction is on no
    molecule's page: it opens the How page's trace of it (follow, with its record)."""
    index, reg = model
    index.reactions = {**index.reactions, "C1": {"type": "complexation"}, "C2": {"type": "complexation"}}
    fractions = [{"id": "rna", "label": "RNA", "model": 0.17, "kind": "spline", "consistent": True},
                 {"id": "dna", "label": "DNA", "model": 0.02, "kind": "genome", "consistent": True}]
    reg["sources"] = {**reg["sources"], "reactions": {"complexation": {"rate": 1000.0, "unit": "1/s"}},
                      "mass_fractions": fractions}
    (row,) = catalog.parameters(index, reg, {"processes": {}}, "complexation")[1]
    assert row["href_hash"] == "#param=scalars:complexation_rate" and "2 reactions" in row["name"]
    rows = catalog.parameters(index, reg, {"processes": {}}, "mass_fractions")[1]
    assert [(r["id"], r["follow"], r["src_rec"]["label"]) for r in rows] == [("rna", True, "RNA"), ("dna", True, "DNA")]
    page = (Path(catalog.__file__).parent / "static" / "index.html").read_text(encoding="utf-8")
    assert "r.follow && r.src_rec" in page and "data-follow-label" in page
