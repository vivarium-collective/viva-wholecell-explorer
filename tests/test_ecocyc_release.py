"""The versioned list of ids not in an EcoCyc release (ecocyc_release.py), on synthetic files."""
import json

from viva_wholecell_explorer_builders.v2ecoli import ecocyc_release as er
from viva_wholecell_explorer_builders.v2ecoli.names import ecocyc_ref


def _release(tmp_path, version, objects):
    d = tmp_path / f"ecocyc-{version}"
    d.mkdir()
    for fname, ids in objects.items():
        (d / fname).write_text(f"# Version: {version}\n" + "".join(f"UNIQUE-ID - {i}\nCOMMON-NAME - x\n//\n" for i in ids),
                               encoding="latin-1")
    return d


def test_the_list_names_every_id_the_index_names_that_the_release_lacks(tmp_path):
    rel = _release(tmp_path, "31.5", {"compounds.dat": ["GLC", "ATP"], "genes.dat": ["EG1"], "reactions.dat": ["RXN-1"],
                                      "pubs.dat": ["PUB-RETIRED"]})
    index = {"entries": {
        "GLC": {"kind": "metabolite", "ecocyc": {"id": "GLC", "url": "u"}},
        "OLD": {"kind": "metabolite", "ecocyc": {"id": "OLD", "url": None}},           # unlinked, still checked
        "P-X": {"kind": "modified protein", "ecocyc": {"id": "P-X", "also": {"id": "X"}}},
        "PUB-RETIRED": {"kind": "metabolite", "ecocyc": {"id": "PUB-RETIRED", "url": "u"}},   # pubs.dat is not objects
        "G": {"kind": "protein", "ecocyc": {"id": "ATP"}, "gene": {"id": "EG2"}},
        "unique:r": {"kind": "unique molecule", "ecocyc": {"id": "never-checked"}}},
        "reactions": {"r1": {"ecocyc": {"id": "RXN-1"}}, "r2": {"ecocyc": {"id": "RXN-2"}}}}
    p = tmp_path / "index.json"
    p.write_text(json.dumps(index))
    out = tmp_path / "missing.json"
    assert er.main(["--ecocyc-dir", str(rel), "--name-index", str(p), "--out", str(out)]) == 0
    got = json.loads(out.read_text())
    assert got["ecocyc_version"] == "31.5"
    assert got["ids"] == {"molecules": ["OLD", "P-X", "PUB-RETIRED", "X"], "genes": ["EG2"], "reactions": ["RXN-2"]}
    ids, version = er.missing_set(got)
    assert version == "31.5" and ids == {"OLD", "P-X", "PUB-RETIRED", "X", "EG2", "RXN-2"}


def test_an_id_on_the_list_is_named_but_not_linked():
    ec = ecocyc_ref("OLD", "metabolite", set(), missing={"OLD"}, release="31.5")
    assert ec["id"] == "OLD" and ec["url"] is None and "31.5" in ec["note"]
    ec = ecocyc_ref("P-X", "modified protein", set(), unphosphorylated={"P-X": "X"}, missing={"P-X"}, release="31.5")
    assert ec["url"] is None and ec["also"]["url"] and "X" in ec["note"]


def test_the_current_release_is_read_from_biocycs_public_list():
    for version in ("30.0", "31.5", "29"):
        page = f"<p>BioCyc collection as of August 06, 2026 (version {version}, 20,123 PGDBs)</p>"
        assert er.latest_release(page) == version
    assert er.latest_release("<html>no such line</html>") is None


def test_the_shipped_list_says_which_release_it_is_from():
    data = er.load()
    assert data["ecocyc_version"] and data["generated"] and set(data["ids"]) == {"molecules", "genes", "reactions"}


def test_the_genes_of_the_genome_page_are_checked_too():
    """Those the model does not simulate are named by no other page: one the release lacks is listed with the genes."""
    from viva_wholecell_explorer_builders.v2ecoli import ecocyc_release as R
    genes = R.genome_genes({"cistrons": [{"gene_id": "a"}]}) | R.genome_genes({"genome": {"other_genes": [{"id": "b"}, {"id": "c"}]}})
    assert genes == {"a", "b", "c"}
    assert R.missing({"entries": {"m": {"kind": "metabolite", "gene": {"id": "d"}}}}, {"a", "c"}, genes)["genes"] == ["b", "d"]


def test_a_new_list_rebuilds_the_views_that_read_it(tmp_path, monkeypatch):
    """The builders' data files count as their code does: the list alone changes with a new release."""
    from viva_wholecell_explorer import builders
    (tmp_path / "b.py").write_text("x = 1")
    (tmp_path / "list.json").write_text("[1]")
    monkeypatch.setattr(builders, "_source_dir", lambda: tmp_path)
    monkeypatch.setattr(builders, "_HASHES", {})
    first = builders.builders_hash()
    builders._HASHES.clear()
    assert builders.builders_hash() == first
    (tmp_path / "list.json").write_text("[2]")
    builders._HASHES.clear()
    assert builders.builders_hash() != first
