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
