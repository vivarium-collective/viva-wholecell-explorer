"""How a model id maps to EcoCyc (the v2ecoli builders' ecocyc_ref), on synthetic ids: no model needed."""
from viva_wholecell_explorer_builders.v2ecoli.names import ECOCYC_URL, ecocyc_ref


def test_a_model_construct_gets_a_note_and_no_link():
    ec = ecocyc_ref("pool_X", "other", set(), constructs={"pool_X"})
    assert ec["url"] is None and ec["id"] is None and ec["note"]


def test_a_phosphorylated_form_links_itself_and_its_unphosphorylated_form():
    ec = ecocyc_ref("PHOSPHO-Y", "modified protein", set(), unphosphorylated={"PHOSPHO-Y": "Y-MONOMER"})
    assert ec["url"] == ECOCYC_URL.format("PHOSPHO-Y")
    assert ec["also"] == {"id": "Y-MONOMER", "url": ECOCYC_URL.format("Y-MONOMER")}
    assert "Y-MONOMER" in ec["note"]


def test_an_ordinary_id_is_its_own_ecocyc_frame():
    ec = ecocyc_ref("Z-CPLX", "complex", set(), constructs={"pool_X"}, unphosphorylated={"PHOSPHO-Y": "Y-MONOMER"})
    assert ec == {"id": "Z-CPLX", "url": ECOCYC_URL.format("Z-CPLX"), "note": None}
