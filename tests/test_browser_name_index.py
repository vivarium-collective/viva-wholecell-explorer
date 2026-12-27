"""v2ecoli Explorer name index: everyday names must resolve to the right species.

The text-normalisation tests need nothing. The resolution tests build the index
from a ParCa cache (``V2ECOLI_CACHE_DIR``, default ``out/cache``) and skip when
none is present.
"""
import json
import os
import threading
import urllib.request
from pathlib import Path

import pytest

from viva_wholecell_explorer.name_index import (
    NameIndex, base_of, clean, compartment_of, key, loose_key, stem,
)

CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))


# --------------------------------------------------------------------------- #
# normalisation (no cache needed)
# --------------------------------------------------------------------------- #

def test_clean_strips_markup_and_spells_greek():
    assert clean("<i>trans</i>-1,2-diol") == "trans-1,2-diol"
    assert clean("&beta;-D-glucose") == "beta-D-glucose"
    assert clean("σ70") == "sigma70"


def test_loose_key_drops_only_hyphenated_stereo_prefixes():
    assert loose_key("beta-D-glucose") == "glucose"
    assert loose_key("L-alanine") == "alanine"
    # "dATP" has no hyphen: it must not collapse onto ATP.
    assert loose_key("dATP") == key("dATP") == "datp"


def test_stem_joins_ribosome_and_ribosomal():
    assert stem("ribosome") == stem("ribosomal")


def test_species_id_parts():
    assert base_of("ATP[c]") == "ATP"
    assert compartment_of("ATP[p]") == "p"
    assert base_of("PD03831") == "PD03831"


# --------------------------------------------------------------------------- #
# resolution against a real cache
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def index(tmp_path_factory):
    if not (CACHE / "simData.cPickle").exists() or not (CACHE / "initial_state.json").exists():
        pytest.skip(f"no ParCa cache at {CACHE} (set V2ECOLI_CACHE_DIR)")
    from viva_wholecell_explorer.name_index import load_or_build      # built by the model's code, as the Explorer does
    return load_or_build(CACHE, index_dir=tmp_path_factory.mktemp("names"))


def top(index, q):
    results = index.search(q, limit=5)
    assert results, f"no results for {q!r}"
    return results[0]


@pytest.mark.parametrize("query, expected", [
    ("DnaA", "PD03831"),          # protein name
    ("dnaA", "PD03831"),          # gene symbol
    ("b3702", "PD03831"),         # b-number
    ("ECK3694", "PD03831"),       # ECK number
    ("dnaaa", "PD03831"),         # typo
    ("ATP", "ATP"),
    ("ppGpp", "GUANOSINE-5DP-3DP"),
    ("glucose", "GLC"),           # the glucose the medium supplies, not a stereo look-alike
    ("alanine", "L-ALPHA-ALANINE"),
    ("tryptophan", "TRP"),
    ("oxygen", "OXYGEN-MOLECULE"),
    ("30S ribosome", "CPLX0-3953"),  # needs ribosome ~ ribosomal
    ("RNA polymerase", "APORNAP-CPLX"),
    ("sigma 70", "RPOD-MONOMER"),
])
def test_everyday_names_resolve(index, query, expected):
    assert top(index, query)["id"] == expected


def test_compartments_are_listed_per_species(index):
    atp = index.entity("ATP")
    tags = {c["tag"]: c for c in atp["compartments"]}
    assert {"c", "p", "e"} <= set(tags)
    assert tags["c"]["species"] == "ATP[c]"
    assert tags["c"]["label"] == "cytosol"
    assert all(isinstance(c["count"], int) and c["count"] >= 0 for c in atp["compartments"])


def test_medium_concentration_is_attached(index):
    """A molecule in the medium carries its concentration there, or is marked unlimited (whichever
    molecules the model's medium has)."""
    in_medium = [e for e in index.entries.values() if e.get("in_medium")]
    assert in_medium
    for e in index.entries.values():
        if e.get("in_medium"):
            assert e["medium_unlimited"] or e["medium_mM"] > 0, e["name"]
        else:
            assert e.get("medium_mM") is None and not e.get("medium_unlimited"), e["name"]


def test_unique_molecules_are_searchable(index):
    ids = [r["id"] for r in index.search("ribosome", limit=5)]
    assert "unique:active_ribosome" in ids


def test_names_outside_the_model_are_flagged_not_dropped(index):
    absent = [e for e in index.entries.values() if not e["in_model"] and not e.get("reaction_only")]
    assert absent, "expected EcoCyc names that are not model species"
    assert all(not e["compartments"] for e in absent)


def test_names_only_reactions_use_are_never_counted_species(index):
    """Their own pages (in reactions only): each is named by a reaction, and none is a species the model counts."""
    counted = {c["species"] for e in index.entries.values() if not e.get("reaction_only") for c in e["compartments"]}
    named = {sp for r in index.reactions.values() for sp in list(r["stoich"]) + list(r["catalysts"])}
    only = [e for e in index.entries.values() if e.get("reaction_only")]
    for e in only:
        species = {c["species"] for c in e["compartments"]}
        assert species <= named and not species & counted, e["name"]
        assert e["total_count"] is None and e["n_reactions"] + e["n_catalyzed"] > 0


def test_in_model_outranks_absent(index):
    results = index.search("glucose", limit=12)
    flags = [r["in_model"] for r in results]
    assert flags == sorted(flags, reverse=True)


def test_every_bulk_species_is_indexed_once(index):
    species = [c["species"] for e in index.entries.values() if not e.get("reaction_only") for c in e["compartments"]]
    assert len(species) == len(set(species)) == index.meta["n_species"]


def test_save_load_round_trip(index, tmp_path):
    path = tmp_path / "idx.json"
    index.save(path)
    again = NameIndex.load(path)
    assert again.meta == index.meta
    assert again.search("DnaA", 3) == index.search("DnaA", 3)


def test_server_endpoints(index):
    from viva_wholecell_explorer.server import make_server
    srv = make_server(index, port=0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        r = json.load(urllib.request.urlopen(f"{base}/api/search?q=glucose&limit=3"))
        assert [x["id"] for x in r["results"]] == [x["id"] for x in index.search("glucose", limit=3)]
        e = json.load(urllib.request.urlopen(f"{base}/api/entity?id=PD03831"))
        assert e["gene_names"] == index.entity("PD03831")["gene_names"]
        page = urllib.request.urlopen(f"{base}/").read().decode()
        assert 'id="q"' in page
    finally:
        srv.shutdown()


# --------------------------------------------------------------------------- #
# reactions
# --------------------------------------------------------------------------- #

def _sides(r):
    return ({p["id"] for p in r["left"]}, {p["id"] for p in r["right"]})


def test_an_entitys_reactions_are_every_reaction_it_takes_part_in(index):
    """A molecule's page lists every reaction with it in the stoichiometry, each side as written.
    Checked on DnaA and on a spread of molecules (which reactions they have is the model's)."""
    picks = ["PD03831"] + sorted(e for e, x in index.entries.items() if x["in_model"] and x["n_reactions"])[::300]
    for eid in picks:
        listed = {r["id"]: r for r in index.reactions_of(eid) if r["role"] != "catalyst"}
        assert set(listed) == {rid for rid, r in index.reactions.items() if eid in {base_of(s) for s in r["stoich"]}}, eid
        for rid, r in listed.items():
            st = index.reactions[rid]["stoich"]
            assert _sides(r) == ({base_of(s) for s, c in st.items() if c < 0}, {base_of(s) for s, c in st.items() if c > 0}), rid


def test_reaction_directions_are_the_models(index):
    """A reaction the model has only as "X (reverse)" keeps the direction it runs (not flipped
    back, not marked reversible); a forward / reverse pair is one reversible reaction. For every
    metabolic reaction in the model (which ones run which way is its own business)."""
    from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data  # the ground truth
    sd = load_sim_data(CACHE / "simData.cPickle")
    stoich = sd.process.metabolism.reaction_stoich
    ids = set(map(str, stoich))
    only_reverse = [r[: -len(" (reverse)")] for r in ids if r.endswith(" (reverse)") and r[: -len(" (reverse)")] not in ids]
    pairs = [r for r in ids if not r.endswith(" (reverse)") and f"{r} (reverse)" in ids]
    assert only_reverse and pairs
    for rid in only_reverse:
        r = index.reactions[rid]
        assert not r["reversible"], rid
        assert r["stoich"] == {str(k): float(v) for k, v in stoich[f"{rid} (reverse)"].items()}, rid
    for rid in pairs:
        assert f"{rid} (reverse)" not in index.reactions and index.reactions[rid]["reversible"], rid


def test_enzyme_lists_the_reactions_it_catalyses(index):
    rs = index.reactions_of("PGK")
    assert any(r["id"] == "PHOSGLYPHOS-RXN" and r["role"] == "catalyst" for r in rs)


def test_complex_lists_its_formation_with_subunits(index):
    r = next(r for r in index.reactions_of("CPLX0-3953") if r["role"] == "produced")
    assert r["type"] == "complexation"
    left = {p["short"] for p in r["left"]}
    assert {"RpsA", "RpsB"} <= left            # short labels, not obsolete synonyms


def test_transport_is_its_own_role(index):
    roles = {r["role"] for r in index.reactions_of("GLC")}
    assert "transported" in roles


def test_reaction_count_matches_the_list(index):
    for eid in ("ATP", "GLC", "PD03831", "CPLX0-3953"):
        e = index.entries[eid]
        listed = [r for r in index.reactions_of(eid) if r["role"] != "catalyst"]
        assert len(listed) == e["n_reactions"]


def test_saved_index_is_keyed_on_cache_and_code(index, tmp_path):
    """Built once per model build and model code (builders.view_path), and read back after."""
    from viva_wholecell_explorer import builders, checkout
    from viva_wholecell_explorer.name_index import load_or_build
    a = load_or_build(CACHE, index_dir=tmp_path)
    assert a.meta["sim_data_sha256"]
    (saved,) = (tmp_path / "views").glob("name_index_*.json")
    assert saved.name.startswith("name_index_" + a.meta["sim_data_sha256"][:16])
    assert builders.model_code_hash(checkout.default())[:8] in saved.name
    b = load_or_build(CACHE, index_dir=tmp_path)      # reuses, does not rebuild
    assert b.meta == a.meta and len(list((tmp_path / "views").glob("name_index_*.json"))) == 1


# --------------------------------------------------------------------------- #
# EcoCyc references
# --------------------------------------------------------------------------- #

def test_ecocyc_ids_for_model_species(index):
    dnaa = index.entity("PD03831")
    assert dnaa["ecocyc"]["id"] == "PD03831" and "object=PD03831" in dnaa["ecocyc"]["url"]
    assert dnaa["gene"]["id"] == "EG10235" and dnaa["gene"]["symbol"] == "dnaA"


def test_model_only_names_link_to_the_right_ecocyc_object(index):
    # cistron RNA -> its gene; charged tRNA -> the tRNA
    assert index.entity("EG10016_RNA")["ecocyc"]["id"] == "EG10016"
    assert index.entity("charged-alaT-tRNA")["ecocyc"]["id"] == "alaT-tRNA"


def test_ids_without_an_ecocyc_object_get_no_link(index):
    for eid in ("glycogen-monomer", "unique:active_ribosome"):
        ec = index.entity(eid)["ecocyc"]
        assert ec["url"] is None and ec["note"]


def test_reaction_links_use_the_ecocyc_base_reaction(index):
    rs = {r["id"]: r for r in index.reactions_of("GLC")}
    r = next(r for rid, r in rs.items() if rid.startswith("GLUCOKIN-RXN-"))
    assert r["ecocyc"]["id"] == "GLUCOKIN-RXN"
    # complexation / equilibrium / two-component ids are model ids: no reaction link, for any of them
    model_ids = [r for r in index.reactions.values() if r["type"] != "metabolic"]
    assert model_ids and all(r["ecocyc"]["url"] is None for r in model_ids)


def test_reaction_search(index):
    hits = [rid for _, rid, _ in index.search_reactions("pyruvate kinase")]
    assert "PEPDEPHOS-RXN" in hits                     # by enzyme name
    assert index.search_reactions("ATPSYN-RXN")[0][:2] == (0, "ATPSYN-RXN")
    assert not [h for h in index.search_reactions("pyruvate") if h[0] >= 2]   # one molecule name: no equation flood
    assert "→" in index.reaction_text("PEPDEPHOS-RXN")
    assert "[c]" in index.reaction_text("PEPDEPHOS-RXN")                # every species carries its compartment


def test_rna_and_transcription_unit_search(index):
    """Kind words narrow the results; a gene's RNA id and symbol reach the
    transcription units that carry it; an RNA gene's symbol finds its RNA."""
    # the units that carry dnaG, as the index has them (which units those are is the model's)
    units = {eid for eid, e in index.entries.items() if e["kind"] == "transcription unit" and ["carries", "dnaG"] in e["texts"]}   # as saved (JSON)
    assert units
    hits = index.search("dnaG mRNA")
    assert hits and all(h["kind"] in ("mRNA", "transcription unit") for h in hits)
    assert any(h["id"] in units for h in hits)
    assert index.search("EG10239_RNA")[0]["id"] in units
    assert index.search("alaT")[0]["id"] == "alaT-tRNA"
    assert all(h["kind"] in ("tRNA", "charged tRNA") for h in index.search("alaT tRNA"))
    top = index.search("dnaG")
    assert top[0]["kind"] == "protein" and any(h["id"] in units for h in top)


def test_transport_reactions_say_what_crosses_which_membrane(index):
    """A transport reaction uses a molecule up in one compartment and makes it in another; moves()
    reports that, as written, for every reaction on the model's transport list. A reaction within
    one compartment moves nothing."""
    from viva_wholecell_explorer.catalog import query, reactions
    transport = [rid for rid, r in index.reactions.items() if r.get("transport")]
    assert transport
    for rid in transport:
        st = index.reactions[rid]["stoich"]
        for m in index.moves(rid):
            assert st.get(f"{m['id']}[{m['from']}]", 0) < 0 < st.get(f"{m['id']}[{m['to']}]", 0), (rid, m)
            assert m["membrane"] == "-".join(sorted({m["from"], m["to"]}))
    within = next(rid for rid, r in index.reactions.items()
                  if r["type"] == "metabolic" and len({compartment_of(s) for s in r["stoich"]}) == 1)
    assert index.moves(within) == []
    _, rows, _, summary = reactions(index, {"sources": {}})
    n = summary["transport"]
    assert n == query(rows, filters=["transport"])[0] > 0
    outer, inner = query(rows, filters=["mv:e-p"])[0], query(rows, filters=["mv:c-p"])[0]
    both = query(rows, filters=["mv:e-p", "mv:c-p"])[0]            # any-of within the membrane group
    assert max(outer, inner) <= both <= outer + inner


def test_transport_is_the_models_list_and_crossings_are_separate(index):
    """Transport is ParCa's own list (sim_data metabolism.transport_reactions, reverse copies
    folded); a reaction that converts the molecule as it crosses (PTS, an ABC releasing another
    sugar form) is the Explorer's separate 'crosses' class; an enzyme working at a membrane is
    neither. Each crossing's molecules are as its stoichiometry has them."""
    from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data  # the ground truth
    sd = load_sim_data(CACHE / "simData.cPickle")
    model = {str(r)[: -len(" (reverse)")] if str(r).endswith(" (reverse)") else str(r)
             for r in sd.process.metabolism.transport_reactions}
    assert {r for r in index.reactions if index.moves(r)} == model
    assert not any(index.crossing(r) for r in model)
    crossings = {rid: index.crossing(rid) for rid in index.reactions}
    crossings = {rid: x for rid, x in crossings.items() if x}
    assert crossings
    for rid, x in crossings.items():
        st = index.reactions[rid]["stoich"]
        assert x["from"] != x["to"], rid
        for m in x["taken"]:
            assert st.get(f"{m['id']}[{x['from']}]", 0) < 0, (rid, m)
        for m in x["given"]:
            assert st.get(f"{m['id']}[{x['to']}]", 0) > 0, (rid, m)
        assert not {m["id"] for m in x["given"]} & {m["id"] for m in x["taken"]}, rid
    # an enzyme at a membrane: its soluble species in one compartment, the rest membrane ([i])
    at_membrane = [rid for rid, r in index.reactions.items() if r["type"] == "metabolic" and not r.get("transport")
                   and "i" in {compartment_of(s) for s in r["stoich"]}
                   and len({compartment_of(s) for s in r["stoich"]} - {"i"}) == 1]
    assert at_membrane
    for rid in at_membrane:
        assert index.crossing(rid) is None and index.moves(rid) == [], rid


def test_compartment_checks_follow_their_rules(index):
    """The three compartment checks, each on a reaction made for it from the model's own
    two-component table: a two-component ligand put in the periplasm in someone else's reaction
    (ligand rule), the same in the system's own sensing reaction with its sensor out of the
    membrane (a note), and with no ligand rule a lone stray species. On the model itself, every
    warning raised follows its rule (which reactions have one is the model's business: ParCa puts
    DnaA hydrolysis's Pi in the periplasm today, and fixing that must not fail this test)."""
    tcs = index._two_component_systems()
    t = next(x for x in tcs if x["ligand"] and x["hk"])
    lig, hk = t["ligand"], t["hk"]
    made = {"TEST-LIGAND-RXN": {"A-TEST[c]": -1, "B-TEST[c]": -1, f"{lig}[p]": 1},
            "TEST-SENSOR-RXN": {f"{hk}[c]": -1, f"{lig}[p]": -1, "C-TEST[c]": 1}}
    for rid, st in made.items():
        index.reactions[rid] = {"type": "equilibrium", "stoich": st, "reversible": True, "catalysts": [],
                                "base": rid, "transport": False, "ecocyc": {"id": None, "url": None, "note": None}}
    saved = index._tcs
    try:
        (c,) = index.compartment_checks("TEST-LIGAND-RXN")
        assert (c["level"], c["rule"], c["species"]) == ("warn", "ligand", f"{lig}[p]")
        assert c["source"]["file"] == "two_component_systems.tsv"
        assert [x["rule"] for x in index.compartment_checks("TEST-SENSOR-RXN")] == ["sensor"]
        index._tcs = []
        assert [x["rule"] for x in index.compartment_checks("TEST-LIGAND-RXN")] == ["stray"]
    finally:
        index._tcs = saved
        for rid in made:
            del index.reactions[rid]
    ligands = {x["ligand"] for x in tcs}
    for rid, r in index.reactions.items():
        for c in index.compartment_checks(rid):
            if c["rule"] == "ligand":
                assert r["type"] == "equilibrium" and compartment_of(c["species"]) == "p", rid
                assert base_of(c["species"]) in ligands, rid
            elif c["rule"] == "stray":
                sol = [s for s in r["stoich"] if compartment_of(s) in index.SOLUBLE]
                assert [compartment_of(s) for s in sol].count(compartment_of(c["species"])) == 1, rid


def test_unlimited_medium_components_are_valid_json(index):
    """Water, O2, CO2 and trace ions are unlimited in the medium (inf in
    sim_data). JSON has no infinity: an inf here made the browser reject the
    molecule's whole reply and left its page blank."""
    import json
    import math
    unlimited = sorted(b for b, e in index.entries.items() if e.get("medium_unlimited"))
    assert unlimited                                   # whichever the model's medium leaves unlimited
    for b, e in index.entries.items():
        v = e.get("medium_mM")
        assert v is None or math.isfinite(v), b
    for b in unlimited:
        json.dumps(index.entity(b), allow_nan=False)


def test_server_json_never_sends_infinity():
    import json
    from viva_wholecell_explorer.server import _finite
    obj = {"a": float("inf"), "b": [1.0, float("nan"), {"c": -float("inf")}], "d": "x"}
    assert json.loads(json.dumps(_finite(obj), allow_nan=False)) == {"a": None, "b": [1.0, None, {"c": None}], "d": "x"}


def test_an_explorer_started_with_no_runs_picks_up_one_recorded_later(index, tmp_path, monkeypatch):
    # an empty run registry is falsy (a dict); it was swapped for a plain dict, so a run recorded
    # after the Explorer started never appeared, and no workbench run's generation could be opened
    from viva_wholecell_explorer.server import Model, Models, RunRegistry, make_server
    seen = []
    monkeypatch.setattr(RunRegistry, "refresh", lambda self: seen.append(len(self)) or self)
    models = Models(Model(index.meta.get("cache_dir", "."), index=index))
    runs = RunRegistry(dirs=[tmp_path], models=models)
    assert len(runs) == 0
    srv = make_server(port=0, runs=runs, models=models)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        json.load(urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/api/runs"))
        assert seen, "the empty registry was replaced: /api/runs never looked for new runs"
    finally:
        srv.shutdown()


def test_the_models_own_pools_get_no_ecocyc_link(index):
    """The pools the model keeps for its own accounting (sim_data's polymerized subunits, the full
    chromosome) have no EcoCyc object: a note, not a dead link."""
    from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data
    from viva_wholecell_explorer_builders.v2ecoli.names import base_of
    sd = load_sim_data(CACHE / "simData.cPickle")
    pools = {base_of(str(x)) for g in ("polymerized_ntps", "polymerized_dntps", "polymerized_amino_acids")
             for x in getattr(sd.molecule_groups, g)}
    pools.add(base_of(str(sd.molecule_ids.full_chromosome)))
    present = [p for p in sorted(pools) if p in index.entries]
    assert present
    for p in present:
        ec = index.entity(p)["ecocyc"]
        assert ec["url"] is None and "model construct" in ec["note"], p


def test_phosphorylated_forms_also_link_their_unphosphorylated_form(index):
    """Each phosphorylated two-component form the model makes keeps its own link and also names the
    form its two-component table starts from (EcoCyc may file it only there)."""
    import json
    from viva_wholecell_explorer_builders.v2ecoli.simdata import default_flat_dir
    from viva_wholecell_explorer_builders.v2ecoli.name_index import _read_tsv
    want = {}
    for r in _read_tsv(default_flat_dir() / "two_component_systems.tsv"):
        m = json.loads(r["molecules"])
        want.update({v: m[k[len("PHOSPHO-"):]] for k, v in m.items()
                     if k.startswith("PHOSPHO-") and k[len("PHOSPHO-"):] in m})
    present = {p: b for p, b in want.items() if p in index.entries}
    assert present
    for p, b in present.items():
        ec = index.entity(p)["ecocyc"]
        assert ec["id"] == p and ec["also"]["id"] == b and b in ec["note"], p


def test_no_id_missing_from_the_ecocyc_release_is_linked(index):
    """Ids the shipped list says the EcoCyc release lacks are named, with a note, never linked."""
    from viva_wholecell_explorer_builders.v2ecoli.ecocyc_release import missing_set
    missing, release = missing_set()
    assert missing and release
    for e in index.entries.values():
        ec = e.get("ecocyc") or {}
        if ec.get("id") in missing:
            assert ec["url"] is None and ec["note"], ec["id"]
        if (ec.get("also") or {}).get("id") in missing:
            assert ec["also"]["url"] is None, ec["also"]["id"]


def test_a_cell_the_tables_write_null_is_no_name():
    from viva_wholecell_explorer_builders.v2ecoli.name_index import _unstring
    assert [_unstring(x) for x in ('"abc"', "null", '""', None, '"nullA"')] == ["abc", "", "", "", "nullA"]
