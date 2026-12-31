"""Pairing two models' molecules, reactions and processes (``matching.py``), and marking the lists with them
(``catalog.overlay_model``): one to one only, each pair with what it rests on, ambiguity listed not guessed."""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from viva_wholecell_explorer import catalog as catalog_mod
from viva_wholecell_explorer import matching as M


@pytest.fixture(autouse=True)
def complexes_as_entries(monkeypatch):
    """The Complexes list's rows: here, simply the complex entries."""
    monkeypatch.setattr(catalog_mod, "complexes", lambda index, reg, *a, **k: (
        [], [{"id": k} for k, e in index.entries.items() if e.get("kind") == "complex"], [], {}))


def _side(proteins, metabolites, complexes, tus, tfs, reactions, processes, same_scheme=False):
    """A model's views, from plain lists:
    proteins: {monomer: gene symbol}; metabolites: {id: (name, [synonyms])}; complexes: {id: [(monomer, n)]};
    tus: {id: [monomer whose gene it carries]}; tfs: {id: gene symbol}; reactions: {id: {species: coef}};
    processes: {key: label}."""
    entries, cistrons, monomers = {}, [], {}
    for m, sym in proteins.items():
        gid = f"gene-{m}"
        entries[m] = {"kind": "protein", "in_model": True, "name": m, "gene": {"id": gid, "symbol": sym}}
        monomers[m] = {"cistron": len(cistrons)}
        cistrons.append({"gene_id": gid})
    for i, (name, syn) in metabolites.items():
        entries[i] = {"kind": "metabolite", "in_model": True, "name": name,
                      "texts": [["name", name]] + [["synonym", s] for s in syn]}
    for c in complexes:
        entries[c] = {"kind": "complex", "in_model": True, "name": c}
    gene_cistron = {m: monomers[m]["cistron"] for m in proteins}
    reg = {"monomers": monomers, "cistrons": cistrons,
           "tus": [{"id": f"{t}[c]", "cistrons": [gene_cistron[m] for m in ms]} for t, ms in tus.items()],
           "tfs": [{"id": t, "gene": g} for t, g in tfs.items()],
           "complexes": {c: [{"monomer": m, "n": n} for m, n in subs] for c, subs in complexes.items()}}
    index = SimpleNamespace(entries=entries, reactions={r: {"stoich": st} for r, st in reactions.items()})
    cat = {"processes": {k: {"label": v} for k, v in processes.items()}}
    return M.Side(index, reg, cat, same_scheme)


def _a(**over):
    base = dict(
        proteins={"A_DnaA": "dnaA", "A_PfkA": "pfkA", "A_X1": "shared", "A_Lone": "loneA"},
        metabolites={"ATP": ("ATP", []), "PYR": ("pyruvate", ["2-oxopropanoate"]), "CA": ("Ca2+", ["calcium"]),
                     "ONLY_A": ("something", [])},
        complexes={"A_PFK2": [("A_PfkA", 2)], "A_PFK4": [("A_PfkA", 4)]},
        tus={"A_TU1": ["A_DnaA"], "A_TU2": ["A_DnaA", "A_PfkA"]},
        tfs={"A_TF": "fur", "A_TF2": "lexA"},
        reactions={"A_R1": {"ATP[c]": -1, "PYR[c]": 1}, "A_R2": {"ATP[c]": -2, "PYR[c]": 1}},
        processes={"agents/0/ecoli-metabolism": "metabolism", "agents/0/ecoli-division": "division"})
    base.update(over)
    return _side(**base)


def _b(**over):
    base = dict(
        proteins={"B_dnaA": "DnaA", "B_pfk": "pfkA", "B_X1": "shared", "B_X2": "shared", "B_Only": "onlyB"},
        metabolites={"atp": ("ATP", []), "pyr": ("2-oxopropanoate", []), "ca2": ("calcium", []), "only_b": ("other", [])},
        complexes={"B_PFK2": [("B_pfk", 2)], "B_PFK3": [("B_pfk", 3)]},
        tus={"B_TU1": ["B_dnaA"], "B_TU2": ["B_dnaA", "B_pfk"]},
        tfs={"B_TF": "fur, yfhA"},
        reactions={"R_ok": {"atp[c]": -1, "pyr[c]": 1}, "R_other": {"atp[c]": -3, "pyr[c]": 1}},
        processes={"metabolism": "Metabolism", "ftsz": "FtsZ ring"})
    base.update(over)
    return _side(**base)


def test_one_to_one_pairs_only_unambiguous_keys():
    pairs, amb_a, amb_b = M.one_to_one({"a1": {"k1"}, "a2": {"k2"}, "a3": {"k3"}, "a4": {"k4", "k5"}},
                                       {"b1": {"k1"}, "b2": {"k2"}, "b2x": {"k2"}, "b4": {"k4"}, "b5": {"k5"}})
    assert pairs == {"a1": "b1"}
    assert amb_a == {"a2", "a4"} and amb_b == {"b2", "b2x", "b4", "b5"}


def test_each_list_pairs_by_its_own_basis():
    m = M.match(_a(), _b())
    pairs = lambda k: {a: (v["id"], v["basis"]) for a, v in m[k]["pairs"].items()}
    assert pairs("proteins") == {"A_DnaA": ("B_dnaA", M.BASIS["gene"]), "A_PfkA": ("B_pfk", M.BASIS["gene"])}
    assert "A_X1" in m["proteins"]["ambiguous_a"] and {"B_X1", "B_X2"} <= set(m["proteins"]["ambiguous_b"])
    assert pairs("metabolites") == {"ATP": ("atp", M.BASIS["name"]), "PYR": ("pyr", M.BASIS["synonym"]),
                                    "CA": ("ca2", M.BASIS["synonym"])}
    # complexes: the matched subunit in the same number only
    assert pairs("complexes") == {"A_PFK2": ("B_PFK2", M.BASIS["subunits"])}
    assert pairs("tus") == {"A_TU1[c]".removesuffix("[c]"): ("B_TU1", M.BASIS["genes"]),
                            "A_TU2": ("B_TU2", M.BASIS["genes"])}
    assert pairs("tfs") == {"A_TF": ("B_TF", M.BASIS["gene"])}
    # reactions: the matched participants with the same coefficients only
    assert pairs("reactions") == {"A_R1": ("R_ok", M.BASIS["participants"])}
    assert pairs("processes") == {"process:agents/0/ecoli-metabolism": ("process:metabolism", M.BASIS["process"])}


def test_what_is_unmatched_is_listed_on_each_side():
    m = M.match(_a(), _b())
    for kind, v in m.items():
        a_ids, b_ids = set(_a().ids(kind)), set(_b().ids(kind))
        assert set(v["pairs"]) | set(v["only_a"]) == a_ids and not set(v["pairs"]) & set(v["only_a"])
        taken = {p["id"] for p in v["pairs"].values()}
        assert taken | {x["id"] for x in v["only_b"]} == b_ids and not taken & {x["id"] for x in v["only_b"]}
        assert v["n_a"] == len(a_ids) and v["n_b"] == len(b_ids)


def test_same_ids_pair_only_when_the_models_share_a_scheme():
    a = _a(proteins={"P": "sym1"}, tus={}, complexes={})
    b = _b(proteins={"P": "sym2"}, tus={}, complexes={})
    assert M.match(a, b)["proteins"]["pairs"] == {}                       # one id, two schemes: a coincidence
    a.same_scheme = b.same_scheme = True
    assert M.match(a, b)["proteins"]["pairs"] == {"P": {"id": "P", "name": "P", "basis": M.BASIS["id"]}}


def test_a_model_matches_itself_entirely():
    a = _a()
    for side in (a,):
        side.same_scheme = True
    b = _a()
    b.same_scheme = True
    s = M.summary(M.match(a, b))
    assert all(v["only_a"] == 0 and v["only_b"] == 0 and v["ambiguous"] == 0 for v in s.values()), s


# ---- the lists, marked

def test_a_list_is_marked_with_its_matches_and_lists_them_first():
    m = M.match(_a(), _b())["proteins"]
    ids = ["A_Lone", "A_DnaA", "A_X1", "A_PfkA"]
    built = ([catalog_mod.col("name", "Protein", "link")], [{"id": i, "name": i} for i in ids], [], {"total": len(ids)})
    cols, rows, filters, summary = catalog_mod.overlay_model(built, m, "model A", "model B")
    assert [c["key"] for c in cols][:2] == ["name", "vs"]
    got = {r["id"]: r for r in rows}
    assert got["A_DnaA"]["vs_match"] and got["A_DnaA"]["vs_id"] == m["pairs"]["A_DnaA"]["id"]
    assert got["A_Lone"]["vs_match"] is False and got["A_Lone"]["vs_basis"] is None
    assert got["A_X1"]["vs_match"] is False and got["A_X1"]["vs_basis"]                  # ambiguous: says so
    assert summary["vs_both"] == len(m["pairs"]) and summary["vs_only"] == len(ids) - len(m["pairs"])
    assert summary["vs_other_only"] == len(m["only_b"])
    assert {f["key"] for f in filters} == {"vs_both", "vs_only"}
    total, page = catalog_mod.query(rows, sort="name", desc=False)
    assert [r["vs_match"] for r in page] == sorted((r["vs_match"] for r in page), reverse=True)   # matched first
    assert catalog_mod.query(rows, filters=["vs_both"])[0] == summary["vs_both"]
    assert catalog_mod.query(rows, filters=["vs_only"])[0] == summary["vs_only"]


def test_forms_of_one_protein_are_told_apart_by_their_cofactors():
    """DnaA-ATP and DnaA-ADP each hold one DnaA: the ATP or ADP their formation binds tells them apart. One
    model writes it into the formation reaction; the other lists it as the complex's components. A form
    also made another way (DnaA-ATP hydrolysed to DnaA-ADP) is matched by the reaction binding its own
    subunits."""
    a = _a(proteins={"A_D": "dnaA"}, complexes={"A_DATP": [("A_D", 1)], "A_DADP": [("A_D", 1)]}, tus={},
           metabolites={"ATP": ("ATP", []), "ADP": ("ADP", []), "W": ("water", []), "PI": ("phosphate", [])},
           reactions={"hydrolysis": {"A_DATP[c]": -1, "W[c]": -1, "A_DADP[c]": 1, "PI[c]": 1},   # first: not its formation
                      "form_adp": {"A_D[c]": -1, "ADP[c]": -1, "A_DADP[c]": 1},
                      "form_atp": {"A_D[c]": -1, "ATP[c]": -1, "A_DATP[c]": 1}})
    b = _b(proteins={"B_D": "dnaA"}, complexes={"B_DATP": [("B_D", 1)], "B_DADP": [("B_D", 1)]}, tus={},
           metabolites={"atp": ("ATP", []), "adp": ("ADP", [])},
           reactions={"B_DATP_RXN": {"B_D[c]": -1, "B_DATP[c]": 1}, "B_DADP_RXN": {"B_D[c]": -1, "B_DADP[c]": 1}})
    b.entries["B_DATP"]["components"] = [["atp", 1.0]]          # as viva-mgen's builder lists them
    b.entries["B_DADP"]["components"] = [["adp", 1.0]]
    pairs = {x: (v["id"], v["basis"]) for x, v in M.match(a, b)["complexes"]["pairs"].items()}
    assert pairs == {"A_DATP": ("B_DATP", M.BASIS["cofactors"]), "A_DADP": ("B_DADP", M.BASIS["cofactors"])}
    del b.entries["B_DATP"]["components"], b.entries["B_DADP"]["components"]
    m = M.match(a, b)["complexes"]                              # without them: one DnaA each, not told apart
    assert not m["pairs"] and {"B_DATP", "B_DADP"} <= set(m["ambiguous_b"]) | {x["id"] for x in m["only_b"]}


def test_processes_pair_by_what_they_did_in_a_run():
    """Two processes are alike by the share of the smaller one's (molecule, made | used) the other has too;
    pairs are one to one, best first, and need enough molecules in common."""
    big = {(f"P{i}", "used"): 1.0 for i in range(40)}                     # decays every protein
    small = {(f"P{i}", "used"): 2.0 for i in range(10)}                   # decays a few of them
    makes = {(f"P{i}", "made"): 1.0 for i in range(10)}                   # makes the same few
    one = {("ATP", "used"): 5.0}                                          # one molecule in common: not enough
    a = {"degradation": small, "elongation": makes, "noise": one}
    b = {"decay": big, "translation": {**makes, ("GTP", "used"): 1.0}, "other": one}
    got = M.match_processes_by_action(a, b)
    assert {k: v["id"] for k, v in got.items()} == {"degradation": "decay", "elongation": "translation"}
    assert got["degradation"]["score"] == 1.0 and got["degradation"]["shared"] == len(small)
    # direction counts: a process that makes what another uses is not it
    assert M.match_processes_by_action({"makes": makes}, {"uses": small}) == {}


def test_processes_group_by_the_roles_their_models_declare():
    """Where both models say what their processes are for, processes pair by role, many to one: every process
    of a role has all the other model's processes of that role; bookkeeping is never paired; a role only one
    model has leaves its processes unmatched."""
    def side(procs):
        s = _side({}, {}, {}, {}, {}, {}, {k: k.replace("_", " ") for k in procs})
        for k, roles in procs.items():
            s.cat["processes"][k]["roles"] = roles
        return s
    a = side({"init": ["transcription"], "elong": ["transcription"], "repl": ["replication", "replication_initiation"],
              "listener": ["infrastructure"], "media": ["environment"]})
    b = side({"txn": ["transcription"], "rep": ["replication"], "ini": ["replication_initiation"],
              "clock": ["infrastructure"], "folding": ["protein_maturation"]})
    m = M.match(a, b)["processes"]
    pairs = {k: v["peers"] for k, v in m["pairs"].items()}
    assert pairs == {"process:init": ["process:txn"], "process:elong": ["process:txn"],
                     "process:repl": ["process:rep", "process:ini"]}
    assert m["pairs"]["process:repl"]["basis"] == "same role: " + ", ".join(M.ROLES[r] for r in ("replication", "replication_initiation"))
    assert set(m["only_a"]) == {"process:listener", "process:media"}
    assert {x["id"] for x in m["only_b"]} == {"process:clock", "process:folding"}


def test_mgen_places_units_as_offsets_from_oric():
    """viva-mgen's chromosome has oriC at genome position 0 and the terminus half-way round: a position past
    half-way is on the left replichore, a negative offset; the origin and the half-way point stay put."""
    from viva_wholecell_explorer_builders.mgen.regulation import _replication_coordinate as rc
    L = 1001
    assert [rc(p, L) for p in (0, 10, L // 2, L // 2 + 1, L - 1, L)] == [0, 10, L // 2, L // 2 + 1 - L, -1, 0]


def test_expression_from_counts_alone():
    """A run without the expression listeners: a gene's mRNA copies are the counts of the units it is on,
    summed tick by tick; a gene with no counted unit has no series; the unit-level figures stay unrecorded."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    counts = {"U1[c]": np.array([0., 2, 1, 3]), "U2[c]": np.array([1., 0, 4, 0])}   # non-monotone, distinct
    run = SimpleNamespace(times=[0, 1, 2, 3], bulk_counts=lambda sid: counts.get(sid))
    reg = {"tus": [{"id": "U1[c]"}, {"id": "U2[c]"}, {"id": "U3[c]"}],
           "cistrons": [{"tus": [0, 1], "mrna_pos": 0}, {"tus": [2], "mrna_pos": 1}, {"tus": [0], "mrna_pos": -1}]}
    s = ExpressionSeries(run, reg, counts_only=True)
    both = counts["U1[c]"] + counts["U2[c]"]
    got = s.mrna(0, 4)
    assert got["mean"] == both.mean() and got["zero_frac"] == (both == 0).mean()
    assert s.mrna(1, 4) is None                             # its unit was never counted: missing, not 0
    assert s.tu(0, -1, 4) is None


# --------------------------------------------------------------------------- #
# the compared model's run beside this one's (catalog.overlay_model_run)
# --------------------------------------------------------------------------- #

C = catalog_mod.col
#: a list as the builders make it with a run open: model columns, numeric run columns, a text run column
RUN_COLS = [C("name", "Protein", "link"), C("gene", "Gene", "gene"), C("start", "Start", "num", True),
            C("end", "End", "num", True), C("net", "Net", "signed", True), C("by", "Made by", "clip", True),
            C("half_life", "Half-life (min)", "num")]
#: the other model's run, by row id: (start, end); deliberately not in order of id or of size
THEIRS = {"B1": (17, 4), "B2": (3, 29), "B3": (11, 11), "B4": (None, 8), "B5": (40, 2)}


def _theirs(cols=RUN_COLS):
    rows = [{"id": i, "name": f"name of {i}", "start": s, "end": e, "net": None if s is None else e - s,
             "by": "something", "half_life": 1.0} for i, (s, e) in THEIRS.items()]
    return cols, rows, [], {}


def _mine():
    """This model's rows after overlay_model: one counterpart, several, none, one the other run lacks."""
    def row(i, ids, **k):
        return dict({"id": i, "name": i, "start": 5, "end": 9, "net": 4, "by": "x", "half_life": 2.0,
                     "vs_match": bool(ids), "vs": ", ".join(ids) or None, "vs_ids": ids}, **k)
    rows = [row("one", ["B2"]), row("several", ["B5", "B1", "B3"]), row("none", []),
            row("not in their run", ["B9"]), row("no figure", ["B4"]), row("repeated", ["B1", "B1"])]
    return RUN_COLS, rows, [], {"vs_other": "model B"}


def test_each_numeric_run_column_gets_the_other_runs_figure_beside_it():
    cols, rows, _, summary = catalog_mod.overlay_model_run(_mine(), _theirs(), "model B", "runB")
    keys = [c["key"] for c in cols]
    paired = [c["key"] for c in RUN_COLS if c["run"] and c["kind"] in catalog_mod.PAIRED_KINDS]
    for k in paired:                                     # right after its own column
        assert keys[keys.index(k) + 1] == f"vs_{k}"
    assert "vs_by" not in keys and "vs_half_life" not in keys      # text run columns and model columns: single
    assert summary["vs_paired"] == len(paired) and summary["vs_run"] == "runB"
    got = {r["id"]: r for r in rows}
    b2 = _theirs()[1][list(THEIRS).index("B2")]
    assert all(got["one"][f"vs_{k}"] == b2[k] for k in paired)
    assert all(got["one"][k] == r[k] for r in _mine()[1] if r["id"] == "one" for k in paired)   # own figures kept


def test_several_counterparts_are_summed_and_the_sum_is_said():
    _, rows, _, _ = catalog_mod.overlay_model_run(_mine(), _theirs(), "model B", "runB")
    got = {r["id"]: r for r in rows}
    ids = ["B5", "B1", "B3"]
    assert got["several"]["vs_start"] == sum(THEIRS[i][0] for i in ids)
    assert got["several"]["vs_end"] == sum(THEIRS[i][1] for i in ids)
    assert str(len(ids)) in got["several"]["vs_sum"] and all(f"name of {i}" in got["several"]["vs_sum"] for i in ids)
    assert got["repeated"]["vs_end"] == THEIRS["B1"][1] and "vs_sum" not in got["repeated"]   # one counterpart, once
    assert "vs_sum" not in got["one"]


def test_no_counterpart_or_no_figure_is_blank_never_zero():
    _, rows, _, _ = catalog_mod.overlay_model_run(_mine(), _theirs(), "model B", "runB")
    got = {r["id"]: r for r in rows}
    assert "vs_start" not in got["none"]                               # not paired: shown "—"
    assert got["not in their run"]["vs_start"] is None and got["not in their run"]["vs_end"] is None
    assert got["no figure"]["vs_start"] is None and got["no figure"]["vs_end"] == THEIRS["B4"][1]


def test_either_models_column_sorts():
    _, rows, _, _ = catalog_mod.overlay_model_run(_mine(), _theirs(), "model B", "runB")
    for key in ("vs_end", "end", "vs_net"):
        _, page = catalog_mod.query(rows, sort=key, desc=True)
        vals = [r.get(key) for r in page if r.get(key) is not None]
        want = sorted(vals, key=abs if key.endswith("net") else None, reverse=True)
        assert vals == want and vals, key
        blanks = [r.get(key) is None for r in page]
        assert blanks == sorted(blanks)                                  # blanks last


def test_a_column_the_other_list_lacks_is_not_paired_and_nothing_pairs_when_none_match():
    without_end = [c for c in RUN_COLS if c["key"] != "end"]
    cols, _, _, _ = catalog_mod.overlay_model_run(_mine(), _theirs(without_end), "model B", "runB")
    assert "vs_end" not in [c["key"] for c in cols] and "vs_start" in [c["key"] for c in cols]
    no_run = [c for c in RUN_COLS if not c["run"]]
    assert catalog_mod.overlay_model_run(_mine(), _theirs(no_run), "model B", "runB") == _mine()


def test_a_count_of_distinct_things_is_not_summed_over_several_counterparts():
    """Species touched counts distinct species: two counterparts may touch the same one, so their counts do not
    add up. Several counterparts: blank, and why; one: its own figure."""
    cols = [dict(c, sums=False) if c["key"] == "end" else c for c in RUN_COLS]
    mine = (cols,) + _mine()[1:]
    _, rows, _, _ = catalog_mod.overlay_model_run(mine, _theirs(cols), "model B", "runB")
    got = {r["id"]: r for r in rows}
    assert got["several"]["vs_end"] is None and got["several"]["vs_nosum_end"]
    assert got["several"]["vs_start"] == sum(THEIRS[i][0] for i in ("B5", "B1", "B3"))     # the rest still sum
    assert got["one"]["vs_end"] == THEIRS["B2"][1] and "vs_nosum_end" not in got["one"]


def test_a_key_shared_on_one_side_only_through_another_is_ambiguous():
    pairs, amb_a, amb_b = M.one_to_one({"a1": {"k1"}, "a2": {"k2"}}, {"b": {"k1", "k2"}})          # b could be either
    assert pairs == {} and amb_a == {"a1", "a2"} and amb_b == {"b"}


def test_a_unit_with_a_gene_of_no_known_name_is_not_paired_by_the_others():
    a = _a(proteins={"A_DnaA": "dnaA", "A_Q": ""}, tus={"A_TU": ["A_DnaA", "A_Q"]}, complexes={})
    b = _b(tus={"B_TU1": ["B_dnaA"]})
    assert M.match(a, b)["tus"]["pairs"] == {}


def test_a_reaction_with_a_participant_of_no_known_match_is_not_paired_by_the_others():
    a = _a(reactions={"A_R": {"ATP[c]": -1, "PYR[c]": 1, "ONLY_A[c]": 1}})
    assert M.match(a, _b())["reactions"]["pairs"] == {}
