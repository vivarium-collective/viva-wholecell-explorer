"""The model's listener measurements, by area, with what a run recorded (measurements.py)."""
from __future__ import annotations

from viva_wholecell_explorer.measurements import OTHER, OWN, measurements


def _cat():
    return {"listener_fields": [
                {"listener": "mass", "column": "listeners__mass__dry_mass", "array": False},
                {"listener": "mass", "column": "listeners__mass__volume", "array": False},
                {"listener": "fba_results", "column": "listeners__fba_results__objective_value", "array": False},
                {"listener": "rna_counts", "column": "listeners__rna_counts__mRNA_counts", "array": True}],
            "processes": {"a/mass-listener": {"path": "a/mass-listener", "label": "mass listener", "kind": "listener",
                                              "writes_listeners": ["mass"]},
                          "a/metabolism": {"path": "a/metabolism", "label": "metabolism", "kind": "process",
                                           "writes_listeners": ["fba_results"]}}}


def _rec():
    col = lambda c, first, last: {"column": c, "label": c.split("__")[-1], "unit": "",  # noqa: E731
                                  "first": first, "last": last, "constant": first == last, "links": []}
    return {"groups": [{"name": "mass", "columns": [col("listeners__mass__dry_mass", 300.0, 600.0)]},
                       {"name": "x", "columns": [col("listeners__seqA__bound", 1.0, 2.0)]},
                       {"name": "own", "columns": [col("dnaa_total", 10.0, 20.0)]}],
            "vectors": ["listeners__rna_counts__mRNA_counts"]}


# the v2ecoli builder's reasons, every one given (as when each setting holds, e.g. on main)
from viva_wholecell_explorer_builders.v2ecoli.zero_reasons import ZERO_WHY as _ZW  # noqa: E402
REASONS = [{"name": n, "pattern": p, "short": s, "detail": d} for n, p, s, d in _ZW]


def test_every_declared_measurement_is_listed_with_what_the_run_recorded_first():
    m = measurements(_cat(), _rec())
    by = {a["area"]: a for a in m["areas"]}
    mass = by["Mass & growth"]["listeners"][0]
    assert [f["column"] for f in mass["fields"]] == ["listeners__mass__dry_mass", "listeners__mass__volume"]
    assert mass["fields"][0]["recorded"] and mass["fields"][0]["last"] == 600.0
    assert not mass["fields"][1]["recorded"]                         # declared, not kept: still listed
    assert mass["writers"] == [{"path": "a/mass-listener", "label": "mass listener", "kind": "listener"}]
    assert by["Metabolism"]["n_recorded"] == 0 and by["Metabolism"]["n_fields"] == 1
    assert by["Transcription"]["listeners"][0]["fields"][0]["array"]  # an array the run kept


def test_a_listener_declared_as_an_empty_store_names_what_a_run_left_out():
    from viva_wholecell_explorer.measurements import with_declared_columns
    col = lambda t: f"listeners__unique_molecule_counts__{t}"  # noqa: E731
    cat = {"listener_fields": [{"listener": "unique_molecule_counts", "column": "listeners__unique_molecule_counts", "array": False}], "processes": {}}
    spec = {"panels": [{"title": "Ribosomes", "series": [{"key": "a", "unique": "A", "recorded": col("A")}, {"key": "b", "unique": "B", "recorded": col("B")}]}]}
    rec = {"groups": [{"name": "u", "columns": [{"column": col("A"), "label": "A", "unit": "", "first": 1, "last": 2, "constant": False}]}], "vectors": []}
    m = measurements(with_declared_columns(cat, spec), rec)
    fields = {f["column"]: f["recorded"] for a in m["areas"] for L in a["listeners"] for f in L["fields"]}
    assert fields == {col("A"): True, col("B"): False}                 # the store itself is not a field
    assert with_declared_columns(None, spec) is None and with_declared_columns(cat, None) is cat


def test_a_listener_the_areas_do_not_name_and_the_runs_own_columns_are_kept():
    areas = measurements(_cat(), _rec())["areas"]
    other = next(a for a in areas if a["area"] == OTHER)
    # one card for both: the listener another model adds first, then the run's own columns
    assert [x["name"] for x in other["listeners"]] == ["seqA", OWN]
    assert other["listeners"][1]["fields"][0]["column"] == "dnaa_total"
    assert areas[-1]["area"] == OTHER and OWN not in {a["area"] for a in areas}


def test_without_the_catalog_what_the_run_recorded_is_still_listed():
    m = measurements(None, _rec())
    assert not m["declared"] and sum(a["n_fields"] for a in m["areas"]) == 4


def test_a_runs_own_columns_go_to_the_listener_their_name_points_to():
    from viva_wholecell_explorer.measurements import place_own_columns
    fields = {"rna_synth_prob": {"actual_rna_synth_prob", "total_rna_init"},
              "rnap_data": {"rna_init_event", "active_rnap_coordinates"},
              "replication_data": {"fork_coordinates", "dnaa_box_bound_form"},
              "dnaA_binding": {"dnaa_bound"},
              "mass": {"mRna_mass"}, "rna_counts": {"mRNA_counts"}}
    got = place_own_columns(["total_rna_init", "synth_prob_idx_rRNA", "init_event_idx_tRNA", "n_forks",
                             "n_rnap_active", "dnaa_mrna", "dnaa_total", "unrelated"], fields)
    assert got["total_rna_init"][0] == "rna_synth_prob" and got["total_rna_init"][1].startswith("the same name")
    assert got["synth_prob_idx_rRNA"][0] == "rna_synth_prob"
    assert got["init_event_idx_tRNA"][0] == "rnap_data"          # "event": only rnap_data has it
    assert got["n_forks"][0] == "replication_data" and got["n_rnap_active"][0] == "rnap_data"
    # words several listeners share do not decide: left with the run's own columns
    assert "dnaa_mrna" not in got and "dnaa_total" not in got and "unrelated" not in got


def test_a_molecule_count_the_manifest_names_is_a_molecule_not_a_measurement():
    rec = {"groups": [{"name": "own", "columns": [
        {"column": "dnaa_atp", "label": "DnaA-ATP (count)", "unit": "", "first": 1.0, "last": 2.0, "constant": False,
         "links": [{"id": "MONOMER0-160", "how": "count"}]}]}], "vectors": []}
    assert measurements(None, rec)["areas"] == []


def test_a_runs_column_named_like_a_declared_field_fills_that_field():
    cat = {"listener_fields": [{"listener": "rna_synth_prob", "column": "listeners__rna_synth_prob__total_rna_init",
                                "array": False}], "processes": {}}
    rec = {"groups": [{"name": "own", "columns": [
        {"column": "total_rna_init", "label": "total rna init", "unit": "", "first": 39.0, "last": 191.0,
         "constant": False, "links": []}]}], "vectors": []}
    (L,) = measurements(cat, rec)["areas"][0]["listeners"]
    assert len(L["fields"]) == 1 and L["fields"][0]["recorded"] and L["fields"][0]["source"] == "total_rna_init"


def test_unique_molecule_counts_are_split_by_what_each_counts():
    from viva_wholecell_explorer.measurements import OTHER, field_area, measurements
    cols = ["oriC", "active_replisome", "DnaA_box", "active_RNAP", "promoter", "active_ribosome"]
    cat = {"listener_fields": [{"listener": "unique_molecule_counts", "column": f"listeners__unique_molecule_counts__{c}",
                                "array": False} for c in cols], "processes": {}}
    where = {L["name"] + ":" + a["area"]: [f["column"].rsplit("__", 1)[-1] for f in L["fields"]]
             for a in measurements(cat, None)["areas"] for L in a["listeners"]}
    assert where == {"unique_molecule_counts:Replication": ["DnaA_box", "active_replisome", "oriC"],
                     "unique_molecule_counts:Transcription": ["active_RNAP", "promoter"],
                     "unique_molecule_counts:Translation": ["active_ribosome"]}
    assert field_area("unique_molecule_counts", "listeners__unique_molecule_counts__new_type", "x") == OTHER
    assert field_area("mass", "listeners__mass__dry_mass", "Mass & growth") == "Mass & growth"   # not split


def test_a_list_field_says_what_one_value_is():
    from viva_wholecell_explorer.measurements import describe_list
    sizes = {"transcription unit": 3277, "gene": 4538, "rRNA gene": 22, "amino acid": 21}
    tu = describe_list("listeners__rnap_data__rna_init_event", (3277, 3277), sizes)
    assert tu == {"kind": "entity", "what": "transcription unit", "n": 3277, "href": "#browse=tus",
                  "drawn": "each transcription unit's page"}
    assert describe_list("listeners__rnap_data__rna_init_event_per_cistron", (4538, 4538), sizes)["what"] == "gene"
    # a list that changes length lists molecules present, named by the field
    rnap = describe_list("listeners__rnap_data__active_rnap_coordinates", (730, 1186), sizes)
    assert (rnap["kind"], rnap["what"], rnap["lo"], rnap["hi"]) == ("molecule", "active RNA polymerase", 730, 1186)
    assert describe_list("listeners__x__y", (1, 23), sizes)["what"] == "molecule"
    # one entry per collision that tick, not per molecule present
    hd = describe_list("listeners__rnap_data__headon_collision_coordinates", (1, 6), sizes)
    assert (hd["what"], hd.get("event"), hd["drawn"]) == ("collision", True, "the RNA polymerase map")
    # 22 bins is not 22 rRNA genes; an empty list is said to be empty; an unmatched one, a list of n
    assert describe_list("listeners__ribosome_data__actual_elongation_hist", (22, 22), sizes)["kind"] == "histogram"
    assert describe_list("listeners__rna_synth_prob__gene_copy_number", (0, 0), sizes) == {"kind": "empty"}
    cat = describe_list("listeners__fba_results__catalyst_counts", (1562, 1562), sizes)
    assert {k: cat[k] for k in ("kind", "n", "drawn")} == {"kind": "item", "n": 1562, "drawn": None}
    assert cat["same_as"]                       # not drawn, but said to be each catalyst's count
    assert describe_list("listeners__x__y", None, sizes) == {"kind": "unknown"}


def test_list_fields_drawn_whole_link_to_their_listeners_charts():
    from viva_wholecell_explorer.measurements import describe_list
    fork = describe_list("listeners__replication_data__fork_coordinates", (0, 4), {})
    assert fork["drawn"] == "the replication fork chart" and fork["drawn_href"] == "#listener=replication_data"
    which = describe_list("listeners__replication_data__fork_unique_index", (2, 4), {})
    assert which["drawn"] == "the replication fork chart" and which["drawn_href"] == "#listener=replication_data"
    tf = describe_list("listeners__rna_synth_prob__n_actual_bound", (23, 23), {"transcription factor": 23})
    assert tf["drawn"] == "the transcription factor chart" and tf["drawn_href"] == "#listener=rna_synth_prob"


def test_fields_that_read_zero_for_a_known_reason_say_why():
    from viva_wholecell_explorer.measurements import zero_why
    cases = {
        "listeners__unique_molecule_counts__chromosomal_segment": "supercoiling",
        "listeners__dnaA_binding__free_DnaA_ATP_nM": "steps not in this model",
        "listeners__replication_data__oriC_high_bound_atp": "steps not in this model",
        "listeners__rnap_data__log_likelihood": "Poisson",
        "listeners__likelihood__total": "Poisson",
        "listeners__rna_synth_prob__n_bound_TF_per_TU": "heavy debug matrix",
        "listeners__rna_synth_prob__n_bound_TF_per_cistron": "debug matrix",
        "listeners__replication_data__dnaa_box_bound_form": "steps not in this model",
        "listeners__transcript_elongation_listener__counts_attenuated": "attenuation is off",
        "listeners__rna_degradation_listener__count_rna_degraded": "per-RNA counts",
    }
    for column, words in cases.items():
        assert words in zero_why(column, REASONS)["short"], column
    # fields with values, or a zero not owed to a setting (a claim about the model is not given), get none
    for column in ("listeners__replication_data__chromosomal_high_free", "listeners__mass__cell_mass",
                   "listeners__mass__flagellum_mass", "listeners__fba_bridge__relaxed_reactions",
                   "listeners__growth_limits__ntp_allocated", "listeners__growth_limits__aa_import",
                   "listeners__rna_degradation_listener__fragment_bases_digested",
                   "listeners__rna_synth_prob__n_actual_bound", "listeners__growth_limits__ntp_used",
                   "listeners__rna_synth_prob__gene_copy_number"):        # filled since the guard fix
        assert zero_why(column, REASONS) is None, column


def test_a_list_of_zeros_is_told_from_a_list_with_values(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from types import SimpleNamespace
    from viva_wholecell_explorer.run_view import vector_lengths
    d = tmp_path / "history"
    d.mkdir()
    pq.write_table(pa.table({"z": [[0, 0, 0], [0, 0, 0]], "v": [[0, 1, 0], [0, 0, 0]], "names": [["a"], []]}), d / "0.pq")
    run = SimpleNamespace(meta={"parquet_dir": str(tmp_path)})
    import viva_wholecell_explorer.run_view as rv
    rv_files = rv._generation_files
    rv._generation_files = lambda files, meta: files
    try:
        nonzero = set()
        lengths = vector_lengths(run, ["z", "v", "names"], nonzero=nonzero)
    finally:
        rv._generation_files = rv_files
    assert lengths["z"] == (3, 3) and "z" not in nonzero       # values every tick, all 0
    assert "v" in nonzero and "names" in nonzero               # a value; names are never "zeros"


def test_lists_drawn_on_two_kinds_of_page_link_to_both():
    from viva_wholecell_explorer.measurements import describe_list
    p = describe_list("listeners__rna_synth_prob__bound_TF_TUs", (600, 1800), {})
    assert p["drawn_links"] == [["each transcription unit's page", "#browse=tus"],
                                ["each transcription factor's page", "#browse=tfs"]]


def _recorded(columns):
    """A run's recorded columns as run_view.recorded_columns gives them: one group, scalar columns."""
    cols = [{"column": c, "label": c.rsplit("__", 1)[-1], "unit": "", "first": 1.0, "last": 2.0,
             "constant": False, "links": []} for c in columns]
    return {"groups": [{"columns": cols}], "vectors": []}


def test_a_model_with_its_own_listener_names_gets_an_area_per_listener():
    """A model none of whose listeners the areas name (viva-mgen: physiology, genome ...) gets one area
    per listener group, named after it, not a single "Other measurements" for everything."""
    from viva_wholecell_explorer import measurements as ms
    own = {"physiology": ["mass", "volume"], "genome": ["replicated_fraction"], "division": ["divided", "septum"]}
    got = ms.measurements(None, _recorded([f"listeners__{g}__{f}" for g, fs in own.items() for f in fs]))
    areas = {a["area"]: a["n_fields"] for a in got["areas"]}
    assert areas == {g[:1].upper() + g[1:]: len(fs) for g, fs in own.items()}


def test_a_model_whose_listeners_the_areas_name_keeps_them():
    """When any listener is one the areas name (the E. coli models'), the areas are as before: the
    others go to Other measurements."""
    from viva_wholecell_explorer import measurements as ms
    named = next(ls[0] for _, _, ls in ms.AREAS if ls)
    got = ms.measurements(None, _recorded([f"listeners__{named}__x", "listeners__something_else__y"]))
    areas = {a["area"] for a in got["areas"]}
    assert ms.area_of(named) in areas and ms.OTHER in areas and "Something else" not in areas


def test_a_model_places_its_own_groups_in_the_general_areas():
    """A model's builder says which general area each of its groups belongs to (listener_fields[].area), so
    every model's measurements read under the same names; a name that is not a general area is ignored."""
    from viva_wholecell_explorer.measurements import AREAS, OTHER, measurements
    general = [name for name, _, _ in AREAS]
    fields = [{"listener": "physiology", "column": "listeners__physiology__mass", "array": False, "area": general[0]},
              {"listener": "physiology", "column": "listeners__physiology__volume", "array": False, "area": general[0]},
              {"listener": "genome", "column": "listeners__genome__copies", "array": False, "area": general[1]},
              {"listener": "envelope", "column": "listeners__envelope__organelle", "array": False},
              {"listener": "odd", "column": "listeners__odd__x", "array": False, "area": "Not an area"}]
    got = {a["area"]: sum(L["n_fields"] for L in a["listeners"]) for a in measurements({"listener_fields": fields}, None)["areas"]}
    assert got == {general[0]: 2, general[1]: 1, OTHER: 2}
