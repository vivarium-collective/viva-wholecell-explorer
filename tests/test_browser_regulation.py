"""Regulation view: gene -> transcription -> mRNA -> protein.

Needs a ParCa cache (``V2ECOLI_CACHE_DIR``, default ``out/cache``); skipped
otherwise. The run-based tests record a short run with parquet output.
"""
import os
from pathlib import Path

import numpy as np
import pytest

CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))


def _need_cache():
    if not (CACHE / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {CACHE} (set V2ECOLI_CACHE_DIR)")


@pytest.fixture(scope="module")
def inputs_current():
    """For the tests that rebuild model values from ParCa's input files: skip, saying why, when the
    cache is known not to be what this checkout's inputs make (an old cache, or a fixture not
    regenerated since its inputs changed). A value the Explorer cannot rebuild then is the cache's
    age, not a misread rule. When the cache cannot say, the tests run."""
    _need_cache()
    from parca_inputs import inputs_current as check      # tests/parca_inputs.py
    state = check(CACHE)
    if state["current"] is False:
        pytest.skip(f"cache does not match this checkout's ParCa inputs: {state['why']}")


@pytest.fixture(scope="module")
def sim_data():
    _need_cache()
    from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data  # the ground truth
    return load_sim_data(CACHE / "simData.cPickle")


@pytest.fixture(scope="module")
def reg(tmp_path_factory):
    _need_cache()
    from viva_wholecell_explorer.regulation import load_or_build
    return load_or_build(CACHE, index_dir=tmp_path_factory.mktemp("reg"))


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    _need_cache()
    from viva_wholecell_explorer.ledger import record_run
    from viva_wholecell_explorer.run_view import RunLedger
    out = tmp_path_factory.mktemp("regrun") / "run"
    record_run(CACHE, out, duration=30, chunk=15, parquet=True, log=lambda *_: None)
    return RunLedger(out)


@pytest.fixture(scope="module")
def run_breakdown(tmp_path_factory):
    """A short run with the breakdown option on (it is off by default, Explorer recordings too)."""
    _need_cache()
    from v2ecoli import build_composite
    from viva_wholecell_explorer.ledger import record_run
    from viva_wholecell_explorer.run_view import RunLedger
    out = tmp_path_factory.mktemp("regrun_bd") / "run"
    record_run(CACHE, out, duration=30, chunk=15, parquet=True, log=lambda *_: None,
               build=lambda: build_composite(
                   "ecoli_baseline", cache_dir=str(CACHE), seed=0,
                   config_overrides={"ecoli-transcript-initiation.emit_synth_prob_breakdown": True}))
    return RunLedger(out)


def _listener(run, col):
    import pyarrow as pa
    import pyarrow.parquet as pq
    files = sorted(Path(run.meta["parquet_dir"]).glob("**/history/**/*.pq"))
    files = [f for f in files if "generation=1" in f.parts] or files      # not generation=10..19
    t = pa.concat_tables([pq.read_table(f, columns=["global_time", col]) for f in files]).sort_by("global_time")
    row = {float(x): k for k, x in enumerate(t["global_time"].to_numpy())}
    vals = t[col].to_pylist()
    return [vals[row[float(x)]] for x in run.times]


def _matrix(run, col):
    """A per-element listener column as ticks x elements, keeping the ticks that recorded it in
    full (a TF column is empty at t=0)."""
    rows = [np.asarray(v, dtype=float) for v in _listener(run, col) if v is not None]
    n = max(len(v) for v in rows)
    return np.array([v for v in rows if len(v) == n])


# -- the model's regulation table ------------------------------------------------

def test_tf_effects_are_the_delta_matrix(reg, sim_data):
    d = sim_data.process.transcription_regulation.delta_prob
    assert sum(len(t["targets"]) for t in reg["tfs"]) == len(d["deltaV"])
    assert sum(len(t["tfs"]) for t in reg["tus"]) == len(d["deltaV"])


def test_every_protein_maps_to_a_cistron_on_a_tu(reg):
    for m in reg["monomers"].values():
        c = reg["cistrons"][m["cistron"]]
        assert c["tus"], m["id"]


def test_only_single_product_reactions_are_unpacked(reg):
    """A reaction with several products (DnaA-ATP hydrolysis) is not complex
    formation; unpacking it would make every Pi and proton a DnaA."""
    for x in reg["not_unpacked"]:
        assert sum(1 for c in x["stoich"].values() if c > 0) != 1
    for metabolite in ("PROTON", "Pi", "WATER"):
        assert metabolite not in reg["complexes"]


def test_a_proteins_page_shows_its_units_and_their_tfs(reg):
    """A protein's page lists every transcription unit its gene is on, and on each the TFs that
    regulate it with their effect, as the regulation table has them. Checked on a spread of
    proteins and on every protein of one regulated unit (which units and TFs a gene has is the
    model's business)."""
    from viva_wholecell_explorer.regulation import expression_view
    mons = sorted(reg["monomers"])
    regulated = next(u for u, t in enumerate(reg["tus"]) if t["tfs"] and t["is_mRNA"])
    picks = mons[::200] + [m for m in mons if reg["monomers"][m]["cistron"] in reg["tus"][regulated]["cistrons"]]
    seen_tfs = 0
    for mon in picks:
        cis = reg["cistrons"][reg["monomers"][mon]["cistron"]]
        v = expression_view(reg, mon)
        assert [t["index"] for t in v["tus"]] == cis["tus"], mon
        for row in v["tus"]:
            t = reg["tus"][row["index"]]
            assert row["id"] == t["id"] and row["cistrons"] == [reg["cistrons"][c]["id"] for c in t["cistrons"]]
            want = {(x["tf"], x["fold_bound"], x["delta"]) for x in t["tfs"]}
            assert {(x["tf"], x["fold_bound"], x["delta"]) for x in row["tfs"]} == want, (mon, row["id"])
            for x in row["tfs"]:
                assert (x["id"], x["gene"]) == (reg["tfs"][x["tf"]]["id"], reg["tfs"][x["tf"]]["gene"])
            seen_tfs += len(row["tfs"])
    assert seen_tfs


# -- a recorded run --------------------------------------------------------------

def test_protein_totals_match_the_listener(reg, run):
    """Ledger bulk counts unpacked through complexes, plus subunits in active
    machinery and promoter-bound TFs, equal ``monomer_counts`` every tick --
    except proteins the listener over-counts through a multi-product reaction."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    L = np.array(_listener(run, "listeners__monomer_counts"), dtype=float)
    skewed = set()
    for x in reg["not_unpacked"]:
        reactants = {k for k, c in x["stoich"].items() if c < 0}
        skewed |= {m for m, held in reg["membership"].items() if any(sid in reactants for sid, _ in held)}
    checked = 0
    for mon, m in reg["monomers"].items():
        if mon in skewed:
            continue
        total, _ = s.protein_total(mon)
        assert np.array_equal(total, L[:, m["index"]]), mon
        checked += 1
    assert checked == len(set(reg["monomers"]) - skewed) > 0


def test_listener_orderings_match_sim_data(reg, run, sim_data):
    """Per-cistron listeners are the TU listeners mapped through the
    cistron x TU matrix, so the TU, mRNA-TU and mRNA-cistron orders hold.

    ``rna_init_event_per_cistron`` is this tick's initiations per gene. (It used to accumulate:
    its type added rather than overwrote, and this test compared its tick-to-tick change; #904.)"""
    M = sim_data.process.transcription.cistron_tu_mapping_matrix
    init_tu = np.array(_listener(run, "listeners__rnap_data__rna_init_event"), dtype=float)
    init_cis = np.array(_listener(run, "listeners__rnap_data__rna_init_event_per_cistron"), dtype=float)
    assert np.array_equal((init_tu @ M.T.toarray())[1:], init_cis[1:])
    cis_m = np.array([c["mrna_pos"] >= 0 for c in reg["cistrons"]])
    tu_m = np.array([t["mrna_pos"] >= 0 for t in reg["tus"]])
    Mm = M.toarray()[np.ix_(cis_m, tu_m)]
    tu_counts = np.array(_listener(run, "listeners__rna_counts__mRNA_counts"), dtype=float)
    cis_counts = np.array(_listener(run, "listeners__rna_counts__mRNA_cistron_counts"), dtype=float)
    assert np.array_equal(tu_counts @ Mm.T, cis_counts)


def test_expression_view_with_run(reg, run):
    from viva_wholecell_explorer.regulation import ExpressionSeries, expression_view
    s = ExpressionSeries(run, reg)
    v = expression_view(reg, "PD03831", "dnaA", series=s)
    init = sum(int(x) for t in v["tus"] for x in s._series("init", t["index"])[0])
    assert sum(t["run"]["initiations_total"] for t in v["tus"]) == init
    # the protein's count is every copy wherever it is (free, in complexes, in machinery), each
    # place weighted by copies per molecule -- the free copies are its own bulk count
    total, parts = s.protein_total("PD03831")
    assert v["monomer"]["run"]["first"] == total[0] and v["monomer"]["run"]["last"] == total[-1]
    free = [p for p in parts if p["kind"] == "free"]
    assert free and free[0]["last"] == float(run.bulk_counts(free[0]["where"])[-1])
    # a protein that is a transcription factor gets the TF panel, and only then
    tf = next((t for t in reg["tfs"] if t["gene"] == "dnaA"), None)
    assert (v["tf"] is None) == (tf is None) and (tf is None or v["tf"]["gene"] == "dnaA")


# -- where the numbers come from -------------------------------------------------

def test_sources_reproduce_every_rate(inputs_current, reg):
    """File value + ParCa's selection rules + adjustments give the model's
    value for every protein and mRNA half-life and translation efficiency
    (except ribosomal proteins whose efficiency is averaged over a group)."""
    src = reg["sources"]
    for mon, v in src["monomers"].items():
        assert v["half_life"]["consistent"] is True, (mon, v["half_life"])
        assert v["te"]["consistent"] in (True, None), (mon, v["te"])
        if v["te"]["consistent"] is None:
            assert "balanced" in v["te"]
    # provenance.build gives a half-life only to mRNA cistrons; since #921 every cistron also
    # carries an "expression" entry, so the stable RNAs (tRNA, rRNA) have no half-life to check
    for cid, v in src["cistrons"].items():
        if "half_life" in v:
            assert v["half_life"]["consistent"] is True, (cid, v["half_life"])


def test_measured_tf_folds_are_the_ones_parca_kept(reg):
    n = 0
    for tu in reg["sources"]["tus"].values():
        for tf in (tu.get("tfs") or {}).values():
            for m in tf["measured"]:
                if "used_by_parca" in m:
                    assert m["used_by_parca"], m
                    n += 1
    assert n > 0


def test_source_links_are_pinned(reg):
    m = reg["sources"]["monomers"]["EG10239-MONOMER"]["half_life"]
    commit = reg["sources"]["sources_commit"]
    assert commit and commit in m["source"]["url"] and m["source"]["url"].endswith(f"#L{m['source']['line']}")


def test_every_fba_kinetic_target_has_its_models_kcats(reg):
    """Every kinetic target FBA uses shows the model's own kcat range; its literature rows, where
    the file has any, are listed (at most six) and counted. (How many targets the file covers is
    the data's business.)"""
    kin = reg["sources"]["kinetics"]
    used = [k for k in kin.values() if k["used_in_fba"]]
    assert used
    assert all(k["kcat_range"] for k in used)
    assert all(len(k["rows"]) == min(6, k["n_rows"]) for k in kin.values())
    assert any(k["rows"] for k in used)


def test_kinetic_listener_order_is_the_fba_order(run, tmp_path_factory):
    """enzyme_kinetics.actual_fluxes, read in the catalog's
    kinetics_constrained_reactions order, equals each reaction's FBA flux."""
    from viva_wholecell_explorer.process_catalog import load_or_build
    from viva_wholecell_explorer.run_view import MetabolismFluxes, ReactionRates
    order = load_or_build(CACHE, index_dir=tmp_path_factory.mktemp("cat2"))["flags"]["kinetic_reactions"]
    rr = ReactionRates(run, order)
    mf = MetabolismFluxes(run)
    z = np.load(run.dir / ReactionRates.FILE)
    col = {r: j for j, r in enumerate(mf.rxn_ids)}
    rows = [(k, mf._row_of_time[float(t)]) for k, t in enumerate(z["row_time"])
            if float(t) in mf._row_of_time and np.isfinite(z["actual"][:, k]).all()]
    A = z["actual"][:, [k for k, _ in rows]]
    F = np.stack([mf.flux_t[col[r], [j for _, j in rows]] for r in order])
    assert np.allclose(A, F, rtol=1e-5, atol=1e-12)
    assert len(rr.kinetic) == len(order)
    # the target's bounds, the kinetic objective term (fba_results, sorted kinetic names: the same
    # order), and every reaction's reduced cost (reaction_fluxes' order)
    k = next(iter(rr.kinetic.values()))
    assert {"lower", "upper", "objective", "objective_ticks", "of_ticks"} <= set(k)
    assert all(v["lower"] <= v["upper"] + 1e-9 for v in rr.kinetic.values())
    assert len(rr.reduced_cost) == len(mf.rxn_ids)


def test_binding_rates_are_the_models(reg, sim_data):
    """Equilibrium and two-component rate constants shown are sim_data's, and
    every equilibrium reaction listed in the rates file links to its row."""
    b = reg["sources"]["binding"]
    eq = sim_data.process.equilibrium
    for j, rid in enumerate(map(str, eq.rxn_ids)):
        assert b[rid]["kf"] == float(eq.rates_fwd[j]) and b[rid]["kr"] == float(eq.rates_rev[j])
        if "note" not in b[rid]:
            assert b[rid]["source"]["line"]
    tcs = sim_data.process.two_component_system
    assert all(b[str(r)]["source"]["line"] for r in tcs.rxn_ids)
    # K is k_rev / k_fwd, a dissociation constant for a two-into-one binding; "integrated" is the
    # model's own flag for the reactions it integrates over each step instead of solving
    mask = np.asarray(getattr(eq, "integrate_dt_mask", np.zeros(len(eq.rxn_ids), bool)), bool)
    for j, rid in enumerate(map(str, eq.rxn_ids)):
        r = b[rid]
        assert r["integrated"] == bool(mask[j]), rid
        if r["kf"] > 0 and r["kr"] > 0:
            assert r["K"] == r["kr"] / r["kf"], rid
            assert r["is_kd"] == (r["n_reactants"] == 2 and r["n_products"] == 1), rid
    assert any(r.get("is_kd") for r in b.values())


def test_every_complexation_and_equilibrium_reaction_has_a_source(reg, sim_data):
    from viva_wholecell_explorer.provenance import definition_of
    rs = reg["sources"]["reactions"]
    for rid in map(str, sim_data.process.complexation.ids_reactions):
        assert definition_of(rs, "complexation", rid), rid
    for rid in map(str, sim_data.process.equilibrium.rxn_ids):
        assert definition_of(rs, "equilibrium", rid), rid
    c = rs["complexation"]
    assert c["rate"] == float(sim_data.constants.complexation_rate.asNumber()) and c["source"]["line"]


def test_reverse_only_reaction_rate_follows_the_shown_direction(run):
    """A reaction that exists only as '<id> (reverse)' is shown in its real
    direction, so its rate there is the '(reverse)' flux with a plus sign."""
    from viva_wholecell_explorer.run_view import MetabolismFluxes, ReactionRates
    rr = ReactionRates(run)
    mf = MetabolismFluxes(run)
    only_rev = [r[: -len(" (reverse)")] for r in mf.rxn_ids
                if r.endswith(" (reverse)") and r[: -len(" (reverse)")] not in rr.rate]
    assert only_rev
    for rid in only_rev[:20]:
        assert rr.of(rid)["forward"] == rr.rate[rid + " (reverse)"]
        assert rr.of(rid)["reverse"] is None


# -- browse by category ----------------------------------------------------------

def test_protein_catalog_matches_the_expression_series(reg, run):
    """'Never transcribed' means every unit carrying the gene had zero
    initiations in the run; copies come from the same ledger totals as the
    protein page."""
    from viva_wholecell_explorer import catalog
    from viva_wholecell_explorer.name_index import load_or_build
    from viva_wholecell_explorer.regulation import ExpressionSeries
    idx = load_or_build(CACHE, index_dir=run.dir.parent / "idx")
    s = ExpressionSeries(run, reg)
    cols, rows, filters, summary = catalog.proteins(idx, reg, run, s)
    assert summary["total"] == len(reg["monomers"])
    byid = {r["id"]: r for r in rows}
    total, page = catalog.query(rows, filters=["never_transcribed"], size=10_000)
    assert total == summary["never_transcribed"]
    never = {r["id"] for r in page}
    for r in page[:25]:
        tus = reg["cistrons"][reg["monomers"][r["id"]]["cistron"]]["tus"]
        assert all(s.tu(u, None, 4)["initiations_total"] == 0 for u in tus)
    # and a protein not in the filter has a unit that was transcribed (whichever proteins those are)
    for r in [r for r in rows if r["id"] not in never][::max(1, (len(rows) - total) // 25)][:25]:
        tus = reg["cistrons"][reg["monomers"][r["id"]]["cistron"]]["tus"]
        assert any(s.tu(u, None, 4)["initiations_total"] > 0 for u in tus), r["id"]
    dnaa, _ = s.protein_total("PD03831")
    assert byid["PD03831"]["end"] == float(dnaa[-1])


def test_catalog_query_sorts_filters_and_pages():
    from viva_wholecell_explorer.catalog import query
    rows = [{"name": "b", "net": -5, "n_regulators": 1}, {"name": "a", "net": 3, "n_regulators": 0},
            {"name": "c", "net": None, "n_regulators": 2}]
    assert [r["name"] for r in query(rows, sort="net", desc=True)[1]] == ["b", "a", "c"]   # by size, blanks last
    assert [r["name"] for r in query(rows, sort="name", desc=False)[1]] == ["a", "b", "c"]
    assert query(rows, filters=["regulated"])[0] == 2
    assert query(rows, q="B")[0] == 1
    assert [r["name"] for r in query(rows, sort="name", desc=False, page=1, size=2)[1]] == ["c"]


def test_complex_tf_and_process_catalogs(reg, run):
    """Complexes only include things a reaction forms (not Pi / H+ from DnaA-ATP
    hydrolysis); TF target counts are the regulation table's; process totals
    add up to the ledger."""
    from viva_wholecell_explorer import catalog
    from viva_wholecell_explorer.name_index import load_or_build
    from viva_wholecell_explorer.process_catalog import load_or_build as cat_build
    idx = load_or_build(CACHE, index_dir=run.dir.parent / "idx")
    _, rows, _, summary = catalog.complexes(idx, reg, run)
    assert rows and summary["total"] == len(rows)
    # only complexes (a metabolite a reaction releases, such as Pi from a hydrolysis, is not one),
    # each with the subunits the regulation table gives it and its count over the run
    for r in rows:
        assert idx.entries[r["id"]]["kind"] == "complex", r["id"]
    for r in rows[:: max(1, len(rows) // 40)]:
        assert r["n_subunits"] == len((reg.get("complexes") or {}).get(r["id"], [])), r["id"]
        end = sum(float(run.bulk_counts(c["species"])[-1]) for c in idx.entries[r["id"]].get("compartments", [])
                  if run.bulk_counts(c["species"]) is not None)
        assert r["end"] == end, r["id"]
    _, trows, _, _ = catalog.tfs(idx, reg)
    assert len(trows) == len(reg["tfs"])
    for r, tf in zip(sorted(trows, key=lambda r: r["id"]), sorted(reg["tfs"], key=lambda t: t["id"])):
        folds = [t["fold_bound"] for t in tf["targets"]]
        assert (r["activates"], r["represses"], r["no_effect"]) == (
            sum(f > 1 + 1e-6 for f in folds), sum(f < 1 - 1e-6 for f in folds),
            sum(abs(f - 1) <= 1e-6 for f in folds)), tf["id"]
    _, prows, _, _ = catalog.processes(cat_build(CACHE, index_dir=run.dir.parent / "cat"), run)
    m = next(r for r in prows if r["name"] == "metabolism")
    w = next(i for i, x in enumerate(run.writers) if x["path"].endswith("ecoli-metabolism"))
    keep = (run.writer == w) & (run.tick < len(run.times))
    d = run.delta[keep]
    assert m["made"] == float(d[d > 0].sum()) and m["used"] == float(-d[d < 0].sum())


def test_tu_catalog_counts_the_runs_initiations(reg, run):
    from viva_wholecell_explorer import catalog
    from viva_wholecell_explorer.name_index import load_or_build
    from viva_wholecell_explorer.regulation import ExpressionSeries
    idx = load_or_build(CACHE, index_dir=run.dir.parent / "idx")
    s = ExpressionSeries(run, reg)
    _, rows, _, summary = catalog.tus(idx, reg, s)
    assert summary["total"] == len(reg["tus"])
    assert len(rows) == len(reg["tus"])
    # a spread of units, and every regulated one: its initiations are the run's, its genes and
    # regulators the table's, each regulator marked ▲ or ▼ by the sign of its effect
    regulated = [u for u, t in enumerate(reg["tus"]) if t["tfs"]]
    for u in sorted(set(range(0, len(rows), 40)) | set(regulated)):
        t, r = reg["tus"][u], rows[u]
        assert r["initiations"] == s.tu(u, None, 4)["initiations_total"], t["id"]
        assert r["n_genes"] == len(t["cistrons"]), t["id"]
        effects = [x["fold_bound"] for x in t["tfs"] if abs(x["fold_bound"] - 1) > 1e-6]
        assert r["n_regulators"] == len(effects), t["id"]
        assert r["tfs"].count("▲") == sum(f > 1 for f in effects), t["id"]
        assert r["tfs"].count("▼") == sum(f < 1 for f in effects), t["id"]
    assert summary["silent"] == catalog.query(rows, filters=["silent"])[0]


def test_a_units_actual_share_is_its_target_after_the_crowding_cap(reg, run):
    """A unit's page draws its target share (after regulation) and actual share (after the
    overcrowding cap, what initiation samples), and counts the ticks the cap cut it."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    rows = [s.tu(u, None, 4) for u in range(reg["n_tu"])]
    r = max(rows, key=lambda x: x["initiations_total"])      # the unit the run started most
    assert r["actual_prob"]["values"] and r["actual_prob_mean"] is not None
    assert 0 <= r["cut_ticks"] <= r["ticks"] > 0
    # each unit's two means are its own recorded listener columns' means (float32 as stored)
    for key, col in (("synth_prob_mean", "target_rna_synth_prob"), ("actual_prob_mean", "actual_rna_synth_prob")):
        x = _matrix(run, f"listeners__rna_synth_prob__{col}").mean(axis=0)
        assert np.allclose([r_[key] for r_ in rows], x, rtol=1e-5, atol=1e-12), key


def test_transcripts_cut_short_are_the_recorded_counts(reg, run):
    """Per unit, transcripts cut short by a replication fork are rnap_data's
    incomplete_transcription_event summed over the run: every unit's total adds up to the
    listener's, and to the collisions (one RNAP, one transcript)."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    rows = [s.tu(u, None, 4) for u in range(reg["n_tu"])]
    assert all("cut_short_total" in r and 0 <= r["cut_short_ticks"] <= r["ticks"] for r in rows)
    L = [x for x in _listener(run, "listeners__rnap_data__incomplete_transcription_event") if x]
    assert sum(r["cut_short_total"] for r in rows) == int(np.sum(L))


def test_started_finished_and_cut_short_account_for_the_rrna_being_made(reg, run):
    """Per rRNA unit and tick, from four listeners: initiations (rnap_data) - finished
    (count_rna_synthesized) - cut short by a fork (incomplete_transcription_event) = the change in
    rRNA still being made (partial_rRNA_counts). Exact: a finished rRNA leaves the unique RNAs at
    once, and nothing else removes an unfinished one. Also: the finished transcripts of all units
    are rnap_data's did_terminate, every tick."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    A = lambda k: np.asarray(s.a[k])[:, s.rows].astype(np.int64)      # noqa: E731
    init, fin, cut = A("init"), A("finished"), A("cut_short")
    rp = np.array([t["rrna_pos"] for t in reg["tus"]])
    on = rp >= 0
    part = A("rrna_tu")[rp[on]]
    assert np.array_equal(np.diff(part, axis=1), (init - fin - cut)[on][:, 1:])
    term = np.array(_listener(run, "listeners__rnap_data__did_terminate"), dtype=np.int64)
    assert np.array_equal(fin.sum(0)[1:], term[1:])


def test_an_mrnas_full_and_unfinished_counts_add_up(reg, run):
    """rna_counts' mRNA lists: full-length + still being made = all, per unit and per gene, every
    tick. (Unlike rRNA, mRNA has no exact balance with initiations: RNA degradation can cleave an
    unfinished mRNA, which marks it untranslatable, and rna_counts counts translatable mRNAs only.)"""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    A = lambda k: np.asarray(s.a[k])[:, s.rows].astype(np.int64)      # noqa: E731
    assert np.array_equal(A("mrna_tu_full") + A("mrna_tu_partial"), A("mrna_tu"))
    assert np.array_equal(A("c_full") + A("c_partial"), A("mrna"))


def test_a_default_recording_has_no_breakdown(reg, run):
    """An Explorer recording uses the model defaults: no breakdown fields, so none is shown."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    assert not any("breakdown" in s.tu(u, None, 4) for u in range(reg["n_tu"]))


def test_a_units_breakdown_is_read_from_the_recording(reg, run_breakdown):
    """basal used and after-TF probability per unit are the recorded run means, not rebuilt; over
    all units, after-TF divided by the recorded normaliser gives the target share."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run_breakdown, reg)
    rows = [s.tu(u, None, 4) for u in range(reg["n_tu"])]
    assert all("breakdown" in r for r in rows)
    for r in rows:
        b = r["breakdown"]
        assert b["basal"] >= 0 and b["regulated"] >= 0, b
        if "copies" in b:
            assert 0 <= b["copies"][0] <= b["copies"][1], b
    # per tick, a unit's after-TF value over the sum of all units' is its target (that sum is the
    # normaliser). Tick by tick, not run means: a ratio of means is not a mean of ratios, and a
    # unit whose share swings within the run (TU00346 here) differs by 6% between the two.
    n = reg["n_tu"]
    R = np.array([s._series("regulated_tu", u)[0] for u in range(n)])
    T = np.array([s._series("target_synth", u)[0] for u in range(n)])
    ok = np.array([s._series("regulated_tu", u)[1] & s._series("target_synth", u)[1]
                   for u in range(n)]).all(0) & (R.sum(0) > 0)
    assert ok.any()
    np.testing.assert_allclose(R[:, ok] / R[:, ok].sum(0), T[:, ok], rtol=1e-5, atol=1e-9)


def test_how_often_a_tf_is_bound_to_a_unit_is_read_from_the_recording(reg, run):
    """From the listener's bound_TF_TUs / bound_TF_indexes: a share of ticks, copies bound no more
    than the unit's copies, and a TF is only ever bound to units it targets (tf_binding binds a TF
    only to the units in its delta-prob row)."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    bp = s.bound_pairs()
    assert bp is not None
    if not np.count_nonzero(bp[0]):
        pytest.skip("no TF bound to any unit in this run")
    any_bound = 0
    for j, tf in enumerate(reg["tfs"]):
        units = s.tf_units_bound(j)
        targets = {x["tu"] for x in tf["targets"]}
        assert set(units) <= targets, tf["id"]
        for u, b in units.items():
            assert 0 < b["frac"] <= 1 and 0 < b["copies"] <= b["of"] + 1e-9
            assert s.tu_bound(u)[j] == b                     # the same numbers from either side
            any_bound += 1
    assert any_bound == np.count_nonzero(bp[0])          # every bound (unit, TF) pair, from one side


def test_a_genes_and_a_tfs_own_figures_are_read_from_the_recording(reg, run):
    """Per gene: share of synthesis (target, actual), copies and initiations; per TF: promoter
    copies it can bind, binding probability, promoters bound; per unit: ticks capped by crowding,
    from the recorded flag. Each is the recorded listener's own number, read here straight from the
    run's parquet, for the gene the run transcribed most and the TF it bound most."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    init = _matrix(run, "listeners__rnap_data__rna_init_event_per_cistron")
    c = int(init.sum(axis=0).argmax())
    g = s.gene(c)
    assert g["initiations"] == int(init[:, c].sum())
    copies = _matrix(run, "listeners__rna_synth_prob__gene_copy_number")[:, c]
    assert g["copies"] == [int(copies.min()), int(copies.max())]
    for key, col in (("target", "target_rna_synth_prob_per_cistron"), ("actual", "actual_rna_synth_prob_per_cistron")):
        x = _matrix(run, f"listeners__rna_synth_prob__{col}")[:, c]
        assert np.isclose(g[key], x.mean(), rtol=1e-5), key
    # a unit with that one gene alone: its initiations are the gene's, but for t=0, which the gene's
    # listener writes as 0 (the unit can start more than one there: tyrU-tRNA started 2)
    alone = [u for u in reg["cistrons"][c]["tus"] if reg["tus"][u]["cistrons"] == [c]]
    for u in alone:
        t0 = s.tu_ticks(u)["started"][0]
        assert s.tu(u, None, 4)["initiations_total"] - g["initiations"] == t0
        assert s.tu(u, None, 4)["cut_from"] == "recorded"
    nbound = _matrix(run, "listeners__rna_synth_prob__n_promoter_bound")
    j = int(nbound.sum(axis=0).argmax())
    b = s.tf_bound(j, 4)
    for key, col in (("available", "n_available_promoters"), ("p_bound", "p_promoter_bound"),
                     ("promoters_bound", "n_promoter_bound")):
        x = _matrix(run, f"listeners__rna_synth_prob__{col}")[:, j]
        assert np.isclose(b[key], x.mean(), rtol=1e-5), key
    assert 0 <= b["promoters_bound"] <= b["available"]
    assert b["mean"] == float(s.bound_per_tick(j).mean())      # the ledger's count, its own source


def test_exchange_fluxes_are_decoded_in_sorted_order(reg, run, sim_data):
    """external_exchange_fluxes is indexed by the SORTED exchange molecules (not ParCa's native
    order), with uptake negative. The direction check below decodes independently, so a wrong
    order shows up there whatever molecules the model exchanges."""
    from viva_wholecell_explorer.run_view import ExchangeFluxes
    md = reg["media"]
    ids = md["exchange_ids"]
    native = [str(m) for m in sim_data.external_state.all_external_exchange_molecules]
    assert ids == sorted(native)
    assert md["condition"] == sim_data.condition and md["conditions"][md["condition"]]["nutrients"]
    ex = ExchangeFluxes(run, ids)
    mean = dict(zip(ex.ids, ex.mean))
    # uptake is negative: the exchange page and the metabolism split (its own decoding, positive
    # = into the cell) agree on the direction of what the run takes up and releases most
    from viva_wholecell_explorer.run_view import MetabolismFluxes
    mf = MetabolismFluxes(run)
    net = {sp: float(mf.ex_t[k].sum()) for sp, k in mf.ex_ids.items()}
    most_in, most_out = max(net, key=net.get), min(net, key=net.get)
    assert net[most_in] > 0 > net[most_out]
    assert mean[most_in] < 0 < mean[most_out], (most_in, most_out)
    assert ex.media_ids == [md["conditions"][md["condition"]]["nutrients"]]


def test_parameters_match_the_model(reg, sim_data):
    """A file parameter the model stores under its own name has the file's
    value (units converted the way ParCa reads them); the placeholder
    complexation rate is flagged as one."""
    P = {p["name"]: p for p in reg["sources"]["parameters"]}
    assert P["cell_density"]["status"] == "as in the file" and P["cell_density"]["units"] == "g/L"
    assert P["cell_density"]["model"] == float(sim_data.constants.cell_density.asNumber())
    # each parameter's status follows from its two values, and a note that calls it a placeholder
    # or an estimate marks it as one -- for every parameter (which ones differ is the model's business)
    for p in P.values():
        if p["model_at"] is None:
            assert p["status"] == "not in sim_data under this name", p["name"]
        elif isinstance(p["value"], float) and p["model"] is not None:
            same = p["model"] == pytest.approx(p["value"], rel=1e-9)
            assert p["status"] == ("as in the file" if same else "differs from the file"), p["name"]
        note = p["note"].lower()
        assert (p["kind"] == "placeholder / estimate") == any(w in note for w in ("placeholder", "estimat", "guess")), p["name"]
    assert all(p["source"]["line"] for p in P.values())
    assert reg["sources"]["growth_rate"] and all(g["source"]["line"] for g in reg["sources"]["growth_rate"])


def test_process_settings_are_scalars(tmp_path):
    _need_cache()
    from viva_wholecell_explorer.process_catalog import load_or_build
    cat = load_or_build(CACHE, index_dir=tmp_path)
    # every process's settings are scalars: arrays (transcript initiation's basal_prob, say) are left out
    for p in cat["processes"].values():
        for k, v in (p.get("settings") or {}).items():
            assert v is None or isinstance(v, (bool, int, float, str)), (p["name"], k, type(v))
    ti = next(p for p in cat["processes"].values() if p["name"] == "ecoli-transcript-initiation")["settings"]
    assert ti and "basal_prob" not in ti
    met = next(p for p in cat["processes"].values() if p["name"] == "ecoli-metabolism")["settings"]
    assert met["kinetic_objective_weight"] == cat["flags"]["kinetic_objective_weight"]


def test_parameter_subcategories_cover_the_model(reg, sim_data, tmp_path):
    """Each parameter subcategory is a table the model reads. Its count is the
    number of values in that table; every FBA target concentration appears
    (none dropped by a failed unit conversion) at the model's value; the
    kinetics rows are exactly the FBA-constrained reactions."""
    from viva_wholecell_explorer import catalog
    from viva_wholecell_explorer.name_index import load_or_build
    from viva_wholecell_explorer.process_catalog import load_or_build as cat_build
    idx = load_or_build(CACHE, index_dir=tmp_path / "idx")
    cat = cat_build(CACHE, index_dir=tmp_path / "cat")
    counts = catalog.param_counts(reg, cat, idx)
    assert set(counts) == {k for k, _, _ in catalog.PARAM_SUBS}
    src = reg["sources"]

    conc = sim_data.process.metabolism.conc_dict
    _, rows, _, summary = catalog.parameters(idx, reg, cat, "metabolite_targets")
    assert len(rows) == len(conc) == counts["metabolite_targets"]
    assert summary["all_numbers"] == sum(counts.values())
    t = next(x for x in src["metabolite_targets"] if x["species"] == "ATP[c]")
    assert t["value"] == float(conc["ATP[c]"].asNumber())
    # a mean of studies is shown as one: 2-oxoglutarate is Park and Kochanowski's mean
    akg = next(x for x in src["metabolite_targets"] if x["species"] == "2-KETOGLUTARATE[c]")
    assert akg["route"] == "measured" and len(akg["averaged"]) > 1
    assert abs(sum(u["value"] for u in akg["averaged"]) / len(akg["averaged"]) - akg["value"]) < 1e-12
    assert {r["kind"] for r in rows} <= {"measured", "rule", "biomass", "medium"}

    _, krows, _, _ = catalog.parameters(idx, reg, cat, "kinetics")
    fba = {r for r, k in src["kinetics"].items() if k.get("used_in_fba")}
    assert {r["id"] for r in krows} == fba and counts["kinetics"] == 3 * len(fba)

    for sub in ("protein_half_life", "tf_effects", "binding"):
        _, r_, _, _ = catalog.parameters(idx, reg, cat, sub)
        assert r_ and all(x.get("name") is not None for x in r_)


def test_process_search_matches_word_starts(tmp_path):
    """'lexA' is inside 'compLEXAtion'; a process must match at a word start (of its label, name or
    CamelCase class), an exact label start ranks first, and plumbing is not offered."""
    from viva_wholecell_explorer.process_catalog import search

    def proc(label, cls, kind="process"):
        return {"label": label, "name": "ecoli-" + label.replace(" ", "-"), "process_class": "m." + cls, "kind": kind}
    cat = {"processes": {i: p for i, p in enumerate([
        proc("complexation", "Complexation"), proc("transcript elongation", "TranscriptElongation"),
        proc("polypeptide elongation", "SteadyStatePolypeptideElongation"),
        proc("protein degradation", "ProteinDegradation"), proc("unique update 3", "UniqueUpdate", "unique update")])}}
    assert search(cat, "lexA") == []
    assert {p["label"] for p in search(cat, "elongation")} == {"transcript elongation", "polypeptide elongation"}
    assert search(cat, "complex")[0]["label"] == "complexation"
    assert [p["label"] for p in search(cat, "steady state")] == ["polypeptide elongation"]   # by its class
    assert search(cat, "unique update") == []
    _need_cache()                                   # and the model's own catalog answers at all
    from viva_wholecell_explorer.process_catalog import load_or_build
    real = load_or_build(CACHE, index_dir=tmp_path)
    first = next(p for p in real["processes"].values() if p["kind"] not in ("unique update", "infrastructure"))
    assert first in search(real, first["label"], limit=50)


def test_amino_acid_and_rna_decay_parameters_are_the_models(reg, sim_data):
    """The amino-acid table carries the arrays polypeptide elongation's supply
    functions read; the RNA-decay table is the Km RNA degradation is given."""
    src = reg["sources"]
    aas = [str(a) for a in sim_data.molecule_groups.amino_acids]
    A = {a["species"]: a for a in src["amino_acids"]}
    assert list(A) == aas
    m = sim_data.process.metabolism
    for i, a in enumerate(aas):
        assert A[a]["kcat_fwd"] == float(m.aa_kcats_fwd[i]), a
        ki = float(m.aa_kis[i])
        # no inhibition is an infinite Ki in the model, shown as none (JSON has no infinity)
        assert A[a]["ki"] == (pytest.approx(ki * 1e6) if np.isfinite(ki) else None), a
    tr = sim_data.process.transcription
    km = np.concatenate([tr.rna_data["Km_endoRNase"].asNumber(), tr.mature_rna_data["Km_endoRNase"].asNumber()])
    assert np.allclose([r["km"] for r in src["rna_decay"]], km * 1e6)
    # free mature rRNA decays at the mRNA rate unless stable_rrna is on
    rr = [r for r in src["rna_decay"] if r["kind"] == "mature rRNA"]
    assert rr and all(("stable_RNA" in r["half_life_from"]) == bool(sim_data.stable_rrna) for r in rr)


def test_unique_catalog_and_cell_series_match_the_run(run, tmp_path):
    from viva_wholecell_explorer import catalog
    from viva_wholecell_explorer.name_index import load_or_build
    from viva_wholecell_explorer.process_catalog import load_or_build as cat_build
    from viva_wholecell_explorer.run_view import CellSeries
    idx = load_or_build(CACHE, index_dir=tmp_path / "idx")
    _, rows, _, _ = catalog.unique(idx, cat_build(CACHE, index_dir=tmp_path / "cat"), run)
    by = {r["full"]: r for r in rows}
    rib = run.unique_counts("active_ribosome")
    assert by["active_ribosome"]["end"] == int(rib[-1])
    assert by["active_ribosome"]["created"] - by["active_ribosome"]["removed"] == int(rib[-1]) - int(run.uniq_initial[run.unique_types.index("active_ribosome")])
    assert not any("<" in (e.get("short") or "") for e in idx.entries.values() if "<" not in e["name"])

    from viva_wholecell_explorer_builders import whole_cell
    cs = CellSeries(run, whole_cell("v2ecoli"))
    assert len(cs.time) == len(cs.series["dry_mass"]) and len(cs.time) <= len(run.times)
    dm = _listener(run, "listeners__mass__dry_mass")
    k = [float(x) for x in run.times].index(float(cs.time[-1]))
    assert cs.series["dry_mass"][-1] == pytest.approx(float(dm[k]))
    o = cs.series["n_oric"]
    assert sum(1 for e in cs.events() if e["kind"] == "initiation") == int((np.diff(o) > 0).sum())


# -- an mRNA transcription unit is shown from the RNA-counts listener --------------------------
# A finished mRNA stays an individual (unique) RNA molecule; only rRNA and tRNA become bulk
# counts. So an mRNA unit's bulk id is zero throughout, and its page draws the listener instead.

def test_no_mrna_unit_ever_has_a_bulk_count(reg, run):
    """What the page relies on. If the model starts storing mRNAs as bulk counts, this fails:
    then the transcription-unit page should show the bulk count again (server._tu_mrna)."""
    have = set(run.bulk_ids)
    mrna = [t["id"] for t in reg["tus"] if t["is_mRNA"] and t["id"] in have]
    stable = [t["id"] for t in reg["tus"] if not t["is_mRNA"] and t["id"] in have]
    assert mrna and stable
    assert not [u for u in mrna if run.bulk_counts(u).any()]
    assert any(run.bulk_counts(u).any() for u in stable)        # rRNA / tRNA do become bulk


def test_an_mrna_units_series_is_the_listener_tick_by_tick(reg, run):
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    col = _listener(run, "listeners__rna_counts__mRNA_counts")
    full_col = _listener(run, "listeners__rna_counts__full_mRNA_counts")
    busy = sorted((t for t in reg["tus"] if t["is_mRNA"]),
                  key=lambda t: -sum((r or [0] * (t["mrna_pos"] + 1))[t["mrna_pos"]] for r in col))[:5]
    for t in busy:
        m = s.tu_mrna(t["mrna_pos"])
        want = [r[t["mrna_pos"]] for r in col if r is not None]
        assert m["count"] == want[-len(m["count"]):], t["id"]
        assert all(f <= a for f, a in zip(m["full"], m["count"])), t["id"]
        assert full_col[-1][t["mrna_pos"]] == m["full"][-1], t["id"]
    assert any(max(s.tu_mrna(t["mrna_pos"])["count"]) > 0 for t in busy)


def test_the_page_uses_the_listener_for_an_mrna_unit_and_the_bulk_count_otherwise(reg, run):
    from types import SimpleNamespace
    from viva_wholecell_explorer.server import Handler
    me = SimpleNamespace(regulation=lambda: reg, _expr_cache={},
                         index=SimpleNamespace(meta={"sim_data_sha256": run.meta["sim_data_sha256"]}))
    me._same_layout = lambda r: Handler._same_layout(me, r)            # the server's own: is the run this build's
    mrna = next(t for t in reg["tus"] if t["is_mRNA"] and t["mrna_pos"] >= 0)
    stable = next(t for t in reg["tus"] if not t["is_mRNA"])
    v = Handler._tu_mrna(me, run, mrna["id"])
    assert v["tu_mrna"] is True and len(v["count"]) == len(v["time"]) and v["writers"] == []
    assert Handler._tu_mrna(me, run, stable["id"]) is None             # its bulk count is real
    assert Handler._tu_mrna(me, run, "PROTON[c]") is None              # not a transcription unit


def _unit_with_mixed_genes(reg):
    """A transcription unit whose genes are not all on the same set of units (an operon with a
    shorter unit inside it, say) -- the case the unit page has to group."""
    return next(t for t in reg["tus"] if len({frozenset(reg["cistrons"][c]["tus"]) for c in t["cistrons"]}) > 1)


def test_each_gene_names_every_unit_it_is_on(reg):
    """A gene's figures add up every unit it is on, so a unit's page names, for each of its genes,
    every unit that gene is on (whichever unit and genes those are)."""
    from viva_wholecell_explorer.regulation import expression_view
    t = _unit_with_mixed_genes(reg)
    v = expression_view(reg, t["id"].split("[")[0])
    assert [c["id"] for c in v["cistrons"]] == [reg["cistrons"][c]["id"] for c in t["cistrons"]]
    for row, c in zip(v["cistrons"], t["cistrons"]):
        assert row["units"] == [reg["tus"][u]["id"] for u in reg["cistrons"][c]["tus"]], row["id"]
        assert t["id"] in row["units"]


def test_a_units_page_lists_each_genes_protein(reg):
    """The flow on a transcription unit's page ends at the proteins its genes make."""
    from viva_wholecell_explorer.regulation import expression_view
    t = _unit_with_mixed_genes(reg)
    v = expression_view(reg, t["id"].split("[")[0])
    want = {(reg["cistrons"][m["cistron"]]["id"], mid) for mid, m in reg["monomers"].items() if m["cistron"] in t["cistrons"]}
    assert want and {(p["cistron"], p["id"]) for p in v["proteins"]} == want
    mid = next(iter(want))[1]                                           # each links to its own page
    assert expression_view(reg, mid)["monomer"] and "proteins" not in expression_view(reg, mid)


def test_a_units_transcription_over_time_adds_up_to_its_totals(reg, run):
    """The "How often it is transcribed" chart: started, finished and cut short per time bin sum
    to the unit's totals over the run; its copies on the chromosome are whole numbers each tick,
    and each bin shows their mean (a unit that replicates mid-bin averages between copy numbers)."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    for u in range(0, reg["n_tu"], 97):
        r = s.tu(u, None, 6)
        if r["initiations"] is None:
            continue
        tot = lambda b: sum(x for x in b["values"] if x is not None)            # noqa: E731
        assert tot(r["initiations"]) == r["initiations_total"]
        assert tot(r["finished"]) == r["finished_total"] and tot(r["cut_short"]) == r["cut_short_total"]
        if r.get("copies"):
            per_tick, have = s._series("copies", u)
            per_tick = per_tick[have]
            assert all(x >= 0 and float(x).is_integer() for x in per_tick)
            lo, hi = per_tick.min(), per_tick.max()
            assert all(lo <= x <= hi for x in r["copies"]["values"] if x is not None)


def test_made_so_far_is_the_running_total_of_finished_transcripts(reg, run):
    """Every tick, never falling, ending at the unit's finished total."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    for u in range(0, reg["n_tu"], 211):
        m, r = s.made_so_far(u), s.tu(u, None, 6)
        if m is None or r["initiations"] is None:
            continue
        assert len(m["made"]) == len(m["time"]) == len(run.times)
        assert (np.diff(m["made"]) >= 0).all() and m["made"][-1] == r["finished_total"]


def test_each_proteins_translation_adds_up_to_the_listeners_totals(reg, run):
    """Per protein, in the model's monomer order (polypeptide initiation's): initiations over all
    proteins add up to did_initialize every tick; shares add to 1; actual never above target where
    the cap did not bite; ribosomes per protein add up to the active ribosomes, and those on
    unfinished mRNA are among them."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    from viva_wholecell_explorer.run_view import history_table
    s = ExpressionSeries(run, reg)
    if "p_init" not in s.a:
        pytest.skip("this run did not record the per-protein translation lists")
    ok = s.rows >= 0
    rows = s.rows[ok]
    init = np.asarray(s.a["p_init"][:, rows], dtype=np.int64)
    t = history_table(run, ["global_time", "listeners__ribosome_data__did_initialize"])
    did = dict(zip(t["global_time"].to_pylist(), t["listeners__ribosome_data__did_initialize"].to_pylist()))
    valid = s.valid["p_init"][rows]
    times = s.times[ok]
    assert valid.any()
    for j in np.nonzero(valid)[0]:
        assert init[:, j].sum() == did[float(times[j])]
    for key in ("p_target", "p_actual"):
        tot = np.asarray(s.a[key][:, rows], dtype=np.float64).sum(0)[s.valid[key][rows]]
        assert np.allclose(tot, 1.0, atol=1e-3)
    ribo = np.asarray(s.a["p_ribo"][:, rows], dtype=np.int64)
    part = np.asarray(s.a["p_ribo_partial"][:, rows], dtype=np.int64)
    assert (part <= ribo).all()
    m = reg["monomers"]["PD03831"]                       # DnaA: its own row in the view
    tl = s.translation(m["index"], 6)
    assert tl["initiations_total"] == int(init[m["index"]][valid].sum())


def test_a_units_ribosomes_add_up_to_the_per_mrna_lists(reg, run):
    """Per unit, after each tick: the ribosomes on its full-length transcripts add up, over all
    units, to the listener's n_ribosomes_on_each_mRNA; each unit's transcript-ticks counted by
    ribosomes never exceed its full-length transcripts (full_mRNA_counts) over the run: the
    lists hold only those that can still be translated (RNA degradation marks a cleaved one as
    not, before it removes it), and over all units the counts are exactly the lists' entries."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    from viva_wholecell_explorer.run_view import history_table
    s = ExpressionSeries(run, reg)
    d = run.dir / s.DIR
    if not (d / "polysome_hist.npy").exists():
        pytest.skip("this run did not record the per-mRNA ribosome lists")
    ribo, valid = np.load(d / "polysome_ribo.npy"), np.load(d / "polysome_ribo_valid.npy")
    t = history_table(run, ["global_time", *s.POLYSOME, "listeners__rna_counts__full_mRNA_counts"])
    row_of = {float(x): k for k, x in enumerate(s.row_time)}
    keep = {float(x) for x in run.times}
    full = np.zeros(reg["n_mrna_tu"], np.int64)
    entries = 0
    for gt, nr, fc in zip(t["global_time"].to_pylist(), t[s.POLYSOME[1]].to_pylist(),
                          t["listeners__rna_counts__full_mRNA_counts"].to_pylist()):
        k = row_of[float(gt)]
        if nr is not None and valid[k]:
            assert int(ribo[:, k].sum()) == sum(nr)
            if float(gt) in keep:
                entries += len(nr)
        if float(gt) in keep and fc is not None:
            full += np.asarray(fc, np.int64)
    hist = np.load(d / "polysome_hist.npy")
    listed = 0
    for u, t_ in enumerate(reg["tus"]):
        if t_["is_mRNA"] and t_["mrna_pos"] >= 0:
            assert hist[u].sum() <= full[t_["mrna_pos"]]
            listed += int(hist[u].sum())
    assert listed == entries                         # every listed transcript, on its own unit


def test_metabolisms_counts_are_recorded_unwrapped(run, tmp_path_factory):
    """enzyme_kinetics' metabolite counts are each molecule's count when metabolism runs (the
    ledger's, before its change), at its own place in metabolism's order -- water's included,
    which is past int32 and which the emitter used to wrap (the list started as an empty int32
    array; #904)."""
    from viva_wholecell_explorer.process_catalog import load_or_build as catalog
    from viva_wholecell_explorer.run_view import history_table
    E = "listeners__enzyme_kinetics__"
    t = history_table(run, ["global_time", E + "metabolite_counts_init", E + "metabolite_counts_final",
                            "listeners__fba_results__delta_metabolites"])
    row = {float(x): k for k, x in enumerate(t["global_time"].to_pylist())}
    mw = next(k for k, w in enumerate(run.writers) if w["path"].endswith("ecoli-metabolism"))
    mols = catalog(CACHE, index_dir=tmp_path_factory.mktemp("cat"))["flags"]["metabolism_molecules"]
    for tick in (1, len(run.times) - 2):
        r = row[float(run.times[tick])]
        init = t[E + "metabolite_counts_init"][r].as_py()
        final = t[E + "metabolite_counts_final"][r].as_py()
        delta = t["listeners__fba_results__delta_metabolites"][r].as_py()
        assert len(init) == len(mols)
        for i, sp in enumerate(mols):
            before = next(s["before"] for s in run.tick_trace(sp, tick)["steps"] if s["writer"] == mw)
            assert init[i] == before, (tick, sp)
        assert [a + d for a, d in zip(init, delta)] == final


def test_a_genes_degraded_copies_match_the_ledger(reg, run):
    """count_RNA_degraded_per_cistron (rna_degradation_listener), drawn on each gene's page, against
    the ledger: for every stable RNA gene with a bulk species of its own, the copies the listener
    says were degraded are the copies RNA degradation removed."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    ev = next(i for i, w in enumerate(run.writers) if w["path"].endswith("rna-degradation_evolver"))
    n, checked = len(run.times), 0
    for c, cc in enumerate(reg["cistrons"]):
        i = run.species_index.get(cc["id"] + "[c]")
        if cc["mrna_pos"] >= 0 or i is None:
            continue
        t, w, d = run._slice(run.offsets, i, run.tick, run.writer, run.delta)
        assert s.gene(c)["degraded"] == int(-d[(w == ev) & (t < n)].sum()), cc["id"]
        checked += 1
    assert checked > 0


def test_maturation_counts_match_the_ledger(reg, run):
    """unprocessed_rnas_consumed and mature_rnas_generated (rna_maturation_listener), on each unit's
    page and gene's card, against what RNA maturation changed in the ledger: each unprocessed unit's
    copies removed, and each mature RNA's copies added. A variant rRNA is made, then folded into
    its main rRNA: the main's change is its own matured copies plus what its variants folded in
    (each variant's matured copies minus its own change)."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    mat = next(i for i, w in enumerate(run.writers) if w["path"].endswith("rna-maturation"))
    n = len(run.times)

    def changed(sid):
        t, w, d = run._slice(run.offsets, run.species_index[sid], run.tick, run.writer, run.delta)
        return int(d[(w == mat) & (t < n)].sum())
    units = [u for u, t in enumerate(reg["tus"]) if t["unproc_pos"] >= 0]
    assert len(units) == reg["n_unprocessed"]
    for u in units:
        assert s.tu(u, None, 4)["processed_total"] == -changed(reg["tus"][u]["id"]), reg["tus"][u]["id"]
    mains = {c["folded_into"] for c in reg["cistrons"] if c.get("folded_into")}
    folded = dict.fromkeys(mains, 0)
    checked = 0
    for c, cc in enumerate(reg["cistrons"]):
        if cc["mature_pos"] < 0 or cc["id"] in mains:
            continue
        got, want = s.gene(c)["matured"], changed(cc["id"] + "[c]")
        if cc.get("folded_into"):          # a variant: made, then folded into the main rRNA
            folded[cc["folded_into"]] += got - want
        else:
            assert got == want, cc["id"]
        checked += 1
    assert checked == reg["n_mature"] - len(mains)
    index = {cc["id"]: c for c, cc in enumerate(reg["cistrons"])}
    for m in mains:
        assert changed(m + "[c]") == s.gene(index[m])["matured"] + folded[m], m


def test_complexation_events_match_the_ledger(run, sim_data):
    """complexation_events (complexation_listener), shown on each complexation reaction's line, in
    the model's reaction order: the stoichiometry times each reaction's events over the run is
    every molecule's change by complexation in the ledger."""
    from viva_wholecell_explorer.run_view import history_table
    cx = sim_data.process.complexation
    S = np.asarray(cx.stoich_matrix())
    col = "listeners__complexation_listener__complexation_events"
    t = history_table(run, ["global_time", col])
    keep = np.isin(np.asarray(t["global_time"]), run.times)
    E = np.asarray([x for x, k in zip(t[col].to_pylist(), keep) if k], dtype=np.int64)
    assert E.shape[1] == len(cx.ids_reactions) and E.sum() > 0
    w = next(i for i, x in enumerate(run.writers) if x["path"].endswith("ecoli-complexation"))
    n = len(run.times)
    led = []
    for sid in cx.molecule_names:
        tk, ww, d = run._slice(run.offsets, run.species_index[str(sid)], run.tick, run.writer, run.delta)
        led.append(int(d[(ww == w) & (tk < n)].sum()))
    assert np.array_equal(S @ E.sum(axis=0), np.asarray(led))


def test_equilibrium_rates_are_per_product_molecule(run, sim_data):
    """reaction_rates (equilibrium_listener) has one value per product molecule -- every molecule an
    equilibrium reaction makes, in molecule order -- not one per reaction: rate x tick length,
    summed over the run, is each such molecule's change by equilibrium in the ledger."""
    from viva_wholecell_explorer.run_view import history_table
    eq = sim_data.process.equilibrium
    S = np.asarray(eq.stoich_matrix())
    rows = np.flatnonzero(np.any(S > 0, axis=1))
    col = "listeners__equilibrium_listener__reaction_rates"
    t = history_table(run, ["global_time", col])
    tt = np.asarray(t["global_time"], float)
    keep = np.isin(tt, run.times)
    R = np.asarray([x for x, k in zip(t[col].to_pylist(), keep) if k], dtype=float)
    assert R.shape[1] == len(rows)
    # each tick's length is the time to the next row; the last tick has no next row, so it is left
    # out on both sides rather than given an assumed length
    dt = np.diff(tt[keep])
    w = next(i for i, x in enumerate(run.writers) if x["path"].endswith("ecoli-equilibrium"))
    n = len(run.times) - 1
    for k, p in enumerate(rows):
        sid = str(eq.molecule_names[p])
        tk, ww, d = run._slice(run.offsets, run.species_index[sid], run.tick, run.writer, run.delta)
        assert round((R[:-1, k] * dt).sum()) == int(d[(ww == w) & (tk < n)].sum()), sid


def test_an_optional_list_empty_on_every_row_is_skipped(reg, run, tmp_path, monkeypatch):
    """A run made before #903 recorded rna_synth_prob's lists empty on every row (the step waited
    for an off-by-default matrix). Such an optional field is not recorded -- skipped, not a reason to
    refuse the whole expression extraction (the proteins table could not load for those runs)."""
    import types

    import pyarrow as pa
    from viva_wholecell_explorer import regulation, run_view
    real = run_view.history_table
    col = "listeners__rna_synth_prob__promoter_copy_number"

    def emptied(r, cols):
        t = real(r, cols)
        return t.set_column(t.column_names.index(col), col,
                            pa.array([[] for _ in range(t.num_rows)], type=pa.list_(pa.int64())))
    monkeypatch.setattr(run_view, "history_table", emptied)
    E = regulation.ExpressionSeries
    me = types.SimpleNamespace(run=run, reg=reg, COLS=E.COLS, OPTIONAL=E.OPTIONAL, VERSION=E.VERSION,
                               _build_bound=lambda *a: None, _build_polysomes=lambda *a: None)
    d = tmp_path / "expr"
    E._build(me, d, reg)
    assert not (d / "copies.npy").exists() and (d / "target_synth.npy").exists()


def test_metabolite_targets_rebuild_from_the_data(inputs_current, reg):
    """Every FBA target's route (measured / rule / biomass / medium, then linked) rebuilds the
    model's value from the data."""
    targets = reg["sources"]["metabolite_targets"]
    assert all(x["consistent"] for x in targets), [x["species"] for x in targets if not x["consistent"]]


def test_rna_expression_rebuilds_from_the_rnaseq_rows(inputs_current, sim_data):
    """Every measured gene's basal expression is its RNA-seq TPM times one factor all genes share
    (1 / the sum after the operon corrections), and genes the data doesn't cover start at zero."""
    from collections import Counter
    from viva_wholecell_explorer_builders.v2ecoli import provenance as pv   # the rebuild, as the builder runs it
    recs = pv.rna_expression(pv.Sources(), sim_data)
    assert len(recs) == len(sim_data.process.transcription.cistron_data)
    kinds = Counter(r["kind"] for r in recs.values())
    assert kinds["measured"] > 0
    assert all(r["consistent"] is True for r in recs.values() if r["kind"] == "measured")
    assert all(r["consistent"] is not False for r in recs.values())
    # each measured value is the file's own number: its gene's row, in the table and condition the
    # build recorded (whatever those are, and whatever the data says)
    prov = getattr(sim_data, "rnaseq_provenance", None) or {}
    key = prov.get("canonical_key") or "rna_seq_data__rnaseq_rsem_tpm_mean"
    rows = {r["Gene"]: r for r in pv.Sources().table(key)}
    for r in recs.values():
        if r["kind"] == "measured":
            assert r["source"]["key"] == key and r["tus"], r["cistron"]
            assert r["raw"] == float(rows[r["gene_id"]][r["condition"]]), r["cistron"]


def test_complex_stoichiometry_rebuilds_from_the_rows(inputs_current, sim_data):
    """Every complexation reaction's column in the model is rebuilt from its rows: the merges, the
    miscRNA-to-unit renaming, compartment tags, and null counts read as one."""
    from viva_wholecell_explorer_builders.v2ecoli import provenance as pv   # the rebuild, as the builder runs it
    recs = pv.complex_stoichiometry(pv.Sources(), sim_data)
    cx = sim_data.process.complexation
    assert len(recs) == len(cx.ids_reactions)
    assert all(r["consistent"] for r in recs.values())
    s30 = recs["CPLX0-3953_RXN"]                       # 30S subunit: modified row, counts not given
    assert [x["status"] for x in s30["rows"]] == ["original", "modified"]
    assert s30["unknown"] and s30["null"]
    assert sum(r["unknown"] for r in recs.values()) == int(np.sum(cx.reaction_stoichiometry_unknown))


def test_binding_rates_rebuild_or_are_step_7_refits(inputs_current, sim_data):
    """Every binding rate is the file's (or the file's median), except the reverse rates step 7
    refits for one-component TFs' ligands; two-component reactions take their own template's rates."""
    from viva_wholecell_explorer_builders.v2ecoli import provenance as pv   # the rebuild, as the builder runs it
    b = pv.binding_rates(pv.Sources(), sim_data)
    assert all(r["consistent"] is not False for r in b.values())
    refit = [k for k, r in b.items() if r["consistent"] is None]
    assert refit and all(b[k].get("refit", {}).get("step") == 7 for k in refit)
    # a ligand-free phosphorylation takes the ligand-free template, not the ligand-bound one
    r = b["POS-BAES-MONOMER-PHOSPHORYLATION_RXN"]
    assert r["template"] == "POS-HK-PHOSPHORYLATION_RXN" and r["consistent"] is True


def test_kcat_targets_rebuild_from_the_matched_rows(inputs_current, sim_data):
    from viva_wholecell_explorer_builders.v2ecoli import provenance as pv   # the rebuild, as the builder runs it
    k = [r for r in pv.kinetics(pv.Sources(), sim_data).values() if r.get("used_in_fba")]
    ok = [r for r in k if r["consistent"]]
    assert len(ok) >= 0.9 * len(k)
    assert all(r["consistent"] in (True, None) for r in k)       # never a mismatch, only "not matched here"


def test_ppgpp_fold_changes_rebuild_for_every_gene(inputs_current, sim_data):
    from viva_wholecell_explorer_builders.v2ecoli import provenance as pv   # the rebuild, as the builder runs it
    e = pv.ppgpp_expected(pv.Sources(), sim_data)
    assert len(e) == len(sim_data.process.transcription.ppgpp_regulated_genes)
    assert all(g["consistent"] for g in e.values())


def test_mass_fractions_rebuild_at_the_doubling_time(inputs_current, sim_data):
    from viva_wholecell_explorer_builders.v2ecoli import provenance as pv   # the rebuild, as the builder runs it
    f = pv.mass_fractions(pv.Sources(), sim_data)
    assert {x["id"] for x in f} == set(sim_data.mass.mass_fractions)
    assert all(x["consistent"] for x in f)


def test_a_units_ticks_add_up_to_its_bins(reg, run):
    """The raw trace under a unit's per-minute charts (/api/tu-ticks) is the same data, every tick:
    its starts and finishes add up to the totals the binned charts report, one value per tick."""
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries(run, reg)
    busy = max(range(len(reg["tus"])), key=lambda u: s.tu(u, None, 10)["initiations_total"])
    binned, ticks = s.tu(busy, None, 10), s.tu_ticks(busy)
    assert binned["initiations_total"] > 0
    assert len(ticks["started"]) == len(ticks["time"])
    assert sum(ticks["started"]) == binned["initiations_total"]
    if "finished" in ticks:
        assert sum(x or 0 for x in ticks["finished"]) == binned["finished_total"]


def test_the_genes_the_model_leaves_out_are_the_rest_of_its_gene_table(sim_data, tmp_path):
    """model_facts' other genes and the model's own are every gene its input table gives a place, none of them twice; a table
    that puts one of the model's genes elsewhere is not the one it was built from, and gives none."""
    import json
    pytest.importorskip("ecoli_sources")
    from viva_wholecell_explorer_builders.v2ecoli import model_facts as M
    folder = M._gene_tables()[0]
    rows = M._tsv(folder / "genes.tsv")
    placed = {r["id"]: r for r in rows if r["left_end_pos"] not in ("", "null") and r["right_end_pos"] not in ("", "null")}
    mine = {str(g) for g in sim_data.process.transcription.cistron_data["gene_id"]}
    others = M._other_genes(sim_data)
    ids = [g["id"] for g in others]
    assert others and len(ids) == len(set(ids)) and not mine & set(ids) and mine | set(ids) == set(placed)
    for g in others:
        r = placed[g["id"]]
        assert (g["from"], g["to"], g["forward"]) == (int(r["left_end_pos"]), int(r["right_end_pos"]), "+" in r["direction"])
        assert g["symbol"] == (g["id"] if r["symbol"] in ("", "null") else r["symbol"])
    kinds = {x["id"]: x["type"] for x in M._tsv(folder / "rnas.tsv")}
    assert {kinds[json.loads(placed[i]["rna_ids"])[0]] for i in ids} <= set(M.LEFT_OUT)
    (tmp_path / "rnas.tsv").write_text((folder / "rnas.tsv").read_text())
    lines, one = (folder / "genes.tsv").read_text().splitlines(), sorted(mine)[0]
    moved = [x.replace(placed[one]["left_end_pos"], "1").replace(placed[one]["right_end_pos"], "9") if f'"{one}"' in x else x for x in lines]
    assert moved != lines
    (tmp_path / "genes.tsv").write_text("\n".join(moved))
    assert M._other_genes(sim_data, [tmp_path]) is None and M._other_genes(sim_data, [tmp_path, folder]) == others


def test_genome_positions_are_the_ones_in_the_models_input_files(sim_data):
    """model_facts' genome facts turn each gene's place (bp from the origin) back into the position its input file gives."""
    import csv
    import json
    src = pytest.importorskip("ecoli_sources")
    from viva_wholecell_explorer_builders.v2ecoli.model_facts import _genome
    G = _genome(sim_data)
    rows = csv.DictReader((x for x in (Path(src.__path__[0]) / "data/flat/genes.tsv").read_text().splitlines()
                           if not x.startswith("#")), delimiter="\t")
    want = {json.loads(r["rna_ids"])[0]: int(float(r["left_end_pos" if "+" in r["direction"] else "right_end_pos"]))
            for r in rows if r["left_end_pos"] not in ("", "null") and r["right_end_pos"] not in ("", "null")}
    c = sim_data.process.transcription.cistron_data
    at = {str(i): (G["origin"] + int(x) + (G["before"] if x < 0 else 0) - 1) % G["length"] + 1
          for i, x in zip(c["id"], c["replication_coordinate"])}
    both = at.keys() & want.keys()
    assert len(both) > 4000 and min(c["replication_coordinate"]) < 0 < max(c["replication_coordinate"])
    assert {i: at[i] for i in both} == {i: want[i] for i in both}


def test_two_component_systems_hold_every_protein_pair_and_reaction_of_the_model_once(sim_data):
    """model_facts' two-component systems against the model's own lists: each protein's two forms are the model's pair,
    each in one system; each reaction in one system; a system's forms are what its reactions make and use."""
    from viva_wholecell_explorer_builders.v2ecoli.model_facts import _two_component
    t = sim_data.process.two_component_system
    systems = _two_component(sim_data)["systems"]
    pairs = [(p["off"], p["on"]) for s in systems for p in s["proteins"]]
    assert sorted(pairs) == sorted((str(a), str(b)) for a, b in t.independent_to_dependent_molecules.items())
    assert sorted(r for s in systems for r in s["reactions"]) == sorted(map(str, t.rxn_ids))
    kind = dict(zip(map(str, t.molecule_names), map(str, t.molecule_types)))
    S, names, rxns = np.asarray(t.stoich_matrix()), list(map(str, t.molecule_names)), list(map(str, t.rxn_ids))
    shared = {"ATP", "ADP", "Pi", "WATER", "PROTON"}
    for s in systems:
        assert [p["role"] for p in s["proteins"]].count("regulator") == 1 and s["proteins"][-1]["role"] == "regulator"
        forms = {x for p in s["proteins"] for x in (p["off"], p["on"])}
        used = {names[i] for r in s["reactions"] for i in np.flatnonzero(S[:, rxns.index(r)])}
        assert {m for m in used if kind[m] not in shared} == forms, s["id"]
        for p in s["proteins"]:
            assert (p["ligand"] is not None) == (kind[p["off"]] == "HK-LIGAND"), p
        # a switched-off form: made by an equilibrium reaction from this system's sensor, in no two-component reaction
        eq = sim_data.process.equilibrium
        E, eqn = np.asarray(eq.stoich_matrix()), list(map(str, eq.molecule_names))
        off = {p["off"] for p in s["proteins"] if p["role"] == "sensor"}
        want = {eqn[i] for m in off if m in eqn for j in np.flatnonzero(E[eqn.index(m)] < 0)
                for i in np.flatnonzero(E[:, j] > 0) if eqn[i] not in names}
        assert {d["off"] for d in s["idle"]} == want and all(d["of"] in off for d in s["idle"]), s["id"]


def test_each_transcription_factors_two_forms_are_the_ones_the_binding_process_weighs(sim_data):
    """model_facts' transcription factors against v2ecoli's own binding process, set up from the same model: the same
    factors in the same order, and for each the active and inactive molecules its chance of binding is worked out from."""
    import inspect
    from v2ecoli.processes.tf_binding import TfBinding
    from viva_wholecell_explorer_builders.v2ecoli.model_facts import _tf_binding
    factors = _tf_binding(sim_data)["factors"]
    r = sim_data.process.transcription_regulation
    assert [f["id"] for f in factors] == [str(x) for x in r.tf_ids]
    species = {str(x) for x in sim_data.internal_state.bulk_molecules.bulk_data["id"]}
    for f in factors:
        assert f["active"] in species, f
        assert (f["inactive"] is None) == (r.tf_to_tf_type[f["id"]] == "0CS"), f
        assert f["inactive"] is None or (f["inactive"] in species and f["inactive"] != f["active"]), f
    # what the card says of the chance: the active share of the copies; and 1 for a factor with no inactive form
    for a, b in ((1, 3), (7, 7), (5, 0)):
        assert r.p_promoter_bound_tf(a, b) == a / (a + b)
    assert 'self.tf_to_tf_type[tf_id] == "0CS"' in inspect.getsource(TfBinding.update)


def test_a_factor_is_said_to_be_switched_on_or_off_by_its_ligand_as_the_binding_process_has_it(sim_data, reg):
    """Each one-component factor's label against its forms: active with its ligand where the model's ligand-bound form is
    the one that binds promoters, else active without it."""
    r = sim_data.process.transcription_regulation
    one = [t for t in reg["tfs"] if t["type"] == "1CS"]
    for t in one:
        on = str(r.active_to_bound[t["id"]]) == t["id"]
        assert t["type_label"] == ("active when bound to its ligand" if on else "active when not bound to its ligand"), t["id"]
    assert len({t["type_label"] for t in one}) == 2          # the model has both kinds


def test_the_dnaa_box_groups_and_forms_are_the_ones_the_models_binding_step_uses(sim_data):
    """whole_cell's DnaA boxes against v2ecoli's own binding step: the same group numbers, forms and molecules, and the
    low-affinity group taking DnaA-ATP only."""
    from v2ecoli.steps import dnaa_box_binding as b
    from viva_wholecell_explorer_builders.v2ecoli.model_facts import _unique_pools
    from viva_wholecell_explorer_builders.v2ecoli.whole_cell import PROCESSES
    P = next(p for p in PROCESSES if p["key"] == "dnaa_boxes")
    assert P["writer"] == b.NAME
    assert {f["value"]: f["species"] for f in P["forms"]} == {b.FORM_BOUND_ATP: b.DNAA_ATP_ID, b.FORM_BOUND_ADP: b.DNAA_ADP_ID}
    pools = {p["value"]: p for p in P["pools"]}
    assert set(pools) == {b.POOL_CHROMOSOMAL_HIGH, b.POOL_ORIC_HIGH, b.POOL_ORIC_LOW, b.POOL_PROMOTER_HIGH}
    assert [v for v, p in pools.items() if p["forms"] == [b.FORM_BOUND_ATP]] == [b.POOL_ORIC_LOW]
    # the groups as the model facts name them, in the order of their numbers
    said = _unique_pools(sim_data)["DnaA_box"]
    assert said["column"] == P["columns"]["pool"] and len(said["pools"]) == len(pools)
    for k, name in enumerate(said["pools"]):
        assert all(w in pools[k]["label"] for w in name.replace(",", "").split()), (name, pools[k]["label"])


def test_the_free_polymerase_of_the_transcription_card_is_the_one_the_model_draws_from(sim_data):
    from viva_wholecell_explorer_builders.v2ecoli.whole_cell import PROCESSES
    P = next(p for p in PROCESSES if p["key"] == "transcription")
    assert P["free"] == sim_data.molecule_ids.full_RNAP
