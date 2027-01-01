"""Recording a viva-mgen run (``ledger_mgen``): the recorder's bookkeeping on a synthetic cell, the
reader on a ledger of real-number changes, and a real recording of viva-mgen's cell when
``VIVA_MGEN_REPO`` names a viva-mgen checkout with its ``.venv`` (skipped otherwise).

Expected values are computed from the synthetic cell's own updates, never written here.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from viva_wholecell_explorer import ledger_mgen
from viva_wholecell_explorer.run_view import RunLedger


class _Proc:
    """A process that returns the changes it is given, one call at a time, as viva-mgen's do."""
    def __init__(self, updates):
        self.updates = list(updates)

    def update(self, *args, **kwargs):
        return self.updates.pop(0)


def _cell(genes, protein0, rna0, atp0):
    return {"transcriptome": {"rna_counts": dict(zip(genes, rna0))},
            "proteome": {"protein_counts": dict(zip(genes, protein0))},
            "metabolism": {"atp": atp0, "gtp": 0.0}}


def _apply(cell, path, change):
    group, store = path
    if isinstance(change, dict):
        for k, v in change.items():
            cell[group][store][k] = cell[group][store].get(k, 0.0) + v
    else:
        cell[group][store] += change


def _stub(cell, updates_by_proc):
    """A stand-in composite: its state, and one node per process wired to the cell's stores."""
    wiring = {"rna": ["cell", "transcriptome", "rna_counts"], "protein": ["cell", "proteome", "protein_counts"],
              "atp": ["cell", "metabolism", "atp"]}
    state = {"cell": cell, "global_time": 0.0}
    for name, ups in updates_by_proc.items():
        state[name] = {"instance": _Proc(ups), "outputs": {p: wiring[p] for u in ups for p in u}}
    return type("Sim", (), {"state": state})()


def test_the_recorder_credits_each_change_to_its_process_and_its_sums_close():
    genes = ["dnaN", "MG_002", "gyrB"]                    # a symbol, an id, and a symbol
    gene_ids = {"dnaN": "MG_001", "MG_002": "MG_002", "gyrB": "MG_003"}
    # not monotone, fractional protein, whole RNA, a pool
    ups = {"translation": [{"protein": {"dnaN": 1.5, "gyrB": 0.25}, "atp": -40.0},
                           {"protein": {"MG_002": 3.0}, "atp": -12.5}],
           "protein_decay": [{"protein": {"dnaN": -0.75}}, {"protein": {"gyrB": -0.25, "dnaN": -0.5}}],
           "transcription": [{"rna": {"MG_002": 2.0}}, {"rna": {"dnaN": 1.0, "MG_002": -1.0}}]}
    cell = _cell(genes, [5.5, 0.0, 2.25], [0.0, 3.0, 1.0], 1000.0)
    sim = _stub(cell, ups)
    rec = ledger_mgen.MgenRecorder(sim, gene_ids)
    paths = {"rna": ("transcriptome", "rna_counts"), "protein": ("proteome", "protein_counts"),
             "atp": ("metabolism", "atp")}
    initial = rec.initial.copy()
    for step in range(2):                                 # each process called once per step
        for name in ups:
            out = sim.state[name]["instance"].update({}, 1.0)
            for port, change in out.items():
                _apply(cell, paths[port], change)
    rows = rec.take_bin()
    total = np.zeros(rec.n)
    for _, i, d in rows:
        total[i] += d
    assert np.allclose(initial + total, rec.amounts(), rtol=ledger_mgen.RTOL, atol=ledger_mgen.ATOL)
    # each change is the process's own: the sum of what it returned, per species
    writer = {w["path"]: k for k, w in enumerate(rec.writers)}
    sid = {s: i for i, s in enumerate(rec.bulk_ids)}
    got = {(w, i): d for w, i, d in rows}
    want_dnaN = sum(u["protein"].get("dnaN", 0.0) for u in ups["translation"] if "protein" in u)
    assert got[(writer["translation"], sid["MG_001_MONOMER[c]"])] == pytest.approx(want_dnaN)
    assert got[(writer["transcription"], sid["MG_002[c]"])] == pytest.approx(2.0 - 1.0)
    assert ("atp[c]" in sid) and got[(writer["translation"], sid["atp[c]"])] == pytest.approx(-40.0 - 12.5)
    assert rec.take_bin() == []                           # a bin's changes are taken once


def test_a_key_names_a_gene_only_when_it_is_that_genes_id_or_its_own_symbol():
    genes = [{"gene_id": "MG_001", "symbol": "dnaN"}, {"gene_id": "MG_094", "symbol": "dnaB"},
             {"gene_id": "MG_349", "symbol": "dnaB"}, {"gene_id": "MG_002", "symbol": ""}]
    keys, shared = ledger_mgen.gene_keys(genes)
    assert keys["dnaN"] == "MG_001" and keys["MG_002"] == "MG_002" and keys["MG_094"] == "MG_094"
    assert "dnaB" not in keys and shared == {"dnaB": ["MG_094", "MG_349"]}


def _ledger(tmp_path, initial, rows, times, columns, values):
    """A continuous-count run folder as ledger_mgen writes it: rows (tick, writer, species, change)."""
    n = len(initial)
    tick, writer, idx, delta = (np.asarray(c) for c in zip(*rows))
    order = np.argsort(idx, kind="stable")
    offsets = np.concatenate([[0], np.cumsum(np.bincount(idx, minlength=n))])
    np.savez(tmp_path / "ledger.npz", offsets=offsets, tick=tick[order].astype(np.int32),
             writer=writer[order].astype(np.int16), delta=delta[order].astype(float), times=np.asarray(times, float),
             initial=np.asarray(initial, float), tick_check_tick=np.arange(len(times), dtype=np.int32),
             tick_check_bulk=np.ones(len(times), np.int8), tick_check_unique=np.ones(len(times), np.int8))
    np.savez(tmp_path / "measurements.npz", columns=np.asarray(columns), values=np.asarray(values, float))
    meta = {"ledger_version": 4, "counts": "continuous", "measurements": "measurements.npz",
            "bulk_ids": [f"S{i}[c]" for i in range(n)], "writers": [{"path": "a", "label": "a"}, {"path": "b", "label": "b"}],
            "closure": {"verified": True, "checkpoints": [{"time": times[-1]}]}, "cache_dir": str(tmp_path),
            "sim_data_sha256": "x", "seed": 0, "simulated_s": times[-1], "divided": False, "n_ticks": len(times)}
    (tmp_path / "meta.json").write_text(json.dumps(meta))
    return RunLedger(tmp_path)


def test_a_ledger_of_real_number_changes_reads_as_the_model_keeps_it(tmp_path):
    initial = [2.5, 10.0]
    rows = [(0, 0, 0, 0.75), (1, 1, 0, -1.25), (2, 0, 0, 0.5), (1, 0, 1, 3.0)]
    times = [60.0, 120.0, 180.0]
    run = _ledger(tmp_path, initial, rows, times, ["global_time", "listeners__physiology__mass"],
                  [[0.0, 4.0], [60.0, 4.5], [120.0, 4.25], [180.0, 5.0]])
    counts = run.bulk_counts("S0[c]")
    want = initial[0] + np.cumsum([sum(d for t, w, i, d in rows if i == 0 and t == k) for k in range(len(times))])
    assert run.continuous and np.allclose(counts, want)       # fractions kept, not rounded
    s = run.species("S0[c]")
    by = {r["label"]: r for r in s["writers"]}
    assert by["a"]["made"] == pytest.approx(0.75 + 0.5) and by["b"]["used"] == pytest.approx(1.25)
    want_end = float(want[-1])
    assert s["final"] == pytest.approx(want_end) and s["initial"] + s["net"] == pytest.approx(want_end)  # not rounded
    binned = sum(sum(x["values"]) for x in s["bins"]["series"])
    assert binned == pytest.approx(s["net"])                  # the When chart's bins are not truncated either
    t = run.read_history(["listeners__physiology__mass"])     # its measurements, as the run's own output
    assert t.column_names == ["global_time", "listeners__physiology__mass"]
    assert t["listeners__physiology__mass"].to_pylist() == [4.0, 4.5, 4.25, 5.0]


REPO = Path(os.environ["VIVA_MGEN_REPO"]).expanduser() if os.environ.get("VIVA_MGEN_REPO") else None


@pytest.mark.skipif(REPO is None or not (REPO / ".venv" / "bin" / "python").exists(),
                    reason="set VIVA_MGEN_REPO to a viva-mgen checkout with its .venv")
def test_a_recording_of_viva_mgen_checks_every_bin_and_names_species_as_its_index(tmp_path):
    src = Path(ledger_mgen.__file__).resolve().parents[1]
    out = tmp_path / "run"
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(REPO), str(src)]))
    subprocess.run([str(REPO / ".venv" / "bin" / "python"), "-W", "ignore", "-m", "viva_wholecell_explorer.ledger_mgen",
                    "--cache", str(REPO / "datasets"), "--out", str(out), "--duration", "600"],
                   cwd=REPO, env=env, check=True, capture_output=True)
    run = RunLedger(out)
    meta = run.meta
    assert meta["closure"]["verified"] and meta["tick_checks"]["bulk_failed"] == 0
    assert meta["unparsed_update_items"] == 0 and len(run.times) == meta["n_ticks"]
    assert meta["simulated_s"] == run.times[-1] - meta["start_time_s"]
    # species are the name index's, except the keys viva-mgen shares between genes (listed)
    from viva_wholecell_explorer_builders.mgen import build_sha256
    assert meta["sim_data_sha256"] == build_sha256(REPO / "datasets")
    unmatched = {f"{k}[c]" for k in meta["unmatched_gene_keys"]} | {f"{k}_MONOMER[c]" for k in meta["unmatched_gene_keys"]}
    unmatched |= set(meta["non_coding_protein_entries"])     # the model's own, listed
    from viva_wholecell_explorer import builders
    index = builders.build_now("name_index", REPO / "datasets", REPO, tmp_path / "idx")
    species = {c["species"] for e in index["entries"].values() for c in e["compartments"]}
    named = [s for s in run.bulk_ids if s not in unmatched]
    assert named and all(s in species for s in named)          # each is a molecule page's own species
    # of those, a protein amount that changes has a page under the model's name for it, and its list row its amounts
    from viva_wholecell_explorer.catalog import bulk_change, proteins
    change = bulk_change(run)
    moved = {s for s in unmatched if s.endswith("_MONOMER[c]") and s in change and change[s] != (0.0, 0.0)}
    kept = {c["species"] for e in index["entries"].values() if e.get("kept_as") for c in e["compartments"]}
    assert moved and moved <= kept
    from types import SimpleNamespace
    reg = builders.build_now("regulation", REPO / "datasets", REPO, tmp_path / "idx")
    rows = {r["id"]: r for r in proteins(SimpleNamespace(**index), reg, run)[1]}
    assert all((rows[s[:-3]]["start"], rows[s[:-3]]["end"]) == change[s] and rows[s[:-3]]["kept_as"] for s in moved)
    assert run.read_history(["listeners__physiology__mass"]).num_rows == meta["n_ticks"] + 1
    # every reaction's flux, each bin, by the reaction ids its name index gives its metabolic reactions
    from viva_wholecell_explorer.run_view import ReactionFluxes
    fx = ReactionFluxes(run)
    assert meta["reaction_fluxes"] == ReactionFluxes.FILE and fx.flux_t.shape == (len(fx.rxn_ids), meta["n_ticks"])
    assert list(fx.row_time) == list(run.times) and fx.unit == ledger_mgen.FLUX_UNIT
    metabolic = {r for r, x in index.get("reactions", {}).items() if x.get("type") == "metabolic"}
    assert metabolic and set(fx.rxn_ids) <= metabolic
    assert (np.abs(np.nan_to_num(fx.flux_t)) > 0).any(axis=1).sum() > 0
    # a snapshot no process had computed at the start is blank there, never 0; recorded from the first bin
    blank = meta["unmeasured_at_start"]
    assert "listeners__physiology__volume" in blank and "listeners__physiology__mass" not in blank
    assert all(np.isnan(run.read_history([c])[c].to_numpy()[0]) for c in blank)
    assert all(np.isfinite(run.read_history([c])[c].to_numpy()[1]) for c in blank)


def test_a_list_leaves_blank_what_a_recording_did_not_cover():
    """An entry with none of its species recorded gets no run values (a blank, never a 0), and neither does one
    with only some of them recorded: the sum of the rest would pass for all of it."""
    from viva_wholecell_explorer.catalog import run_counts
    change = {"A[c]": (2.0, 5.5), "B[e]": (1.0, 0.25)}
    e = lambda *sp: {"compartments": [{"species": x} for x in sp]}
    assert run_counts(change, e("C[c]")) is None
    assert run_counts(change, e("A[c]", "B[e]", "C[c]")) is None
    got = run_counts(change, e("A[c]", "B[e]"))
    assert got == {"start": 3.0, "end": 5.75, "net": 5.75 - 3.0}


def test_a_gene_the_model_keeps_under_a_shared_key_says_so():
    from types import SimpleNamespace
    from viva_wholecell_explorer.server import _not_recorded
    run = SimpleNamespace(meta={"unmatched_gene_keys": {"dnaB": ["MG_094", "MG_349"]},
                                "covers": "each gene's RNA and protein"})
    why = _not_recorded(run, {"gene": {"id": "MG_349"}, "in_model": True})
    assert "dnaB" in why and "MG_094" in why
    assert "each gene's RNA and protein" in _not_recorded(run, {"gene": {"id": "MG_999"}, "in_model": True})
    assert _not_recorded(run, {"in_model": False}) == "Not in the model."


def test_a_recording_that_wrote_what_it_covers_as_recorded_still_opens_and_lists(tmp_path):
    """viva-mgen recordings of 2026-12-09 wrote what they cover as meta "recorded", a key that in a run's
    metadata means a run opened from a lineage's own output (a dict): the run list then failed. They are
    read as "covers", and the recorder now writes that."""
    import json
    from viva_wholecell_explorer import ledger_mgen
    from viva_wholecell_explorer.anomalies import run_flags
    from viva_wholecell_explorer.run_view import _read_meta
    (tmp_path / "meta.json").write_text(json.dumps({"recorded": ledger_mgen.COVERS, "bulk_ids": []}))
    meta = _read_meta(tmp_path / "meta.json")
    assert meta["covers"] == ledger_mgen.COVERS and "recorded" not in meta
    run_flags(meta)                                        # what broke the run list
    src = open(ledger_mgen.__file__, encoding="utf-8").read()
    assert '"covers": COVERS' in src and '"recorded":' not in src


def test_the_measurements_declared_are_the_ones_recorded():
    """One rule names a viva-mgen cell's measurements for both the recorder and the process catalog, so
    the model lists them before any run and a run records the same columns: every number in a store
    group, and the entries of a small map of numbers; never a per-gene map (the ledger's) or text."""
    from viva_wholecell_explorer.ledger_mgen import _scalars
    from viva_wholecell_explorer_builders.mgen import measurement_columns
    genes = {f"G{i}": float(i) for i in range(25)}                    # larger than a small map: amounts
    cell = {"physiology": {"mass": 3.5, "dividing": True, "note": "text"},
            "metabolism": {"mass_fractions": {"protein": 0.25, "rna": 0.75}, "atp": 7},
            "transcriptome": {"rna_counts": genes}, "global": 1.0}
    cols = measurement_columns(cell)
    assert cols == {"listeners__physiology__mass": 3.5, "listeners__physiology__dividing": 1.0,
                    "listeners__metabolism__mass_fractions__protein": 0.25,
                    "listeners__metabolism__mass_fractions__rna": 0.75, "listeners__metabolism__atp": 7.0}
    assert _scalars(cell) == cols


@pytest.mark.skipif(REPO is None, reason="set VIVA_MGEN_REPO to a viva-mgen checkout")
def test_viva_mgens_catalog_declares_its_measurements_and_their_writers(tmp_path):
    import json
    import subprocess
    out = tmp_path / "catalog.json"
    src = Path(__file__).resolve().parents[1] / "src"
    code = ("import json,sys; from viva_wholecell_explorer_builders.mgen import process_catalog as c;"
            f"json.dump(c.build(None), open({str(out)!r}, 'w'))")
    subprocess.run([str(REPO / ".venv" / "bin" / "python"), "-W", "ignore", "-c", code], cwd=REPO,
                   env=dict(os.environ, PYTHONPATH=os.pathsep.join([str(REPO), str(src)])), check=True,
                   capture_output=True)
    cat = json.loads(out.read_text())
    declared = {f["listener"] for f in cat["listener_fields"]}
    written = {g for p in cat["processes"].values() for g in p["writes_listeners"]}
    assert declared and written and written <= declared
    assert all(f["column"].startswith(f"listeners__{f['listener']}__") for f in cat["listener_fields"])
    from viva_wholecell_explorer.measurements import AREAS
    general = {name for name, _, _ in AREAS}
    areas = {f.get("area") for f in cat["listener_fields"]}
    assert areas - {None} and areas - {None} <= general            # its groups under the general areas only


@pytest.mark.parametrize("source, strain", [
    ("M. genitalium G37", "G37"),                         # the short name, then the strain
    ("Mycoplasma genitalium G-37", "G-37"),               # the full name
    ("M. pneumoniae M129", None),                         # another organism: not this one's strain
    ("Karr 2012 reconstruction", None),                   # no organism named
    ("M. genitalium", None),                              # the organism, but no strain
    ("M. genitalium G37 and others", None),               # not a single strain name
])
def test_the_strain_is_the_one_the_genome_length_comes_from(tmp_path, source, strain):
    import csv
    from viva_wholecell_explorer_builders.mgen.model_identity import _genome_strain
    with open(tmp_path / "parameters.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["parameter", "value", "units", "source", "description"])
        w.writerow(["n_genes", "525", "count", "M. genitalium X1", "a row that is not the genome length"])
        w.writerow(["genome_length_bp", "580070", "bp", source, "Chromosome length"])
    assert _genome_strain(tmp_path, "Mycoplasma genitalium", "M. genitalium") == strain


def test_no_parameters_file_means_no_strain(tmp_path):
    from viva_wholecell_explorer_builders.mgen.model_identity import _genome_strain
    assert _genome_strain(tmp_path, "Mycoplasma genitalium", "M. genitalium") is None


@pytest.mark.skipif(REPO is None, reason="set VIVA_MGEN_REPO to a viva-mgen checkout")
def test_viva_mgens_pipeline_is_read_from_its_own_code(tmp_path):
    """Its data files, the loaders that read them (files named in their code), and who calls each: every
    loader reads a file of the build, and the processes named are the cell's own."""
    import json
    import subprocess
    out = tmp_path / "pipeline.json"
    src = Path(__file__).resolve().parents[1] / "src"
    code = ("import json; from viva_wholecell_explorer_builders.mgen import model_pipeline as m, process_catalog as c;"
            f"json.dump({{'p': m.build(None), 'c': c.build(None)}}, open({str(out)!r}, 'w'))")
    subprocess.run([str(REPO / ".venv" / "bin" / "python"), "-W", "ignore", "-c", code], cwd=REPO,
                   env=dict(os.environ, PYTHONPATH=os.pathsep.join([str(REPO), str(src)])), check=True, capture_output=True)
    got = json.loads(out.read_text())
    p, procs = got["p"], set(got["c"]["processes"])
    names = {f["name"] for f in p["files"]}
    assert names and p["kind"] == "loaders"
    assert p["loaders"] and all(set(x["files"]) and set(x["files"]) <= names for x in p["loaders"])
    assert all(set(x["used_by"]["processes"]) <= procs for x in p["loaders"])
    assert any(x["used_by"]["processes"] for x in p["loaders"])
    for f in p["files"]:                                   # a file's loaders are those that read it
        assert set(f["readers"]) == {x["name"] for x in p["loaders"] if f["name"] in x["files"]}


class _Net:
    """A reaction network as a flux-balance library holds one: reactions with ids, and ``optimize`` giving a
    solution whose fluxes are indexed by reaction id."""
    def __init__(self, ids, solutions):
        self.reactions = [type("R", (), {"id": i})() for i in ids]
        self._solutions = list(solutions)
        self.calls = 0

    def optimize(self):
        self.calls += 1
        return self._solutions.pop(0)


class _Fluxes:
    """A solution's fluxes as a flux-balance library gives them (a series indexed by reaction id): what the recorder
    uses of one, so the test needs no data-frame library."""
    def __init__(self, values, index):
        self.index, self._v = list(index), dict(zip(index, values))

    def reindex(self, ids):
        return _Fluxes([self._v.get(i, np.nan) for i in ids], ids)

    def to_numpy(self, dtype=None):
        return np.asarray([self._v[i] for i in self.index], dtype)


def _solution(ids, values, status="optimal"):
    return type("Sol", (), {"status": status, "fluxes": _Fluxes(values, ids)})()


class _Fba:
    """A process that solves its network once per update, as viva-mgen's metabolism does."""
    def __init__(self, net):
        self._model = net

    def update(self, *args, **kwargs):
        self._model.optimize()
        return {}


def test_each_reactions_flux_is_its_mean_over_the_bins_successful_solves():
    ids = ["R_a", "R_b", "R_c"]                     # a solution indexed in another order is read by id
    v1, v2 = [1.0, -2.0, 0.5], [3.0, 4.0, 0.0]
    net = _Net(ids, [_solution(ids, v1), _solution(ids[::-1], v2[::-1]), _solution(ids, [9.0] * 3, "infeasible"),
                     _solution(ids, [7.0] * 3, "infeasible"), _solution(ids, [5.0] * 3)])
    proc = _Fba(net)
    sim = type("Sim", (), {"state": {"metabolism": {"instance": proc}, "other": {"instance": _Proc([])}}})()
    fba = ledger_mgen.FbaFluxes(sim)
    assert fba.rxn_ids == ids
    proc.update(); proc.update(); proc.update()
    assert np.allclose(fba.take_bin(), (np.asarray(v1) + np.asarray(v2)) / 2), "a failed solve is not counted"
    proc.update()
    assert np.isnan(fba.take_bin()).all(), "a bin whose solves all failed is NaN, never 0"
    assert fba.failed == 2
    net.optimize()  # outside the process's update the network is not watched
    assert fba.take_bin() is not None and np.isnan(fba.take_bin()).all()
    assert "optimize" not in vars(net), "the network is left with its own optimize"


def test_a_cell_with_no_network_records_no_fluxes():
    sim = type("Sim", (), {"state": {"p": {"instance": _Proc([])}}})()
    assert ledger_mgen.FbaFluxes(sim).take_bin() is None


def test_a_runs_flux_file_reads_back_as_written(tmp_path):
    from viva_wholecell_explorer.run_view import ReactionFluxes
    ids, flux, times = ["R_a", "R_b"], np.asarray([[1.0, np.nan], [-2.0, 3.0]], np.float32), [60.0, 120.0]
    np.savez_compressed(tmp_path / ReactionFluxes.FILE, rxn_ids=np.asarray(ids), flux_t=flux,
                        row_time=np.asarray(times), unit=np.asarray(ledger_mgen.FLUX_UNIT))
    run = type("Run", (), {"dir": tmp_path})()
    assert ReactionFluxes.available(run)
    got = ReactionFluxes(run)
    assert got.rxn_ids == ids and got.unit == ledger_mgen.FLUX_UNIT and list(got.row_time) == times
    assert np.array_equal(got.flux_t, flux, equal_nan=True)


def test_a_snapshot_no_process_has_computed_is_blank_at_the_start():
    class _P:
        def __init__(self, types):
            self.types = types

        def outputs(self):
            return self.types
    sim = type("Sim", (), {"state": {
        "mass": {"instance": _P({"volume": "overwrite[float]", "mass": "float"}),
                 "outputs": {"volume": ["cell", "physiology", "volume"], "mass": ["cell", "physiology", "mass"]}},
        "other": {"instance": _P({}), "outputs": {}}}})()
    snaps = ledger_mgen.snapshot_stores(sim)
    assert snaps == {("physiology", "volume")}
    cell = {"physiology": {"volume": 0.0, "mass": 3.5, "fractions": {"a": 0.0}}}
    got = ledger_mgen._measured_at_start(ledger_mgen._scalars(cell), snaps)
    assert got == {"listeners__physiology__mass": 3.5, "listeners__physiology__fractions__a": 0.0}

