"""The conformance check every model must pass (``viva_wholecell_explorer.conformance``).

Two parts:

* the checker itself, on synthetic models, recordings and server answers, each with one planted mistake:
  every check must catch the mistake it is for, and pass the same data without it (no model needed);
* each model this machine has, checked end to end: viva-mgen (``VIVA_MGEN_REPO``: records a short run),
  v2ecoli (its checkout; its model, and a recording when ``V2ECOLI_RUN`` names one), vEcoli
  (``VECOLI_REPO`` and ``VECOLI_CACHE``). A model that is not here is skipped, saying so.
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from viva_wholecell_explorer import conformance as cf, molecule_ids


# --------------------------------------------------------------------------- #
# a small synthetic model, with nothing wrong in it
# --------------------------------------------------------------------------- #

def _entry(name, kind, species, count=None, gene=None):
    return {"name": name, "kind": kind, "in_model": True, "texts": [["name", name]], "gene": gene,
            "compartments": [{"tag": s.split("[")[1][:-1], "species": s, "count": count} for s in species]}


def _model():
    entries = {
        "atp": _entry("ATP", "metabolite", ["atp[c]"], 100),
        "glc": _entry("glucose", "metabolite", ["glc[c]", "glc[e]"], 7),
        "G1": _entry("g1 mRNA", "mRNA", ["G1[c]"], 2, {"id": "G1"}),
        "G1_MONOMER": _entry("G1 protein", "protein", ["G1_MONOMER[c]"], 30, {"id": "G1"}),
        "G2_MONOMER": _entry("G2 protein", "protein", ["G2_MONOMER[c]"], 5, {"id": "G2"}),
        "CPLX": _entry("a dimer", "complex", ["CPLX[c]"], 0),
        "ELSEWHERE": {"name": "a name the model lacks", "kind": "metabolite", "in_model": False,
                      "texts": [["name", "x"]], "compartments": []},
    }
    reactions = {"R1": {"type": "metabolic", "stoich": {"glc[e]": -1.0, "glc[c]": 1.0, "atp[c]": -1.0},
                        "catalysts": ["G1_MONOMER[c]"]},
                 "CPLX_RXN": {"type": "complexation", "stoich": {"G1_MONOMER[c]": -2.0, "CPLX[c]": 1.0},
                              "catalysts": []}}
    regulation = {"monomers": {"G1_MONOMER": {"id": "G1_MONOMER[c]"}, "G2_MONOMER": {"id": "G2_MONOMER[c]"}},
                  "tus": [{"id": "G1[c]"}], "complexes": {"CPLX": [{"monomer": "G1_MONOMER", "n": 2.0}]}}
    catalog = {"processes": {"translation": {"inputs": {"rna": "rna"}, "outputs": {"protein": "protein"}},
                             "decay": {"inputs": {}, "outputs": {"protein": "protein"}}}}
    identity = {"organism": {"name": "Genus species"}, "examples": [["glucose", "glc"], ["R", "reaction:R1"],
                                                                     ["translation", "process:translation"]]}
    return {"entries": entries, "reactions": reactions}, regulation, catalog, identity


def _failed(report) -> set:
    return {c.name for c in report.failed()}


def _views(index, reg, cat, ident):
    return cf.check_views(index, reg, cat, ident)


def test_a_model_with_nothing_wrong_passes_every_view_check():
    r = _views(*_model())
    assert r.ok and not [c for c in r.checks if c.notice], r.text()


@pytest.mark.parametrize("plant, check", [
    (lambda ix, rg, ct, idn: ix["entries"]["atp"].pop("texts"), "every entry has a name"),
    (lambda ix, rg, ct, idn: ix["entries"]["atp"].update(kind="fluid"), "every entry's kind is one the pages know"),
    (lambda ix, rg, ct, idn: ix["entries"]["G2_MONOMER"]["compartments"].append({"species": "atp[c]"}),
     "each species belongs to one entry"),
    (lambda ix, rg, ct, idn: ix["entries"]["G2_MONOMER"]["compartments"][0].update(species="G3_MONOMER[c]"),
     "each entry's species are named after it"),
    (lambda ix, rg, ct, idn: ix["reactions"]["R1"]["catalysts"].append("NOPE[c]"), "reaction catalysts are species"),
    (lambda ix, rg, ct, idn: rg["monomers"].update(G9_MONOMER={"id": "G9_MONOMER[c]"}),
     "every protein of the regulation view has a page"),
    (lambda ix, rg, ct, idn: rg["tus"].append({"id": "TU9[c]"}), "every transcription unit of the regulation view"),
    (lambda ix, rg, ct, idn: rg["complexes"]["CPLX"].append({"monomer": "G9_MONOMER", "n": 1}),
     "complexes are made of proteins the model has"),
    (lambda ix, rg, ct, idn: ct["processes"].update(idle={"inputs": {}, "outputs": {}}), "every process is wired"),
    (lambda ix, rg, ct, idn: idn.update(organism={}), "the model names its organism"),
    (lambda ix, rg, ct, idn: idn["examples"].append(["missing", "reaction:R9"]), "every example on the front page opens"),
])
def test_each_view_check_catches_its_mistake(plant, check):
    parts = copy.deepcopy(_model())
    plant(*parts)
    failed = _failed(_views(*parts))
    assert any(f.startswith(check) for f in failed), (check, failed)
    assert len(failed) == 1, failed                 # the one planted, and nothing else


def test_a_reaction_naming_a_molecule_the_cell_does_not_keep_is_a_notice_not_a_failure():
    index, reg, cat, ident = _model()
    index["reactions"]["R1"]["stoich"]["ACP[c]"] = 1.0                  # no entry at all
    index["reactions"]["R1"]["stoich"]["ELSEWHERE[c]"] = -1.0           # an entry not in the model
    r = _views(index, reg, cat, ident)
    assert r.ok, r.text()
    notes = {c.name: c.examples for c in r.checks if c.notice}
    assert len(notes) == 2 and all(len(v) == 1 for v in notes.values()), notes


# --------------------------------------------------------------------------- #
# a synthetic recording of that model
# --------------------------------------------------------------------------- #

class _Run:
    """What check_recording and check_pages read of a run_view.RunLedger."""
    species_index = property(lambda self: molecule_ids.positions(self.bulk_ids))
    repeated_ids = property(lambda self: molecule_ids.repeated(self.bulk_ids))

    def __init__(self, index, rows, extra_species=(), meta=None, exclude=()):
        self.name = "synthetic"
        self.bulk_ids = sorted(({c["species"] for e in index["entries"].values() for c in e["compartments"]}
                                | set(extra_species)) - set(exclude))
        n = len(self.bulk_ids)
        owners = cf.index_species(index)
        self.initial = np.asarray([float(index["entries"][owners[s]]["compartments"][
            [c["species"] for c in index["entries"][owners[s]]["compartments"]].index(s)]["count"] or 0)
            if s in owners else 0.0 for s in self.bulk_ids])
        idx = np.asarray([self.bulk_ids.index(s) for _, _, s, _ in rows], np.int64)
        order = np.argsort(idx, kind="stable")
        self.tick = np.asarray([t for t, _, _, _ in rows], np.int32)[order]
        self.writer = np.asarray([w for _, w, _, _ in rows], np.int16)[order]
        self.delta = np.asarray([d for _, _, _, d in rows], float)[order]
        self.offsets = np.concatenate([[0], np.cumsum(np.bincount(idx, minlength=n))])
        self.times = np.asarray([60.0, 120.0, 180.0])
        self.writers = [{"path": "translation", "label": "translation"}, {"path": "decay", "label": "decay"}]
        self.meta = dict({"tick_checks": {"n": 3, "bulk_failed": 0, "failures": []}}, **(meta or {}))


ROWS = [(0, 0, "G1_MONOMER[c]", 4.5), (1, 1, "G1_MONOMER[c]", -1.25), (2, 0, "G2_MONOMER[c]", 2.0),
        (1, 0, "atp[c]", -40.0), (2, 1, "CPLX[c]", 1.0)]


def test_a_recording_with_nothing_wrong_passes():
    index, _, cat, _ = _model()
    r = cf.check_recording(index, _Run(index, ROWS), cat)
    assert r.ok, r.text()


@pytest.mark.parametrize("plant, check", [
    (lambda run: run.meta["tick_checks"].update(bulk_failed=1, failures=[{"time": 120, "mismatched_species": 3}]),
     "every recorded step closes"),
    (lambda run: run.bulk_ids.__setitem__(0, "STRAY[c]"), "every recorded species has a page"),
    (lambda run: run.bulk_ids.__setitem__(0, run.bulk_ids[1]), "each molecule is listed once"),
    (lambda run: run.meta.update(non_coding_protein_entries=["G2_MONOMER[c]"]),
     "species the recording says are no single gene's are on no gene's page"),
    (lambda run: run.writers.append({"path": "a_ghost", "label": "a ghost"}), "every process credited"),
    (lambda run: run.initial.__setitem__(1, 999.0), "starting counts are the model's"),
])
def test_each_recording_check_catches_its_mistake(plant, check):
    index, _, cat, _ = _model()
    run = _Run(index, ROWS)
    plant(run)
    failed = _failed(cf.check_recording(index, run, cat))
    assert any(f.startswith(check) for f in failed), (check, failed)


def test_a_species_the_recording_explains_needs_no_page():
    index, _, cat, _ = _model()
    run = _Run(index, ROWS, extra_species=["shared[c]", "shared_MONOMER[c]"],
               meta={"unmatched_gene_keys": {"shared": ["G7", "G8"]}})
    assert cf.check_recording(index, run, cat).ok
    # nor is a page under the recorded name a mistake, when it says why it is no gene's
    index["entries"]["shared_MONOMER"] = dict(index["entries"]["G2_MONOMER"], gene=None, kept_as={"why": "two genes share it", "genes": []},
                                              compartments=[{"tag": "c", "species": "shared_MONOMER[c]", "count": None}])
    assert not any("no gene's page" in f for f in _failed(cf.check_recording(index, run, cat)))


# --------------------------------------------------------------------------- #
# the pages: a synthetic server's answers, right and with each mistake
# --------------------------------------------------------------------------- #

def _ends(run):
    return {s: float(run.initial[i] + run.delta[run.offsets[i]:run.offsets[i + 1]].sum())
            for i, s in enumerate(run.bulk_ids)}


def _server(index, run, mistake=None):
    """A stand-in for the Explorer's API over this model and run, answering as a correct Explorer does --
    or with ``mistake`` planted."""
    ends, recorded = _ends(run), set(run.bulk_ids)

    def get(base, path, timeout=300):
        from urllib.parse import parse_qs, urlparse
        u = urlparse(path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        if u.path == "/api/runs":
            if mistake == "unlisted":
                return 500, {"error": "AttributeError: 'str' object has no attribute 'get'"}
            return 200, {"runs": [{"name": run.name}], "lineages": []}
        if u.path == "/api/entity":
            return (404 if mistake == "page" and q["id"] == "glc" else 200), {}
        if u.path == "/api/run-molecule":
            e = index["entries"][q["id"]]
            species = []
            for c in e["compartments"]:
                sp = c["species"]
                if sp not in recorded or (mistake == "hidden" and sp == "atp[c]"):
                    continue
                i = run.bulk_ids.index(sp)
                end = ends[sp] + (1.0 if mistake == "count" and sp == "G1_MONOMER[c]" else 0.0)
                final = round(end) if mistake == "rounded" else end
                net = final - float(run.initial[i])
                species.append({"species": sp, "initial": float(run.initial[i]), "count": [float(run.initial[i]), end],
                                "final": final, "net": net, "bins": {"series": [{"values": [net]}]}})
            out = {"species": species}
            if not species and mistake != "no_reason":
                out["not_recorded"] = "Not recorded in this run."
            return 200, out
        if u.path == "/api/catalog":
            kind = q["kind"]
            want = {"metabolites": "metabolite", "complexes": "complex", "proteins": "protein"}[kind]
            rows = []
            for eid, e in index["entries"].items():
                if e["kind"] != want or not e["in_model"]:
                    continue
                have = [c["species"] for c in e["compartments"] if c["species"] in recorded]
                row = {"id": eid}
                if have:
                    row.update(start=0.0, end=sum(ends[s] for s in have))
                elif mistake == "fake_zero":
                    row.update(start=0, end=0)
                else:
                    row.update(start=None, end=None)
                rows.append(row)
            cols = [] if mistake == "no_columns" and kind == "proteins" else [{"key": "start"}]
            return 200, {"columns": cols, "rows": rows}
        return 404, {}
    return get


@pytest.mark.parametrize("mistake, check", [
    (None, None),
    ("page", "every molecule page loads"),
    ("unlisted", "the run is in the Explorer's run list"),
    ("hidden", "a page shows run data if and only if the species was recorded"),
    ("count", "the counts a page shows are the ledger's"),
    ("rounded", "the counts a page shows are the ledger's"),
    ("no_reason", "a molecule the run did not record says why"),
    ("fake_zero", "the metabolites list is blank, not 0"),
    ("no_columns", "the proteins list has run columns"),
])
def test_each_page_check_catches_its_mistake(monkeypatch, mistake, check):
    index, _, _, _ = _model()
    run = _Run(index, ROWS, exclude=["glc[c]", "glc[e]"])            # glucose not recorded: blank, with a reason
    monkeypatch.setattr(cf, "_get", _server(index, run, mistake))
    failed = _failed(cf.check_pages("http://stand-in", index, run))
    if check is None:
        assert not failed, failed
    else:
        assert any(f.startswith(check) for f in failed), (check, failed)


# --------------------------------------------------------------------------- #
# each model this machine has
# --------------------------------------------------------------------------- #

def _python_of(repo: Path) -> "Path | None":
    py = repo / ".venv" / "bin" / "python"
    return py if py.exists() else None


MGEN = Path(os.environ["VIVA_MGEN_REPO"]).expanduser() if os.environ.get("VIVA_MGEN_REPO") else None


@pytest.mark.skipif(MGEN is None or _python_of(MGEN) is None, reason="set VIVA_MGEN_REPO to a viva-mgen checkout with its .venv")
def test_viva_mgen_conforms(tmp_path):
    """viva-mgen, end to end: its views, a recording of it (a short one), and every molecule page."""
    from viva_wholecell_explorer.run_view import RunLedger
    src = Path(cf.__file__).resolve().parents[1]
    run_dir = tmp_path / "runs" / "conformance"
    subprocess.run([str(_python_of(MGEN)), "-W", "ignore", "-m", "viva_wholecell_explorer.ledger_mgen",
                    "--cache", str(MGEN / "datasets"), "--out", str(run_dir), "--duration", "1200"],
                   cwd=MGEN, env=dict(os.environ, PYTHONPATH=os.pathsep.join([str(MGEN), str(src)])),
                   check=True, capture_output=True)
    v = cf.model_views(MGEN, MGEN / "datasets", tmp_path / "idx")
    run = RunLedger(run_dir)
    r = cf.check_views(v["name_index"], v["regulation"], v["process_catalog"], v["model_identity"])
    cf.check_recording(v["name_index"], run, v["process_catalog"], r)
    with cf.explorer_server(MGEN, MGEN / "datasets", runs_dir=run_dir.parent, index_dir=tmp_path / "idx") as base:
        cf.check_pages(base, v["name_index"], run, report=r)
    assert r.ok, r.text()


def _v2ecoli():
    from viva_wholecell_explorer import checkout
    try:
        repo = checkout.default()
    except checkout.NoCheckout:
        return None
    cache = Path(os.environ.get("V2ECOLI_CACHE_DIR") or repo / "out" / "cache")
    return (repo, cache) if checkout.family_of(repo) == "v2ecoli" and (cache / "simData.cPickle").exists() else None


@pytest.mark.needs_model
def test_v2ecoli_conforms(tmp_path):
    """v2ecoli's model and a sample of its pages; and a recording, when V2ECOLI_RUN names one."""
    got = _v2ecoli()
    if got is None:
        pytest.skip("no v2ecoli checkout with its model build")
    repo, cache = got
    from viva_wholecell_explorer.run_view import RunLedger
    run_dir = Path(os.environ["V2ECOLI_RUN"]) if os.environ.get("V2ECOLI_RUN") else None
    index_dir = repo / "out" / "browser"
    v = cf.model_views(repo, cache, index_dir)
    run = RunLedger(run_dir) if run_dir else None
    r = cf.check_views(v["name_index"], v["regulation"], v["process_catalog"], v["model_identity"])
    if run is not None:
        cf.check_recording(v["name_index"], run, v["process_catalog"], r)
    with cf.explorer_server(repo, cache, runs_dir=run_dir.parent if run_dir else None, index_dir=index_dir) as base:
        cf.check_pages(base, v["name_index"], run, sample=400, report=r)
    assert r.ok, r.text()


VECOLI = Path(os.environ["VECOLI_REPO"]).expanduser() if os.environ.get("VECOLI_REPO") else None


@pytest.mark.skipif(VECOLI is None or not os.environ.get("VECOLI_CACHE"), reason="set VECOLI_REPO and VECOLI_CACHE")
def test_vecoli_conforms(tmp_path):
    cache = Path(os.environ["VECOLI_CACHE"])
    v = cf.model_views(VECOLI, cache, tmp_path / "idx")
    r = cf.check_views(v["name_index"], v["regulation"], v["process_catalog"], v["model_identity"])
    with cf.explorer_server(VECOLI, cache, index_dir=tmp_path / "idx") as base:
        cf.check_pages(base, v["name_index"], None, sample=400, report=r)
    assert r.ok, r.text()
