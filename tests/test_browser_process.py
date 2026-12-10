"""Process pages: catalog from the code, activity from a recorded run.

Needs a ParCa cache (``V2ECOLI_CACHE_DIR``, default ``out/cache``); skipped
otherwise.
"""
import os
from pathlib import Path

import pytest

CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))
EVOLVER = "agents/0/ecoli-polypeptide-elongation_evolver"


def _need_cache():
    if not (CACHE / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {CACHE} (set V2ECOLI_CACHE_DIR)")


@pytest.fixture(scope="module")
def catalog(tmp_path_factory):
    _need_cache()
    from viva_wholecell_explorer.process_catalog import load_or_build
    return load_or_build(CACHE, index_dir=tmp_path_factory.mktemp("cat"))


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    _need_cache()
    from viva_wholecell_explorer.ledger import record_run
    from viva_wholecell_explorer.run_view import RunLedger
    out = tmp_path_factory.mktemp("proc") / "run"
    record_run(CACHE, out, duration=30, chunk=15, parquet=False, log=lambda *_: None)
    return RunLedger(out)


def test_partitioned_process_resolves_to_its_real_class(catalog):
    """Each half of a partitioned process names the process class it wraps (not the Requester /
    Evolver wrapper), and its source link is that class's own file and line."""
    import importlib
    import inspect
    halves = [p for p in catalog["processes"].values() if p["kind"] in ("evolver", "requester")]
    assert halves
    for p in halves:
        assert p["partitioned_as"] == p["kind"]
        mod, _, cls_name = p["process_class"].rpartition(".")
        cls = getattr(importlib.import_module(mod), cls_name)
        assert cls_name not in ("Evolver", "Requester"), p["name"]
        assert inspect.getsourcefile(cls).endswith(p["source"]["file"]), (p["name"], p["source"])
        assert inspect.getsourcelines(cls)[1] == p["source"]["line"], (p["name"], p["source"])
    assert catalog["processes"][EVOLVER]["contract"]["summary"] and catalog["processes"][EVOLVER]["contract"]["math"]


def test_both_halves_of_a_partitioned_process_name_what_it_records(catalog):
    """The requester writes listeners too (the process's request() fills growth_limits), and
    declares the process's own listener schema: both halves list the same listeners and fields,
    each field one the model declares."""
    procs = catalog["processes"]
    declared = {f["column"] for f in catalog["listener_fields"]}
    pairs = [(q, q[: -len("_evolver")] + "_requester") for q, p in procs.items() if p["kind"] == "evolver"]
    assert pairs
    for evo, rq in pairs:
        req, ev = procs[rq], procs[evo]
        assert req["writes_listeners"] == ev["writes_listeners"], evo
        assert req["writes_fields"] == ev["writes_fields"], evo
        assert set(req["writes_fields"]) == set(req["writes_listeners"]), evo
        for cols in req["writes_fields"].values():
            assert cols and set(cols) <= declared, evo


def test_the_catalog_is_rebuilt_when_the_model_code_changes(tmp_path, monkeypatch):
    """What a step declares it writes comes from the model's code, so a kept catalog is keyed on
    it: changed model code is a new catalog, not the old one read back."""
    _need_cache()
    from viva_wholecell_explorer import builders, checkout
    repo = checkout.default()
    first = builders.view_path("process_catalog", CACHE, repo, tmp_path)
    assert builders.view_path("process_catalog", CACHE, repo, tmp_path) == first      # same code: same file
    monkeypatch.setattr(builders, "model_code_hash", lambda r: "changed" * 4)
    assert builders.view_path("process_catalog", CACHE, repo, tmp_path) != first


def test_catalog_build_writes_no_emitter_output(tmp_path, monkeypatch):
    """Building the catalog constructs a composite; with the null emitter it
    must not leave parquet output in the model's checkout."""
    _need_cache()
    from viva_wholecell_explorer.process_catalog import load_or_build
    runs = Path(".pbg/parquet-runs")
    before = {p for p in runs.rglob("*")} if runs.exists() else set()
    load_or_build(CACHE, index_dir=tmp_path)
    after = {p for p in runs.rglob("*")} if runs.exists() else set()
    assert after == before


def test_process_search(catalog):
    from viva_wholecell_explorer.process_catalog import search
    labels = [p["label"] for p in search(catalog, "polypeptide elongation")]
    assert labels and labels[0] == "polypeptide elongation"
    assert not search(catalog, "unique update")       # plumbing is not offered


def test_shared_stores_match_parent_and_child_stores(catalog):
    from viva_wholecell_explorer.server import _shared_stores
    ch = {r["store"]: r for r in _shared_stores(catalog, EVOLVER)["channels"]}
    # the allocator is wired to "allocate"; the evolver to "allocate/<process>"
    alloc = ch["allocate/ecoli-polypeptide-elongation"]
    assert any(w.startswith("allocator") for w in alloc["other_writers"])
    # the lists are symmetric: a process named as another reader or writer of a store lists this
    # one in turn on its own page (whichever processes those are is the model's wiring)
    from viva_wholecell_explorer.server import _overlap
    procs = catalog["processes"]
    me = procs[EVOLVER]
    by_label = {}
    for q, p in procs.items():
        by_label.setdefault(p["label"], []).append(q)
    checked = 0
    for row in ch.values():
        for lab in row["other_readers"] + row["other_writers"]:
            for q in by_label[lab]:
                v = _shared_stores(catalog, q)
                theirs = [r for r in v["channels"] + v["common"] if _overlap(r["store"], row["store"])]
                if not theirs:
                    continue          # wired to a parent / child of the store, listed under that
                assert any(me["label"] in r["other_readers"] + r["other_writers"] for r in theirs), (lab, row["store"])
                checked += 1
    assert checked


def test_process_activity_adds_up_to_its_ledger_rows(run):
    v = run.process(EVOLVER)
    w = v["writer"]
    m = (run.writer == w) & (run.tick < len(run.times))
    d = run.delta[m]
    assert v["made_total"] == int(d[d > 0].sum()) and v["used_total"] == int(-d[d < 0].sum())
    binned = sum(v["bins"]["series"][0]["values"]) + sum(v["bins"]["series"][1]["values"])
    assert binned == int(d.sum())
    # unique records it created / removed are its rows in each type's own ledger (whichever they are)
    for utype, (created, removed) in v["unique"].items():
        row = next(x for x in run.unique(utype)["writers"] if x["writer"] == w)
        assert (created, removed) == (row["made"], row["used"]), utype


def test_partition_totals_are_the_per_species_partitions(run):
    """A partitioned process's totals (requested, granted, used) are the sum of its rows in each
    species' own partition table, for every partitioned process; its "short" rows are the
    molecules granted less than requested. (Whether the allocator grants less than asked is the
    model's business.)"""
    import numpy as np
    requested = np.flatnonzero(np.diff(run.req_offsets))
    for base in run.grant_procs:
        pt = run.process(f"agents/0/{base}_evolver")["partition"]
        tot = {"requested": 0, "granted": 0, "used": 0}
        for i in requested:
            for row in run.partition(run.bulk_ids[i]):
                if row["evolver"] is not None and run.writers[row["evolver"]]["path"].endswith(f"/{base}_evolver"):
                    for k in tot:
                        tot[k] += row[k]
        assert {k: pt[k] for k in tot} == tot, base
        for x in pt["short"]:
            assert x["granted"] < x["requested"]


def test_process_map_flows_never_exceed_what_is_used(run):
    """Proportional attribution through a pool can never give a consumer more
    than it used, and the energy loop shows up."""
    m = run.process_map(only={"ATP"})
    label = {n["writer"]: n["label"] for n in m["nodes"]}
    into = {}
    for l in m["links"]:
        into[l["to"]] = into.get(l["to"], 0.0) + l["per_tick"]
    v = run.species("ATP[c]")
    for w, got in into.items():
        used = next(x["used"] for x in v["writers"] if x["writer"] == w)
        assert got <= used / m["n_ticks"] + 1e-6, (label[w], got, used)
    # every link runs from a process that made ATP to one that used it
    made = {x["writer"]: x["made"] for x in v["writers"]}
    assert m["links"]
    for l in m["links"]:
        assert made.get(l["from"], 0) > 0 and used_of(v, l["to"]) > 0, (label[l["from"]], label[l["to"]])


def used_of(v, w):
    return next((x["used"] for x in v["writers"] if x["writer"] == w), 0)


def test_process_map_includes_unique_record_links(run):
    """Unique records (ribosomes, polymerases ...) passed from the process that creates them to the
    one that removes them are links too: each such entry joins a creator of that type to a remover."""
    m = run.process_map(exclude={"WATER", "PROTON"})
    entries = [(l, u) for l in m["links"] for u in l["unique"]]
    assert entries
    for l, u in entries:
        rows = {x["writer"]: x for x in run.unique(u["type"])["writers"]}
        assert rows[l["from"]]["made"] > 0 and rows[l["to"]]["used"] > 0, u["type"]


def test_runs_get_the_model_of_their_own_cache(tmp_path):
    """The server answers a request about a run from the model of the cache
    that run was recorded with; the same cache (however spelled) is one model."""
    _need_cache()
    from viva_wholecell_explorer.server import Model, Models
    default = Model(CACHE, index_dir=tmp_path)
    models = Models(default)
    assert models.for_cache(str(CACHE)) is default
    assert models.for_cache(CACHE.resolve()) is default
    other = models.for_cache(tmp_path / "another_cache")
    assert other is not default and other.cache == (tmp_path / "another_cache").resolve()
    assert models.for_cache(tmp_path / "another_cache") is other


def test_generation_files_match_exactly():
    from viva_wholecell_explorer.run_view import _generation_files
    fs = ["x/generation=1/agent_id=1/a.pq", "x/generation=14/agent_id=00000000000000/b.pq",
          "x/generation=2/agent_id=10/c.pq"]
    assert _generation_files(fs, {"generation": 1, "parquet_agent_id": "1"}) == [fs[0]]
    assert _generation_files(fs, {"generation": 14, "parquet_agent_id": "0" * 14}) == [fs[1]]


def test_stale_cache_leaves_out_processes_not_the_explorer(tmp_path, monkeypatch):
    """A cache the current code rejects cannot give a process catalog. The
    Explorer must say why (and how to fix it) and keep the rest working: the
    stand-in catalog has no processes and no flags, and everything that only
    borrows from the catalog -- parameter counts, settings -- still runs."""
    from viva_wholecell_explorer import catalog as catalog_mod
    from viva_wholecell_explorer.server import Model

    from viva_wholecell_explorer import builders, checkout
    log = ("Traceback (most recent call last):\n  File \"x.py\", line 1, in <module>\n"
           "v2ecoli.library.cache_version.StaleCacheError: Cache at 'x' is stale or unversioned: "
           "schema_version mismatch\n\nRebuild it:\n    python scripts/build_cache.py\n")
    monkeypatch.setattr(builders, "get", lambda *a, **k: builders._failure(log))
    monkeypatch.setattr(Model, "code", lambda self: {"checkout": str(checkout.default()),
                                                      "name": "m", "other": False})
    m = Model(tmp_path, index_dir=tmp_path)
    cat = m.catalog()
    assert cat["processes"] == {} and cat["flags"] == {}
    u = cat["unavailable"]
    assert u["kind"] == "stale_cache"
    assert u["fix"].endswith("python scripts/build_cache.py")     # with the model checkout's Python
    assert u["message"] == "StaleCacheError: Cache at 'x' is stale or unversioned: schema_version mismatch"
    assert m.catalog() is cat                                  # built once, not retried per request
    reg = {"sources": {}, "tus": [], "monomers": {}}
    counts = catalog_mod.param_counts(reg, cat)
    assert counts["settings"] == 0


def test_process_map_shows_every_called_process_in_running_order(run):
    """The map is about the order a tick runs in: every process the run called is a node, in that
    order, whether or not one of its links is among the largest; "linked" says which have a link."""
    m = run.process_map(exclude={"WATER", "PROTON"})
    steps = [s["writer"] for s in run.order()["steps"]]
    nodes = [n["writer"] for n in m["nodes"]]
    assert set(steps) <= set(nodes)
    pos = [n["position"] for n in m["nodes"] if n["position"] is not None]
    assert pos == sorted(pos)
    ends = {l["from"] for l in m["links"]} | {l["to"] for l in m["links"]}
    assert {n["writer"] for n in m["nodes"] if n["linked"]} == ends
    assert any(not n["linked"] for n in m["nodes"])      # a short run has steps that pass nothing on


def test_the_map_marks_which_processes_changed_molecules(run):
    """"changes" marks exactly the processes that changed a molecule count or a unique record over the
    whole run (whatever molecules are hidden): the ones the map draws; listeners and bookkeeping are not."""
    m = run.process_map(exclude={"WATER", "PROTON"})
    made, used = run.process_map.__globals__["_flow_matrices"](run)
    want = {int(w) for w in range(len(run.writers)) if made[w].any() or used[w].any()}
    want |= {int(w) for w, types in run.writer_unique().items() if any(a or r for a, r in types.values())}
    got = {n["writer"] for n in m["nodes"] if n["changes"]}
    assert got == want & {n["writer"] for n in m["nodes"]}
    assert {n["writer"] for n in m["nodes"] if n["linked"]} <= got
    assert any(not n["changes"] for n in m["nodes"])     # listeners are called and change nothing


def test_following_one_molecule_marks_the_processes_that_changed_it(run):
    """Following one molecule, "touches" marks exactly the processes that made or used it."""
    m = run.process_map(only={"ATP"})
    v = run.species("ATP[c]")
    changed = {x["writer"] for x in v["writers"] if x["made"] or x["used"]}
    assert {n["writer"] for n in m["nodes"] if n["touches"]} == changed
