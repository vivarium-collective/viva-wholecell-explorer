"""Listener values replace each tick; they are never running totals (#904).

vEcoli builds every listener field with ``listener_schema``: ``"_updater": "set"``. In v2ecoli a
plain type (``integer``, ``array[...]``) ADDS each tick's update to the stored value. Fields that
were declared so -- by the step writing them, or by the emitter's input schema, which for a field
the cell does not have at the start sets the store's type -- were recorded as running totals:
did_initialize and total_rna_init reached 143,165 (about 58 a tick), n_actual_bound 3.2 million.

Needs a ParCa cache (``V2ECOLI_CACHE_DIR``, default ``out/cache``); skipped without one.
"""
from __future__ import annotations

import glob
import os
from pathlib import Path

import numpy as np
import pytest

CACHE = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))


# what the rna_synth_prob listener step writes without the per-TU bound-TF debug matrix
RNA_SYNTH_FILLED = ["promoter_copy_number", "gene_copy_number", "bound_TF_indexes", "bound_TF_coordinates",
                    "bound_TF_domains", "expected_rna_init_per_cistron", "actual_rna_synth_prob_per_cistron",
                    "target_rna_synth_prob_per_cistron"]


# what a target synthesis probability is made of, recorded by transcript initiation, and the unit
# of the promoter each bound TF is on
BREAKDOWN = ["target_rna_synth_prob", "basal_per_TU", "regulated_per_TU", "normaliser", "bound_TF_TUs"]


def _need_cache():
    if not (CACHE / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {CACHE} (set V2ECOLI_CACHE_DIR)")


@pytest.fixture(scope="module")
def recorded(tmp_path_factory):
    """A short run recorded as any run is (parquet emitter attached), with the breakdown option on
    so its fields can be checked too (off by default)."""
    _need_cache()
    import pyarrow as pa
    import pyarrow.parquet as pq
    from v2ecoli import build_composite
    from viva_wholecell_explorer.ledger import record_run
    out = tmp_path_factory.mktemp("replace") / "run"
    record_run(CACHE, out, duration=40, chunk=20, parquet=True, log=lambda *_: None,
               build=lambda: build_composite(
                   "ecoli_baseline", cache_dir=str(CACHE), seed=0,
                   config_overrides={"ecoli-transcript-initiation.emit_synth_prob_breakdown": True}))
    files = sorted(glob.glob(str(out / "parquet" / "**" / "history" / "**" / "*.pq"), recursive=True))
    cols = ["global_time", "listeners__rnap_data__did_initialize", "listeners__rna_synth_prob__total_rna_init",
            "listeners__rnap_data__rna_init_event", "listeners__rna_synth_prob__n_actual_bound",
            "listeners__atp__atp_requested"] + [f"listeners__rna_synth_prob__{c}" for c in RNA_SYNTH_FILLED + BREAKDOWN]
    have = set().union(*[set(pq.read_schema(f).names) for f in files])
    use = [c for c in cols if c in have]
    t = pa.concat_tables([pq.read_table(f, columns=[c for c in use if c in set(pq.read_schema(f).names)])
                          for f in files], promote_options="permissive").sort_by("global_time")
    got = {c.split("__")[-1]: t[c].to_pylist() for c in use if c != "global_time"}
    got["_dir"] = out                                  # the run's own ledger, for exact cross-checks
    return got


def test_initiations_are_this_ticks_not_a_running_total(recorded):
    """Each tick's count is the RNA polymerases transcript initiation started that tick (the run's
    ledger), not a running total (which reached 143,165)."""
    from viva_wholecell_explorer.run_view import RunLedger
    run = RunLedger(recorded["_dir"])
    w = next(k for k, x in enumerate(run.writers) if x["path"].rsplit("/", 1)[-1] == "ecoli-transcript-initiation")
    n = run.n_unique_ticks
    m = (run.uniq_type == run.unique_types.index("active_RNAP")) & (run.uniq_writer == w) & (run.uniq_tick < n)
    started = np.bincount(run.uniq_tick[m], weights=run.uniq_added[m], minlength=n)
    did = recorded["did_initialize"]
    assert [did[t] for t in range(n)] == started.tolist()
    assert did == recorded["total_rna_init"]
    # and summed over transcription units, each tick's per-unit initiations
    assert did == [sum(x) for x in recorded["rna_init_event"]]


def test_bound_transcription_factors_are_this_ticks(recorded, tmp_path_factory):
    """Per TF, each tick: the TFs tf_binding bound that tick, which it took from the cell (its own
    change to the TF's count in the ledger), not a running total (which reached 3.2 million)."""
    from viva_wholecell_explorer.regulation import load_or_build
    from viva_wholecell_explorer.run_view import RunLedger
    run = RunLedger(recorded["_dir"])
    reg = load_or_build(CACHE, index_dir=tmp_path_factory.mktemp("reg_bound"))
    n = 0
    for j, tf in enumerate(reg["tfs"]):
        taken = run.writer_delta(tf["species"], "ecoli-tf-binding")
        for t, a in enumerate(recorded["n_actual_bound"]):
            if a:
                assert a[j] == (-taken[t] if taken is not None else 0), (t, tf["id"])
                n += 1
    assert n > 0


def test_atp_requests_do_not_build_up(recorded):
    """Each tick's ATP requests are what each partitioned process asked the allocator for that tick
    (the run's ledger), not a running total."""
    from viva_wholecell_explorer.run_view import RunLedger
    if "atp_requested" not in recorded:
        pytest.skip("this run did not record the ATP listener")
    run = RunLedger(recorded["_dir"])
    n = 0
    for t, row in enumerate(recorded["atp_requested"]):
        if not row or t >= len(run.times):
            continue
        steps = run.tick_trace("ATP[c]", t)["steps"]
        req = {run.writers[st["writer"]]["path"].rsplit("/", 1)[-1][: -len("_requester")]: st["requested"]
               for st in steps if st["requested"] is not None}
        assert list(row) == [req.get(p, 0) for p in run.grant_procs], t
        n += 1
    assert n > 0


def test_every_listener_field_a_step_writes_is_declared_to_replace():
    """What a step writes to a listener replaces the last value (vEcoli: "set"); a plain type would
    add. Inputs are not checked: a field the cell has from the start keeps its writer's type (the
    mass listener's fields are read as plain floats everywhere and record correctly); where an
    input declaration did set the type (the emitter's, for fields the cell starts without), the
    recorded values above are the check."""
    _need_cache()
    import tempfile
    from v2ecoli import build_composite
    from viva_wholecell_explorer.ledger import _find_cell, _walk_instances
    comp = build_composite("ecoli_baseline", cache_dir=str(CACHE), seed=0, emitter="parquet",
                           out_dir=tempfile.mkdtemp())
    aid, cell = _find_cell(comp.state)
    adding = []

    def walk(d, path, who):
        for k, v in (d or {}).items():
            if str(k).startswith("_"):
                continue
            t = v.get("_type") if isinstance(v, dict) and "_type" in v else (v if isinstance(v, str) else None)
            if t is not None:
                if not str(t).startswith(("overwrite", "set")) and not str(t).startswith("map[") and str(t) != "tree":
                    adding.append(f"{who}: {'.'.join(path + [k])} ({t})")
            elif isinstance(v, dict):
                walk(v, path + [k], who)
    for path, inst, node in _walk_instances(cell, ("agents", aid)):
        for port in ("outputs",):
            try:
                sch = getattr(inst, port)() if callable(getattr(inst, port, None)) else None
            except Exception:                      # noqa: BLE001
                sch = None
            if isinstance(sch, dict) and isinstance(sch.get("listeners"), dict):
                walk(sch["listeners"], [], f"{path[-1]} {port}")
    assert adding == [], "\n".join(adding)


def test_rna_synthesis_listener_fills_without_the_debug_matrix(recorded, tmp_path_factory):
    """The step waited for n_bound_TF_per_TU, which tf_binding fills only with a heavy debug option
    on (off by default), so all of these were empty in every default run."""
    from viva_wholecell_explorer.regulation import load_or_build
    from viva_wholecell_explorer.run_view import RunLedger
    for c in RNA_SYNTH_FILLED:
        assert c in recorded, f"{c} not recorded"
        later = [x for x in recorded[c][2:] if x is not None]
        assert later and all(len(x) > 0 for x in later), f"{c} is empty"
    run = RunLedger(recorded["_dir"])
    # promoter copies per unit, every tick: every unit has one at least, and together they are the
    # promoters in the cell (the ledger's count), however many forks have copied them
    promoters = run.unique_counts("promoter")
    for t, copies in enumerate(recorded["promoter_copy_number"]):
        if copies:
            assert min(copies) >= 1 and sum(copies) == promoters[t], t
    assert len(recorded["bound_TF_indexes"][-1]) == len(recorded["bound_TF_coordinates"][-1]) > 0
    # bound TFs found on promoters against tf_binding's per-TF totals. The listener reads the
    # promoters later in the tick (step order: tf binding, then chromosome structure, which releases
    # the TFs on promoters a fork passes, then this listener), so per TF and tick the difference is
    # exactly what chromosome structure returned to the cell that tick
    reg = load_or_build(CACHE, index_dir=tmp_path_factory.mktemp("reg_replace"))
    n = 0
    for t, (a, b) in enumerate(zip(recorded["n_actual_bound"], recorded["bound_TF_indexes"])):
        if not a:
            continue
        missing = np.asarray(a) - np.bincount(np.asarray(b or [], int), minlength=len(a))
        for j, tf in enumerate(reg["tfs"]):
            released = run.writer_delta(tf["species"], "ecoli-chromosome-structure")
            assert missing[j] == (released[t] if released is not None else 0), (t, tf["id"])
        n += 1
    assert n > 0


def test_the_target_is_recorded_with_what_it_is_made_of(recorded):
    """target = regulated_per_TU / normaliser exactly (the breakdown is read, never rebuilt), and
    the TF effect is regulated / basal per unit."""
    n = 0
    for tgt, reg, z, base in zip(*(recorded[c][2:] for c in ("target_rna_synth_prob", "regulated_per_TU",
                                                            "normaliser", "basal_per_TU"))):
        if not tgt:
            continue
        tgt, reg, base = (np.asarray(x, float) for x in (tgt, reg, base))
        assert z > 0 and np.allclose(reg / z, tgt, rtol=1e-9, atol=1e-15)
        assert (base >= 0).all() and (reg >= 0).all()
        n += 1
    assert n > 10


def test_each_bound_tf_names_its_unit(recorded):
    """bound_TF_TUs: a bound TF's position is shared by up to 4 units; its unit is recorded."""
    import pickle
    with open(CACHE / "simData.cPickle", "rb") as fh:
        coord = np.asarray(pickle.load(fh).process.transcription.rna_data["replication_coordinate"])
    for tus, c in zip(recorded["bound_TF_TUs"][2:], recorded["bound_TF_coordinates"][2:]):
        assert len(tus) == len(c)
        assert (coord[np.asarray(tus, int)] == np.asarray(c)).all()     # the unit starts there


def test_every_listener_field_a_step_sends_reaches_the_state():
    """A listener field a step returns in its update must end up in the cell's state (and so in
    the recording). 36 did not: a requester declared the whole listeners tree as
    'map[map[overwrite[float]]]' and tf_binding read listeners.rna_synth_prob as 'map[float]';
    merged with other steps' named declarations, the map types rebuilt the tree from an empty map
    and dropped every field declared before them. chromosome_structure wrote 7 rnap_data fields
    it never declared. vEcoli records all of them."""
    _need_cache()
    import collections
    import tempfile
    from v2ecoli import build_composite
    from viva_wholecell_explorer.ledger import _find_cell, _walk_instances
    comp = build_composite("ecoli_baseline", cache_dir=str(CACHE), seed=0, emitter="parquet",
                           out_dir=tempfile.mkdtemp())
    aid, cell = _find_cell(comp.state)
    sent = collections.defaultdict(set)

    def flat(d, path):
        for k, v in (d or {}).items():
            if isinstance(v, dict):
                yield from flat(v, path + [k])
            else:
                yield tuple(path + [k])
    for path, inst, node in _walk_instances(cell, ("agents", aid)):
        orig = inst.update

        def wrapped(*a, _orig=orig, _name=path[-1], **k):
            u = _orig(*a, **k)
            for p in flat((u or {}).get("listeners") or {}, []):
                sent[p].add(_name)
            return u
        inst.update = wrapped
    comp.run(5)
    aid, cell = _find_cell(comp.state)

    def has(p):
        d = cell["listeners"]
        for k in p:
            if not isinstance(d, dict) or k not in d:
                return False
            d = d[k]
        return True
    assert len(sent) > 200
    lost = sorted(".".join(p) + " (" + ", ".join(sorted(sent[p])) + ")" for p in sent if not has(p))
    assert lost == [], "sent but never in the state:\n" + "\n".join(lost)


def test_the_breakdown_is_recorded_only_when_asked_for():
    """basal_per_TU, regulated_per_TU and normaliser (~115 MB a generation) are off by default:
    a default run, an Explorer recording included, records what it did before."""
    _need_cache()
    import tempfile
    from v2ecoli import build_composite
    from viva_wholecell_explorer.ledger import _find_cell
    on_ = {"ecoli-transcript-initiation.emit_synth_prob_breakdown": True}
    for kw, on in (({}, False), ({"config_overrides": on_}, True)):
        comp = build_composite("ecoli_baseline", cache_dir=str(CACHE), seed=0, emitter="parquet",
                               out_dir=tempfile.mkdtemp(), **kw)
        comp.run(2)
        aid, cell = _find_cell(comp.state)
        L = cell["listeners"]["rna_synth_prob"]
        assert all((k in L) == on for k in ("basal_per_TU", "regulated_per_TU", "normaliser")), kw
        assert "bound_TF_TUs" in L                     # small, and what vEcoli records: always on
