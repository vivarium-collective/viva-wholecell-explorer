"""What the Explorer flags as unusual: built only from recorded fields and log lines."""
from viva_wholecell_explorer import anomalies

# the shape of the log from replaying gen 3 of a lineage with a stale cache
STALE_LOG = """replaying my_lineage_s0 generation 3 (from gen2.dill) -> out/browser/runs/x
Traceback (most recent call last):
  File "v2ecoli/steps/division.py", line 464, in next_update
    d1_doc = _build_daughter_doc(d1_data, d1_seed, d1_id)
  File "v2ecoli/core.py", line 314, in load_cache_bundle
    verify_cache_version(cache_dir)
v2ecoli.library.cache_version.StaleCacheError: Cache at 'out/cache_other' is stale or unversioned: inputs_hash mismatch

Rebuild it:
    python scripts/build_cache.py
  t=  3600s  rows=1  wall=300s
"""

OK_META = {"divided": True, "simulated_s": 3000, "requested_duration_s": 12000,
           "closure": {"verified": True}, "batches": {"n": 10, "verified": 10},
           "replay": {"check": {"compared": True, "identical": True}}}


def _codes(flags):
    return [f["code"] for f in flags]


def test_a_clean_run_has_no_flags():
    assert anomalies.run_flags(OK_META, "  t=  60s rows=1 wall=1s\n") == []


def test_a_failed_division_says_why_and_how_long_it_ran():
    meta = dict(OK_META, divided=False, simulated_s=12000)
    f = anomalies.run_flags(meta, STALE_LOG)
    assert _codes(f) == ["no_division"]                       # the division error is not repeated
    assert "did not divide" in f[0]["text"] and "200-min limit" in f[0]["text"]
    assert "StaleCacheError" in f[0]["text"]
    assert anomalies.division_error(STALE_LOG).startswith("v2ecoli.library.cache_version.StaleCacheError")


def test_a_run_that_did_not_divide_is_told_in_facts_only():
    """What the run recorded (how long it ran, against its set length), never a guess at what that means for
    the cell: a run stopped early may simply have been shorter than the cell's cycle."""
    limit = OK_META["requested_duration_s"]
    stopped_at_its_limit = dict(OK_META, divided=False, simulated_s=limit)
    stopped_before_it = dict(OK_META, divided=False, simulated_s=limit / 2)
    for meta in (stopped_at_its_limit, stopped_before_it):
        (f,) = anomalies.run_flags(meta, None)
        assert f["code"] == "no_division"
        assert f"ran {meta['simulated_s'] / 60:.0f} min" in f["text"]
        assert ("limit" in f["text"]) == (meta is stopped_at_its_limit), f["text"]
        assert "size" not in f["text"] and "normal" not in f["text"], f["text"]


def test_other_problems_are_each_flagged():
    meta = dict(OK_META, closure={"verified": False}, batches={"n": 10, "verified": 7},
                non_integral_deltas=3, unparsed_update_items=0,
                replay={"check": {"compared": True, "identical": False, "first_difference_time": 812.0}})
    log = "Traceback (most recent call last):\n  File \"v2ecoli/processes/metabolism.py\"\nValueError: bad flux\n"
    f = anomalies.run_flags(meta, log, {"fresh": False, "cache": "c"})
    assert _codes(f) == ["log_error", "replay_differs", "closure", "batches", "non_integral_deltas", "older_model"]
    assert "t = 812 s" in f[1]["text"]
    assert f[-1]["level"] == "info"                           # an older model is information, not a warning


def test_generations_far_from_the_lineage_are_flagged():
    gens = [{"gen": g, "duration_min": 50.0, "divided": True, "final_dry_mass_fg": 600.0} for g in range(1, 8)]
    gens[3] = {"gen": 4, "duration_min": 200.0, "divided": False, "final_dry_mass_fg": 2000.0}
    gens[5] = dict(gens[5], duration_min=90.0)                 # 1.8x the median
    gens[6] = dict(gens[6], duration_min=55.0, final_dry_mass_fg=640.0)   # seed noise: not flagged
    f = anomalies.generation_flags(gens, 200.0)
    assert _codes(f[4]) == ["no_division"] and "200-min limit" in f[4][0]["text"]
    assert _codes(f[6]) == ["long"]
    assert f[7] == [] and f[1] == []


def test_rebuilt_flag_names_both_builds_and_how_to_see_everything():
    meta = {"cache_dir": "/nowhere/out/cache", "sim_data_sha256": "511c0686" + "0" * 56, "seed": 2}
    f = anomalies.rebuilt_flag(meta, "8cef1c68" + "0" * 56, "my_run")
    assert f["level"] == "warn" and f["code"] == "rebuilt"
    assert "511c0686" in f["text"] and "8cef1c68" in f["text"]
    assert "--cache /nowhere/out/cache --seed 2 --out out/browser/runs/my_run_rerecorded" in f["text"]
    # a replayed generation is replayed again, not recorded from scratch
    rp = anomalies.rebuilt_flag(dict(meta, replay={"generation": 3, "experiment_id": "lin"}), "8cef1c68" + "0" * 56, "lin_g3")
    assert "Replay generation 3 of lin again" in rp["text"] and "ledger" not in rp["text"]


def test_a_failed_ledger_check_says_where_it_first_failed():
    """"Not verified" alone gave nothing to go on; the recorder stores, per checkpoint, how many
    molecules missed and the first of them. The flag names the first failing checkpoint."""
    from viva_wholecell_explorer import anomalies
    meta = {"divided": True,
            "closure": {"verified": False, "checkpoints": [
                {"time": 60.0, "mismatched_species": 0, "examples": []},
                {"time": 120.0, "mismatched_species": 3, "examples": ["PD03831[c]", "ATP[c]", "WATER[c]"]},
                {"time": 180.0, "mismatched_species": 9, "examples": ["X[c]"] * 9}]},
            "unique_closure": {"verified": False, "checkpoints": [
                {"time": 60.0, "mismatched_types": 1, "examples": {"active_ribosome": {"expected": 10, "actual": 12}}}]}}
    f = {x["code"]: x["text"] for x in anomalies.run_flags(meta)}
    assert "First at t = 120 s: 3 molecules (PD03831[c], ATP[c], WATER[c]); 2 of 3 checkpoints." in f["closure"]
    assert "First at t = 60 s: 1 kind (active_ribosome 12 vs 10 expected)" in f["unique_closure"]
    # a run recorded before checkpoints were stored: the plain sentence, nothing invented
    old = {"divided": True, "closure": {"verified": False}}
    assert {x["code"]: x["text"] for x in anomalies.run_flags(old)}["closure"].endswith("may not add up.")


# ------------------------------------------------------------------ a medium no condition was fitted for

_CONDS = {"basal": {"nutrients": "minimal"}, "with_aa": {"nutrients": "minimal_plus_amino_acids"},
          "acetate": {"nutrients": "minimal_acetate"}}


def test_a_run_on_a_fitted_medium_is_not_flagged():
    assert anomalies.medium_flag(["minimal"], _CONDS, "cache") is None
    assert anomalies.medium_flag(["minimal", "minimal_acetate"], _CONDS, "cache") is None   # a shift between two


def test_a_run_on_a_medium_no_condition_was_fitted_for_is_flagged():
    f = anomalies.medium_flag(["minimal", "my_custom_medium"], _CONDS, "cache_x")
    assert f["level"] == "warn" and f["code"] == "unfitted_medium"
    assert "(cache_x)" in f["text"] and "its medium, my_custom_medium," in f["text"]
    assert "minimal, minimal_acetate, minimal_plus_amino_acids" in f["text"]     # what the model does fit
    assert "minimal," not in f["text"].split("fitted for its")[1].split("so")[0]  # only the unfitted one named


def test_nothing_recorded_is_not_flagged():
    """A run that recorded no medium, or a model that lists no conditions, says nothing: not a guess."""
    assert anomalies.medium_flag([], _CONDS, "cache") is None
    assert anomalies.medium_flag(None, _CONDS, "cache") is None
    assert anomalies.medium_flag(["my_custom_medium"], {}, "cache") is None


def test_a_replay_with_the_runs_own_code_names_the_likely_reason():
    """An exact replay (the run's own commit) that differs rules out the code: the flag says the usual
    reason is random draws the seed doesn't fix, not "the code it was replayed with"."""
    from viva_wholecell_explorer.anomalies import run_flags
    check = {"compared": True, "identical": False, "first_difference_time": 0.0,
             "differences": [{"column": "listeners__mass__dry_mass", "first_time": 0.0, "max_rel": 0.06}]}
    own = {"replay": {"check": check, "source_commit": "425a3bad867d", "code": {"commit": "425a3bad867d"}}}
    other = {"replay": {"check": check, "source_commit": "425a3bad867d", "code": {"commit": "57a5cffc9aaa", "branch": "main"}}}
    text = lambda meta: next(f["text"] if "text" in f else f.get("detail", "") for f in run_flags(meta) if f["code"] == "replay_differs")  # noqa: E731
    assert "run's own code" in text(own) and "seed doesn't fix" in text(own)
    assert "not what the original run did" in text(other) and "main @ 57a5cffc9" in text(other)
