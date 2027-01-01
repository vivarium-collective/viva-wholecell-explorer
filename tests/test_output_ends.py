"""A run whose output stops before its recorded end is said to, and is not averaged in as a whole one; an intact one
is never called cut. Three kinds of record, each made up here with and without its last steps. Needs no model."""
from __future__ import annotations

import json

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from viva_wholecell_explorer import anomalies, ask, comparisons, lineages, recorded, run_view, samples

from test_run_numbers import _run

MASS = lineages.DRY_MASS
#: generation -> its cell's dry mass at each step (a step a minute); each begins with half of what the last one ended with
GROWTH = {1: [300.0, 420.0, 500.0, 640.0], 2: [320.0, 410.0, 590.0, 700.0], 3: [350.0, 480.0, 610.0, 720.0]}
CUT = 2


def _write(d, rows, gen, agent, per_file=2):
    """A cell's history files, each named by the steps written so far, as the emitter names them."""
    to = d / f"history/experiment_id=e/variant=0/lineage_seed=0/generation={gen}/agent_id={agent}"
    to.mkdir(parents=True)
    for k in range(0, len(rows), per_file):
        part = rows[k:k + per_file]
        pq.write_table(pa.table({"global_time": [60.0 * (k + i) for i in range(len(part))], **{
            c: [r[c] for r in part] for c in part[0]}}), to / f"{k + len(part)}.pq")


def _lineage(tmp_path, kind, cut=None, mass=True, sisters=True):
    """``kind``: "summary" (a runner's, with history), "distilled" (a runner's, one table) or "workflow" (no summary).
    ``cut``: the generation that lost the second half of its output."""
    d = tmp_path / f"{kind}_{cut}_{mass}_{sisters}"
    d.mkdir()
    kept = {g: [{MASS: v} if mass else {"x": v} for v in (m[:2] if g == cut else m)] for g, m in GROWTH.items()}
    if kind == "distilled":
        rows = [(60.0 * i, g, "0" * g, r) for g, rs in kept.items() for i, r in enumerate(rs)]
        t, g, a, r = zip(*rows)
        pq.write_table(pa.table({"global_time": t, "generation": g, "agent_id": a, **{c: [x[c] for x in r] for c in r[0]}}),
                       d / "distilled.pq")
    else:
        for g, rs in kept.items():
            _write(d, rs, g, "0" * g)
            if sisters and g > 1:
                _write(d, rs[:1], g, "0" * (g - 1) + "1")
    if kind == "workflow":
        return d / "history/experiment_id=e/variant=0/lineage_seed=0"
    (d / "e_summary.json").write_text(json.dumps({"run_config": {"experiment_id": "e", "seed": 0}, "gens": [
        {"gen": g, "agent_id": "0" * g, "divided": True, "duration_min": float(len(m)), "final_dry_mass_fg": m[-1]}
        for g, m in GROWTH.items()]}))
    return d


def _states(lin):
    return {g["gen"]: (g.get("ends") or {}).get("state") for g in lineages.lineage_meta(lin)["gens"]}


@pytest.mark.parametrize("kind", ["summary", "distilled", "workflow"])
def test_only_the_generation_that_lost_its_end_is_called_cut(tmp_path, kind):
    # without a summary, nothing says the last generation divided, so nothing is said of its end
    whole = {g: "complete" for g in GROWTH} | ({max(GROWTH): None} if kind == "workflow" else {})
    assert _states(_lineage(tmp_path, kind)) == whole
    assert _states(_lineage(tmp_path, kind, cut=CUT)) == whole | {CUT: "cut"}


@pytest.mark.parametrize("kind, lacks", [("summary", {"mass": False}), ("distilled", {"mass": False}),
                                         ("workflow", {"mass": False}), ("workflow", {"sisters": False})])
def test_where_there_is_nothing_to_compare_it_says_so_and_still_counts_the_generation(tmp_path, kind, lacks):
    lin = _lineage(tmp_path, kind, cut=CUT, **lacks)
    assert _states(lin)[CUT] == "unchecked"
    s = samples.settings(None)
    assert CUT not in samples.incomplete_gens(lin, s) and CUT in samples.unchecked_gens(lin, s)


def test_a_daughter_first_recorded_one_step_after_birth_does_not_make_her_mother_cut():
    from viva_wholecell_explorer import endings
    grown = [320.0 * (1 + endings.SHARED / 2)] * 2
    assert endings.judge(0.0, 640.0, None, grown)["state"] == "complete"


@pytest.mark.parametrize("kind", ["summary", "distilled", "workflow"])
def test_a_cut_generation_is_left_out_of_complete_only(tmp_path, kind):
    lin = _lineage(tmp_path, kind, cut=CUT)
    key = f"col:{MASS}"
    done = [g for g, s in _states(lin).items() if s == "complete"]
    got = samples.lineage_properties(lin, samples.settings(None), [key])
    if kind != "distilled":                       # history files without every molecule: read from "full history" only
        assert CUT in samples.incomplete_gens(lin, samples.settings(None))
    else:
        assert got[key] == pytest.approx(np.mean([np.mean(GROWTH[g]) for g in done]))
        every = samples.lineage_properties(lin, samples.settings({"incomplete": True}), [key])
        assert every[key] == pytest.approx(np.mean([np.mean(m[:2] if g == CUT else m) for g, m in GROWTH.items()]))


def test_the_generation_and_its_lineage_say_where_the_output_ends(tmp_path):
    lin = _lineage(tmp_path, "summary", cut=CUT)
    run = recorded.RecordedRun(lin, CUT, tmp_path / "derived")
    (flag,) = [f for f in run.gen_flags if f["code"] == "output_cut"]
    ended = 60.0 * (len(GROWTH[CUT][:2]) - 1)
    assert run.summary()["ends"]["end_s"] == ended and run.meta["divided"] is True     # both recorded, both kept
    assert f"ends at {int(ended // 60)} min" in flag["text"] and flag["level"] == "warn"
    assert recorded.RecordedRun(lin, CUT + 1, tmp_path / "derived").gen_flags == []
    gens = {g["gen"]: g["cut"] for g in run_view.lineage_series(lin, MASS)["generations"]}
    assert gens == {g: g == CUT for g in GROWTH}


# ---- an Explorer recording: its ledger against its output -------------------------------------------------------

def _recording(tmp_path, keep, divided=True, start=0.0):
    """The small recording of six steps (test_run_numbers), with an output of its first ``keep`` steps, and the two
    daughters' first step, which must not be taken for its own."""
    out = tmp_path / f"out{keep}"
    times = [start + t for t in range(1, 7)]
    for gen, agent, ts in ((1, "0", times[:keep]), (2, "00", times[:1]), (2, "01", times[:1])):
        to = out / f"history/experiment_id=e/variant=0/lineage_seed=0/generation={gen}/agent_id={agent}"
        to.mkdir(parents=True)
        if ts:
            pq.write_table(pa.table({"global_time": ts}), to / f"{len(ts)}.pq")
    return _run(tmp_path, {"parquet_dir": str(out), "parquet_agent_id": "0", "generation": 1, "divided": divided,
                           "start_time_s": start}, name=f"rec{keep}", times=np.array(times))


@pytest.mark.parametrize("start", [0.0, 3600.0])
def test_a_recording_is_cut_when_its_output_stops_before_its_ledger(tmp_path, start):
    whole, cut = _recording(tmp_path, 6, start=start), _recording(tmp_path, 4, start=start)
    assert whole.ends["state"] == "complete" and anomalies.ends_flag(whole.ends) is None
    assert cut.ends["state"] == "cut" and cut.ends["end_s"] == 4.0
    assert "ends at 4 s, before the recorded division" in anomalies.ends_flag(cut.ends)["text"]
    assert "before the recorded end of the run" in anomalies.ends_flag(cut.ends, divided=False)["text"]


def test_a_recording_with_no_output_of_its_own_is_not_called_cut(tmp_path):
    assert _recording(tmp_path, 0).ends is None


def test_a_cut_recording_is_left_out_of_a_comparison_by_name_and_counted_when_asked_for(tmp_path):
    cut = _recording(tmp_path, 4)
    key = samples.GEN_TIME
    for read in (lambda s: samples.run_properties(cut, s, [key]), lambda s: samples.run_values(cut, s),
                 lambda s: samples.run_trajectories(cut, s)):
        with pytest.raises(samples.NotRecorded, match="output ends at 4 s"):
            read(samples.settings(None))
    assert samples.run_properties(cut, samples.settings({"incomplete": True}), [key])[key] == pytest.approx(3 / 60)

    def read(x):
        if x["run"] == "cut":
            samples._whole_run(cut, samples.settings(None))
        return {"A[c]": 5.0 + len(x["run"])}
    res = comparisons.compute({"name": "c", "groups": [{"name": "a", "samples": [{"run": "one"}, {"run": "cut"}]},
                                                       {"name": "b", "samples": [{"run": "three"}]}],
                               "design": {"preset": "reference", "reference": "a"}}, read)
    bad = [s for g in res["groups"] for s in g["samples"] if not s["ok"]]
    assert [s["label"] for s in bad] == ["cut"] and "output ends" in bad[0]["problem"]


def test_chat_is_told_that_the_output_ends_early(tmp_path):
    got = ask.summarize(_recording(tmp_path, 4), ask.Refs(None), None, "bulk:A[c]")
    assert [f["code"] for f in got["generation_flags"]] == ["output_cut"]
    assert "generation_flags" not in ask.summarize(_recording(tmp_path, 6), ask.Refs(None), None, "bulk:A[c]")


@pytest.mark.parametrize("kind", ["summary", "distilled"])
def test_a_generations_length_is_its_recorded_steps_where_they_reach_its_division(tmp_path, kind):
    """The runner's count of a generation's length (here one step too long) is kept only where the steps do not
    reach the division, or nothing shows that they do; and then it is said to be the summary's."""
    def lengths(lin):
        return {g["gen"]: (g["duration_min"], g["length_from"]) for g in lineages.lineage_meta(lin)["gens"]}
    lin = _lineage(tmp_path, kind)
    steps = {g: (g_end["ends"]["end_s"] / 60, "steps") for g, g_end in
             ((x["gen"], x) for x in lineages.lineage_meta(lin)["gens"])}
    told = {g: (float(len(m)), "summary") for g, m in GROWTH.items()}
    assert lengths(lin) == steps and all(steps[g][0] < told[g][0] for g in GROWTH)
    assert lengths(_lineage(tmp_path, kind, cut=CUT)) == steps | {CUT: told[CUT]}
    unsure = _lineage(tmp_path, kind, mass=False)
    assert lengths(unsure) == told
    every = samples.settings(None)
    assert samples.told_lengths(lin, every) == [] and samples.told_lengths(unsure, every) == list(GROWTH)
    got = samples.lineage_properties(lin, every, [samples.GEN_TIME])[samples.GEN_TIME]
    assert got == pytest.approx(np.mean([v for v, _ in steps.values()]))
