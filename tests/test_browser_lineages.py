"""Any multigeneration output, any workbench run: lineages.py and workbench_runs.py."""
from __future__ import annotations

import json
import sqlite3

import pyarrow as pa
import pyarrow.parquet as pq

from viva_wholecell_explorer import lineages, workbench_runs
from viva_wholecell_explorer.recorded import RecordedRun
from viva_wholecell_explorer.run_view import lineage_series


def _workflow(root, exp="sweep", variants=(0, 1), seeds=(0, 1), gens=3):
    """A workflow-style output: several variants and seeds, two cells per generation."""
    for v in variants:
        for s in seeds:
            for g in range(1, gens + 1):
                for agent, n in (("0" * g, 4), ("0" * (g - 1) + "1", 4)):      # followed cell and its sibling
                    part = (root / exp / "history" / f"experiment_id={exp}" / f"variant={v}" /
                            f"lineage_seed={s}" / f"generation={g}" / f"agent_id={agent}")
                    part.mkdir(parents=True, exist_ok=True)
                    pq.write_table(pa.table({
                        "global_time": [float(t) * 60 for t in range(n)],
                        "listeners__mass__dry_mass": [100.0 * (v + 1) + s + t + (1000 if agent.endswith("1") and g > 1 else 0)
                                                      for t in range(n)],
                        "bulk__id": [["A[c]"]] * n, "bulk__count": [[10 * v + s]] * n}), part / "0.pq")
    return root / exp


def test_each_variant_and_seed_is_its_own_lineage(tmp_path):
    folder = _workflow(tmp_path / "out")
    found = lineages.find_lineages(tmp_path / "out")
    labels = sorted(lineages.lineage_meta(d)["label"] for d in found)
    assert labels == [f"sweep · variant {v} · seed {s}" for v in (0, 1) for s in (0, 1)]
    assert len(lineages.container_lineages(folder)) == 4             # a sweep folder lists its lineages
    m = lineages.lineage_meta(next(d for d in found if d.name == "lineage_seed=1" and d.parent.name == "variant=1"))
    assert [g["agent_id"] for g in m["gens"]] == ["0", "00", "000"]   # the followed cell, not the sibling
    assert [g["divided"] for g in m["gens"]] == [True, True, None]    # the last: the output does not say
    assert m["gens"][0]["duration_min"] == 3.0 and m["gens"][0]["final_dry_mass_fg"] == 204.0
    assert m["kept"] == "full history" and m["cache_dir"] is None


def test_variants_and_seeds_never_mix(tmp_path):
    _workflow(tmp_path / "out")
    d = next(x for x in lineages.find_lineages(tmp_path / "out") if x.name == "lineage_seed=0" and x.parent.name == "variant=1")
    r = RecordedRun(d, 2, tmp_path / "derived")
    assert r.name == "recorded:sweep/v1s0:2"
    assert r.bulk_counts("A[c]").tolist() == [10, 10, 10, 10]          # variant 1, seed 0 only
    s = lineage_series(d, "listeners__mass__dry_mass")
    assert [g["gen"] for g in s["generations"]] == [1, 2, 3]
    assert max(v for v in s["values"] if v is not None) < 1000         # the sibling cells are not mixed in


def _study(ws, name, runs, yaml_runs=None):
    sd = ws / "workspace" / "studies" / name
    sd.mkdir(parents=True)
    con = sqlite3.connect(sd / "runs.db")
    con.execute("CREATE TABLE runs_meta (run_id TEXT PRIMARY KEY, spec_id TEXT, params_json TEXT, status TEXT, emitter_path TEXT)")
    for rid, params, emitter in runs:
        con.execute("INSERT INTO runs_meta VALUES (?,?,?,?,?)", (rid, "spec", json.dumps(params), "complete", emitter))
    con.commit()
    con.close()
    if yaml_runs is not None:
        import yaml
        (sd / "study.yaml").write_text(yaml.safe_dump({"title": f"{name} title", "runs": yaml_runs}))


def _runner(ws, name, start, gens):
    d = ws / "out" / name
    (d / "gen_dills").mkdir(parents=True)
    pq.write_table(pa.table({"global_time": [0.0, 60.0] * gens, "generation": [g for g in range(start, start + gens) for _ in (0, 1)],
                             "agent_id": ["0" * g for g in range(start, start + gens) for _ in (0, 1)],
                             "listeners__mass__dry_mass": [300.0, 600.0] * gens}), d / "distilled.pq")
    (d / f"{name}_summary.json").write_text(json.dumps({
        "generations_completed": gens, "run_config": {"experiment_id": name, "seed": 0, "start_gen": start},
        "gens": [{"gen": g, "agent_id": "0" * g, "duration_min": 1.0, "divided": True} for g in range(start, start + gens)]}))
    return d


def test_the_workbench_runs_become_labelled_lineages_and_chains(tmp_path):
    ws = tmp_path / "ws"
    (ws / "workspace.yaml").parent.mkdir(parents=True, exist_ok=True)
    (ws / "workspace.yaml").write_text("name: ws\n")
    a, b = _runner(ws, "seg_a", 1, 2), _runner(ws, "seg_b", 3, 2)
    _workflow(ws / "out", exp="sweep", variants=(0, 1), seeds=(0,), gens=2)
    _study(ws, "s1", [("seg_a", {"out_dir": "out/seg_a", "seed": 0}, None),
                      ("seg_b", {"out_dir": "out/seg_b", "seed": 0, "resume_dill": "out/seg_a/gen_dills/gen2.dill",
                                 "perturbations": {"TU1[c]": 0.002}}, None),
                      ("sweep", {}, "../../../out/sweep"),             # emitter_path, relative to the study folder
                      ("gone", {"out_dir": "out/nothing_here"}, None)],
           yaml_runs=[{"run_id": "seg_a", "variant": "control", "seed": 0, "note": "first part"}])
    runs = {r["run_id"]: r for r in workbench_runs.study_runs(ws)}
    assert runs["seg_a"]["variant"] == "control" and runs["seg_a"]["note"] == "first part"
    assert runs["seg_b"]["variant"] == "TU1[c]=0.002"                  # not named: what it perturbed
    assert len(runs["sweep"]["lineages"]) == 2 and runs["gone"]["lineages"] == []
    ch = workbench_runs.chains(list(runs.values()))
    assert ch[str(b.resolve())] == [str(a.resolve()), str(b.resolve())]
    assert workbench_runs.run_for(a, list(runs.values()))["run_id"] == "seg_a"
    from viva_wholecell_explorer.run_view import chain_series
    s = chain_series([a, b], "listeners__mass__dry_mass")
    assert [g["gen"] for g in s["generations"]] == [1, 2, 3, 4] and len(s["segments"]) == 1


def test_every_run_the_workbench_lists_shows_with_its_data_state(tmp_path, monkeypatch):
    """The workbench's own list (runs.db, the run log, stores) is the source; each
    run says whether its data is here to open -- not just the ones that are."""
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "workspace.yaml").write_text("name: ws\n")
    here = _runner(ws, "here_s0", 1, 2)
    sims = [
        {"run_id": "here_s0", "study_slug": "s1", "status": "completed", "emitter": "parquet",
         "store_path": "out/here_s0", "config": {"seed": 0}},
        {"run_id": "s2:elsewhere", "study_slug": "s2", "status": "completed", "emitter": "parquet",
         "store_path": "out/not_on_this_machine", "config": {"condition": "M9-glucose", "seed": 3}},
        {"run_id": "planned", "study_slug": "s3", "status": "completed", "emitter": "none", "config": {}},
    ]
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda w: sims)
    workbench_runs._REG.clear()
    rows = {r["run_id"]: r for r in workbench_runs.workspace_runs(ws)}
    assert rows["here_s0"]["data"] == "opens" and rows["here_s0"]["lineages"] == [str(here.resolve())]
    assert rows["s2:elsewhere"]["data"] == "not on this machine"
    assert rows["s2:elsewhere"]["variant"] == "M9-glucose" and rows["s2:elsewhere"]["seed"] == 3
    assert rows["planned"]["data"] == "no output recorded"


def test_a_study_run_the_workbench_prefixes_is_listed_once(tmp_path, monkeypatch):
    """A study with no runs.db lists its runs in study.yaml by name; the workbench ids each
    "<study>:<name>". One row per run: the workbench's id, the study's description, the output."""
    ws = tmp_path / "ws"
    for slug, runs in (("s1", "- name: here_s0\n  description: first seed\n- name: gone\n"),
                       ("s2", "- name: other\n")):
        d = ws / "workspace" / "studies" / slug
        d.mkdir(parents=True)
        (d / "study.yaml").write_text(f"name: {slug}\nruns:\n{runs}")
    (ws / "workspace.yaml").write_text("name: ws\n")
    here = _runner(ws, "here_s0", 1, 2)
    sims = [{"run_id": f"s1:{n}", "study_slug": "s1", "status": "completed", "emitter": "none",
             "config": {"n_generations": 2}} for n in ("here_s0", "gone", "other")]
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda w: sims)
    workbench_runs._REG.clear()
    workbench_runs._CACHE.clear()
    rows = {r["run_id"]: r for r in workbench_runs.workspace_runs(ws)}
    # "s1:other" is s1's run; "other" is s2's, a different run with the same name
    assert set(rows) == {"s1:here_s0", "s1:gone", "s1:other", "other"}
    assert rows["s1:here_s0"]["data"] == "opens" and rows["s1:here_s0"]["lineages"] == [str(here.resolve())]
    assert rows["s1:here_s0"]["note"] == "first seed" and rows["s1:here_s0"]["generations"] == 2
    assert rows["s1:gone"]["data"] == "no output recorded" and rows["s1:gone"]["study"] == "s1"
    assert rows["other"]["study"] == "s2"


def test_any_molecule_can_be_followed_across_a_full_history(tmp_path):
    _workflow(tmp_path / "out")
    d = next(x for x in lineages.find_lineages(tmp_path / "out") if x.name == "lineage_seed=1" and x.parent.name == "variant=1")
    s = lineage_series(d, "bulk:A[c]")                                # not a column: read from bulk__count
    assert s["label"] == "A[c]" and s["unit"] == "count"
    assert [g["gen"] for g in s["generations"]] == [1, 2, 3]
    assert {v for v in s["values"] if v is not None} == {11}          # variant 1, seed 1's own count
    missing = lineage_series(d, "bulk:NOT-THERE[c]")
    assert not [v for v in missing["values"] if v is not None]


def test_a_workflow_lineage_knows_its_variants_other_seeds(tmp_path):
    _workflow(tmp_path / "out")
    d = next(x for x in lineages.find_lineages(tmp_path / "out") if x.name == "lineage_seed=0" and x.parent.name == "variant=1")
    s = workbench_runs.seed_set(d, [])
    assert [x["seed"] for x in s["seeds"]] == [0, 1]                  # variant 1 only
    assert all("variant=1" in x["path"] for x in s["seeds"]) and s["seeds"][0]["path"] == str(d.resolve())


def test_workbench_seeds_are_the_same_study_variant_start_and_model(tmp_path):
    ws = tmp_path
    run = lambda rid, seed, **kw: dict({"study": "st", "variant": "high", "start_gen": 5, "cache_dir": "out/cache-a",  # noqa: E731
                                        "run_id": rid, "seed": seed, "perturbations": {},
                                        "lineages": [str(_runner(ws, rid, 5, 2).resolve())]}, **kw)
    runs = [run("a_s0", 0), run("a_s1", 1), run("a_s2", 2),
            run("other_variant_s1", 1, variant="low"),
            run("other_start_s1", 1, start_gen=9),
            run("other_model_s1", 1, cache_dir="out/cache-b")]
    runs[0]["out"] = runs[0]["lineages"][0]
    s = workbench_runs.seed_set(runs[0]["lineages"][0], runs)
    assert s["variant"] == "high" and s["study"] == "st"
    assert [(x["seed"], x["label"]) for x in s["seeds"]] == [(0, "a_s0"), (1, "a_s1"), (2, "a_s2")]


def test_runner_lineages_in_no_study_are_seeds_when_only_the_seed_differs(tmp_path):
    # beside each other, the identical setup (cache, perturbations, start, generations, code) with
    # another seed: one variant's seeds; any other difference, or a setup it does not record, is not
    code = {"commit": "abc", "dirty": False, "diff_sha256": None}
    def run(name, seed, **kw):
        d = _runner(tmp_path, name, 1, 2)
        summ = d / f"{name}_summary.json"
        j = json.loads(summ.read_text())
        j["run_config"] = dict({"experiment_id": name, "seed": seed, "cache_fingerprint": "f1", "perturbations": {},
                                "start_gen": 1, "generations": 2, "max_min": 200.0, "resume_dill": None,
                                "run_identity": {"code": dict(code)}}, **kw)
        summ.write_text(json.dumps(j))
        return d
    a0 = run("a_s0", 0)
    run("a_s1", 1), run("a_s2", 2)
    run("b_s1", 1, cache_fingerprint="f2")                        # another model
    run("c_s1", 1, perturbations={"TU1[c]": 0.002})                # another variant
    run("d_s1", 1, run_identity={"code": dict(code, commit="xyz")})  # other code
    bare = _runner(tmp_path, "e_s1", 1, 2)                          # records no setup
    s = workbench_runs.seed_set(a0, [])
    assert [(x["seed"], x["path"].split("/")[-1]) for x in s["seeds"]] == [(0, "a_s0"), (1, "a_s1"), (2, "a_s2")]
    assert [x["seed"] for x in workbench_runs.seed_set(bare, [])["seeds"]] == [0]
    # a study that lists only one of them: the others still join it
    listed = [{"study": "st", "variant": "v", "run_id": "a_s0", "seed": 0, "start_gen": 1, "perturbations": {}, "lineages": [str(a0.resolve())], "out": str(a0.resolve())}]
    s = workbench_runs.seed_set(a0, listed)
    assert s["study"] == "st" and [x["seed"] for x in s["seeds"]] == [0, 1, 2]


def test_lineage_series_says_which_generations_divided(tmp_path):
    _workflow(tmp_path / "out")
    d = next(x for x in lineages.find_lineages(tmp_path / "out") if x.name == "lineage_seed=0" and x.parent.name == "variant=0")
    assert [g["divided"] for g in lineage_series(d, "listeners__mass__dry_mass")["generations"]] == [True, True, None]


def test_a_distilled_lineage_follows_the_molecules_it_kept_and_says_when_not(tmp_path):
    d = _runner(tmp_path, "dist", 3, 2)
    t = pq.read_table(d / "distilled.pq")
    pq.write_table(t.append_column("kept_count", pa.array([5, 7, 9, 11])), d / "distilled.pq")
    (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"kept_count": "X[c]"}}))
    s = lineage_series(d, "bulk:X[c]")                              # through the run's own column
    assert [g["gen"] for g in s["generations"]] == [3, 4] and s["values"] == [5.0, 7.0, 9.0, 11.0]
    assert s["label"] == "X[c]" and s["unit"] == "count"
    assert lineage_series(d, "bulk:Y[c]").get("not_kept")            # not one it kept
    assert lineage_series(d, "listeners__not_there").get("not_kept")


def test_a_clean_clones_runs_come_from_study_yaml(tmp_path, monkeypatch):
    # runs.db is not committed, so in a clean clone the studies' runs are only in study.yaml
    # (named run_id or name); they are listed, and opened when their output is on this machine
    import yaml
    monkeypatch.setattr(workbench_runs, "_sim_rows", lambda ws: [])      # no workbench package
    ws = tmp_path
    _runner(ws, "here_s0", 1, 2)
    sd = ws / "workspace" / "studies" / "st"
    sd.mkdir(parents=True)
    (sd / "study.yaml").write_text(yaml.safe_dump({"title": "A study", "runs": [
        {"run_id": "here_s0", "variant": "high", "seed": 0, "out_dir": "out/here_s0"},
        {"name": "elsewhere", "description": "ran on a cluster", "parquet": ".pbg/runs/elsewhere/sweep"},
        {"name": "just_a_note", "kind": "simulation"}]}))
    rows = {r["run_id"]: r for r in workbench_runs.workspace_runs(ws)}
    assert set(rows) == {"here_s0", "elsewhere", "just_a_note"}
    assert rows["here_s0"]["data"] == "opens" and rows["here_s0"]["variant"] == "high"
    assert rows["elsewhere"]["data"] == "not on this machine" and rows["elsewhere"]["note"] == "ran on a cluster"
    assert rows["just_a_note"]["data"] == "no output recorded"


def test_a_chain_keeps_a_run_that_numbers_its_generations_again(monkeypatch):
    """chain_series stitches a lineage's runs end to end. A run resumed from a saved state may
    re-record the generation it resumed from (numbering continues: that one is dropped); a run that
    numbers its own generations from 1 again (one study continuing another) is kept whole -- it was
    dropped entirely before, so 'whole lineage' showed only the earlier run."""
    from viva_wholecell_explorer import run_view

    def fake(gens):
        g = [{"gen": n, "start_t": 60.0 * k, "end_t": 60.0 * k + 59, "lineage": "x"} for k, n in enumerate(gens)]
        return {"time": [x["start_t"] for x in g], "values": [1.0] * len(g), "generations": g,
                "divisions": [x["end_t"] for x in g]}
    series = {"a": fake([1, 2, 3]), "renumbered": fake([1, 2]), "continued": fake([3, 4, 5])}
    monkeypatch.setattr(run_view, "lineage_series", lambda d, col, n=240: series[str(d)])
    out = run_view.chain_series(["a", "renumbered"], "listeners__mass__dry_mass")
    assert [g["gen"] for g in out["generations"]] == [1, 2, 3, 1, 2]
    assert [g["segment"] for g in out["generations"]][-2:] == ["renumbered", "renumbered"]
    out = run_view.chain_series(["a", "continued"], "listeners__mass__dry_mass")
    assert [g["gen"] for g in out["generations"]] == [1, 2, 3, 4, 5]          # gen 3 recorded twice: once
