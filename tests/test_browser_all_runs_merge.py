"""The Explorer's All runs page lists each workbench run once, across the checkouts it reads.

Worktrees of one repo share committed run records. A checkout whose study has no runs.db gets
its runs from the workbench as "<study>:<name>", while another checkout's record of the same
run names it plainly; the page must treat them as one run and keep the copy whose output is
on this machine (viva_wholecell_explorer.server._studies_view)."""
from __future__ import annotations

from viva_wholecell_explorer import server


def _row(ws, study, run_id, lineages=(), data="not on this machine"):
    return {"workspace": ws, "study": study, "study_title": study, "run_id": run_id, "variant": None,
            "seed": None, "status": "completed", "note": None, "start_gen": None, "generations": 21,
            "lineages": list(lineages), "out": None, "data": data, "investigation": "inv"}


def _view(monkeypatch, reg):
    monkeypatch.setattr(server.lineages_mod, "lineage_meta",
                        lambda p: {"label": "L", "kept": "distilled", "name": "n", "gens": [{"gen": 1}]})
    monkeypatch.setattr(server.wb_runs, "chains", lambda reg: {})
    return server._studies_view(reg)


def test_a_run_under_a_prefixed_and_a_plain_id_is_one_row(monkeypatch):
    here = _row("/main", "cmp", "cmp:arm_s0", lineages=["/main/out/arm_s0"], data="opens")
    other = _row("/other", "cmp", "arm_s0")                      # another checkout's copy: no output there
    for reg in ([here, other], [other, here]):                   # whichever is read first
        (st,) = _view(monkeypatch, reg)
        runs = [r for v in st["variants"] for r in v["runs"]]
        assert [(r["run_id"], r["data"]) for r in runs] == [("cmp:arm_s0", "opens")]
        assert st["n_runs"] == 1 and st["n_readable"] == 1


def test_runs_with_different_names_stay_separate(monkeypatch):
    (st,) = _view(monkeypatch, [_row("/main", "cmp", "cmp:a"), _row("/other", "cmp", "b"),
                                _row("/other", "cmp", "other_study:a")])   # a prefix that is not its study
    assert st["n_runs"] == 3
