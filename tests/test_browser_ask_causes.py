"""What caused a change, as the chat may say it: only what a replay's record shows (changed_by: which
processes made and used a molecule over a window) or what the model's regulation says (regulated_by).
Synthetic record and model throughout; every expected value is computed from them here."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from viva_wholecell_explorer import ask, regulation

SPECIES = "SPECIES-A[c]"                       # made up
INITIAL = 10
TIMES = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
WRITERS = [{"label": "made-up process X", "path": "agents/0/proc_x"},
           {"label": "made-up process Y", "path": "agents/0/proc_y"}]
# (tick index, writer, delta): X makes and uses, Y only uses; not monotone
ROWS = [(0, 0, 5), (1, 1, -2), (1, 0, 3), (2, 1, -4), (3, 0, 6), (3, 1, -1), (4, 0, -3), (5, 1, -2), (5, 0, 4)]


def _replay():
    tick, writer, delta = (np.array(c) for c in zip(*ROWS))
    return SimpleNamespace(name="replay-x", meta={"generation": 1}, dir="/nowhere", species_index={SPECIES: 0},
                           offsets=np.array([0, len(ROWS)]), tick=tick, writer=writer, delta=delta,
                           times=TIMES, writers=WRITERS, initial=np.array([INITIAL]))


def expected(k0=0, k1=len(TIMES) - 1):
    """Per process made / used / net over ticks k0..k1, and the count before and after."""
    per = {}
    for t, w, d in ROWS:
        if k0 <= t <= k1:
            p = per.setdefault(WRITERS[w]["label"], [0, 0])
            p[0 if d > 0 else 1] += abs(d)
    before = INITIAL + sum(d for t, _, d in ROWS if t < k0)
    after = INITIAL + sum(d for t, _, d in ROWS if t <= k1)
    return per, before, after


def test_changed_by_totals_each_process_and_the_nets_add_up():
    s = ask.changed_by(_replay(), ask.Refs(None), f"bulk:{SPECIES}")
    per, before, after = expected()
    got = {r["process"]: [r["made"], r["used"]] for r in s["processes"]}
    assert got == per
    assert s["count_at_start"] == before and s["count_at_end"] == after and s["change"] == after - before
    assert s["accounts_for_change"] and sum(r["net"] for r in s["processes"]) == after - before
    assert s["cite"]["ref"].startswith("[ref:")


def test_changed_by_over_a_window():
    k0, k1 = 1, 3
    s = ask.changed_by(_replay(), ask.Refs(None), SPECIES, TIMES[k0], TIMES[k1])
    per, before, after = expected(k0, k1)
    assert {r["process"]: [r["made"], r["used"]] for r in s["processes"]} == per
    assert (s["count_at_start"], s["count_at_end"]) == (before, after) and s["ticks_in_window"] == k1 - k0 + 1


def test_changed_by_refuses_rather_than_guess():
    refs = ask.Refs(None)
    plain = SimpleNamespace(name="recorded:lin:1", meta={"generation": 1})          # a run's own output
    r = ask.changed_by(plain, refs, SPECIES, replays=["replay-x"])
    assert "replay" in r["refused"] and r["replays_of_this_generation"] == ["replay-x"]
    assert "not a molecule" in ask.changed_by(_replay(), refs, "NOPE[c]")["refused"]
    assert "window" in ask.changed_by(_replay(), refs, SPECIES, TIMES[3], TIMES[1])["refused"]
    late = TIMES[-1] + 1
    assert "no verified time step" in ask.changed_by(_replay(), refs, SPECIES, late, late + 1)["refused"]


def test_a_changed_by_answer_is_checked_against_the_record():
    refs, run = ask.Refs(None), _replay()
    s = ask.changed_by(run, refs, SPECIES)
    top, ref = s["processes"][0], s["cite"]["ref"]

    def recompute(rec):
        return ask.changed_by(run, refs, rec["column"], rec["t0"], rec["t1"])
    good = ask.check_answer(f"Process X made {top['made']} {ref} and it ended at {s['count_at_end']} {ref}.",
                            refs, recompute)
    wrong = top["made"] + sum(abs(d) for _, _, d in ROWS) + 1                    # not a value in the record
    bad = ask.check_answer(f"Process X made {wrong} {ref}.", refs, recompute)
    assert good["ok"] and good["matched"] == 2
    assert bad["mismatches"] == 1


def _model():
    """A made-up regulation table: one gene on one unit, an activator and a repressor acting on it."""
    up, down = 2.5, 0.4                                    # made-up folds, one above 1 and one below
    tus = [{"id": "TU-X", "cistrons": [0], "basal_prob": 0.01, "ppgpp_fold": 0.5, "autoreg": None,
            "tfs": [{"tf": 0, "delta": 0.0, "fold_bound": up}, {"tf": 1, "delta": 0.0, "fold_bound": down}]}]
    return {"monomers": {"PROT-X": {"cistron": 0}}, "tu_index": {"TU-X": 0}, "cistron_index": {"RNA-X": 0},
            "complexes": {}, "cistrons": [{"id": "RNA-X", "gene_id": "geneX", "tus": [0]}], "tus": tus,
            "tfs": [{"id": "TF-UP", "bound_id": "TF-UP-bound", "gene": "tfu", "type": "0CS", "index": 0},
                    {"id": "TF-DOWN", "bound_id": "TF-DOWN-bound", "gene": "tfd", "type": "1CS", "index": 1}]}, up, down


def test_regulated_by_says_what_the_model_says():
    reg, up, down = _model()
    run = SimpleNamespace(name="run-x", meta={})
    r = ask.regulated_by(run, ask.Refs(None), reg, "PROT-X[c]", regulation._resolve)
    (unit,) = r["units"]
    effects = {t["tf"]: (t["effect"], t["fold_when_bound"]) for t in unit["transcription_factors"]}
    assert effects == {"TF-UP": ("activates", up), "TF-DOWN": ("represses", down)}
    assert unit["genes"] == ["geneX"] and r["cite"]["ref"].startswith("[ref:")
    miss = ask.regulated_by(run, ask.Refs(None), reg, "NOPE", regulation._resolve,
                            search=lambda q: [{"id": "PROT-X", "name": "made-up protein"}])
    assert "not a gene" in miss["refused"] and miss["candidates"][0]["id"] == "PROT-X"
    assert "not available" in ask.regulated_by(run, ask.Refs(None), None, "PROT-X", regulation._resolve)["refused"]


def test_regulated_by_needs_no_run_and_cites_the_model():
    """Asked with no run (a question about the model), it answers from the model named and cites the model."""
    reg, up, down = _model()
    r = ask.regulated_by(None, ask.Refs(None), reg, "PROT-X", regulation._resolve, model="/builds/made-up")
    (unit,) = r["units"]
    assert {t["tf"]: t["fold_when_bound"] for t in unit["transcription_factors"]} == {"TF-UP": up, "TF-DOWN": down}
    assert r["cite"]["run"] is None and r["cite"]["model"] == "/builds/made-up" and r["cite"]["ref"].startswith("[ref:")
    with_run = ask.regulated_by(SimpleNamespace(name="run-x", meta={}), ask.Refs(None), reg, "PROT-X", regulation._resolve)
    assert with_run["cite"]["ref"] != r["cite"]["ref"]                  # a run's model and a model are cited apart


def _explorer(tmp_path, monkeypatch, reg):
    """A real Explorer server on a made-up model whose regulation is ``reg``, and no run at all."""
    import threading

    from viva_wholecell_explorer import ask_routes, server
    monkeypatch.setattr(ask_routes, "REFS", ask.Refs(tmp_path / "refs.json"))

    class _Index:
        meta = {"cache_dir": ""}
        entries: dict = {}

        def search(self, q, limit=12):
            return []
    model = server.Model(tmp_path, index_dir=str(tmp_path / "idx"), index=_Index(),
                         catalog=lambda: {"processes": {}, "listener_fields": []}, regulation=lambda: reg)
    models = server.Models(model)
    srv = server.make_server(models=models, port=0, runs=server.RunRegistry(models=models))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def test_with_no_run_open_the_chat_answers_about_the_model_and_its_answer_is_checked(tmp_path, monkeypatch):
    import json
    import urllib.parse
    import urllib.request
    reg, up, down = _model()
    srv, base = _explorer(tmp_path, monkeypatch, reg)

    def get(name, **q):
        with urllib.request.urlopen(f"{base}/api/ask/{name}?{urllib.parse.urlencode(q)}", timeout=30) as r:
            return json.load(r)

    def check(text):
        req = urllib.request.Request(f"{base}/api/ask/check", data=json.dumps({"text": text}).encode(),
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=30) as r:
            return json.load(r)
    try:
        r = get("regulated_by", molecule="PROT-X")                       # no run: the Explorer's own model
        (unit,) = r["units"]
        assert {t["tf"]: t["fold_when_bound"] for t in unit["transcription_factors"]} == {"TF-UP": up, "TF-DOWN": down}
        ref = r["cite"]["ref"]
        good = check(f"TF-UP multiplies its initiation by {up} {ref}; TF-DOWN by {down} {ref}.")
        wrong = up + down + 1                                            # not a fold in the model
        bad = check(f"TF-UP multiplies its initiation by {wrong} {ref}.")
        assert good["ok"] and good["matched"] == 2 and bad["mismatches"] == 1
        # what a run did still needs a run: refused, never answered from some other run
        assert "refused" in get("summarize", field="listeners__mass__dry_mass")
        assert "refused" in get("regulated_by", run="no-such-run", molecule="PROT-X")   # a named run must exist
    finally:
        srv.shutdown()


# --------------------------------------------------------------------------- #
# causes: the cited facts bearing on why a molecule changed, gathered from the tools that answer each
# --------------------------------------------------------------------------- #

# a replay keeping three species: the protein (ROWS above) and its two regulators' counted forms; not monotone
REG_ROWS = {"TF-UP[c]": [(0, 0, 2), (2, 1, -5), (4, 0, 1)], "TF-DOWN-bound[c]": [(1, 1, 3), (3, 0, -1), (5, 1, 4)]}
REG_INITIAL = {"TF-UP[c]": 7, "TF-DOWN-bound[c]": 2}


class _ReplayRun:
    """A replay's record of several species (as run_view.RunLedger keeps it): its counts and its writers."""

    def __init__(self, rows: dict, initial: dict):
        self.name, self.meta, self.dir = "replay-x", {"generation": 1}, "/nowhere"
        self.times, self.writers = TIMES, WRITERS
        self.species_index = {sp: i for i, sp in enumerate(rows)}
        self.initial = np.array([initial[sp] for sp in rows])
        tick, writer, delta, offsets = [], [], [], [0]
        for sp in rows:
            for t, w, d in rows[sp]:
                tick.append(t); writer.append(w); delta.append(d)
            offsets.append(len(tick))
        self.tick, self.writer, self.delta = np.array(tick), np.array(writer), np.array(delta)
        self.offsets, self._rows, self._initial = np.array(offsets), rows, initial

    def species(self, sp):
        if sp not in self._rows:
            return None
        per_tick = [sum(d for t, _, d in self._rows[sp] if t == k) for k in range(len(TIMES))]
        return {"time": TIMES, "count": self._initial[sp] + np.cumsum(per_tick)}

    def bulk_counts(self, sp):
        s = self.species(sp)
        return None if s is None else s["count"]


def _handler(reg, entries):
    """What causes reads of the Explorer: its name index, the model's regulation, the run's checks and fields."""
    from viva_wholecell_explorer import ask_routes
    return SimpleNamespace(index=SimpleNamespace(entries=entries, search=lambda q, n=10: []),
                           catalog=lambda: {"processes": {}, "listener_fields": []}, regulation=lambda: reg,
                           _checks=lambda qs: ({"checks": []}, 200), _recorded=lambda qs: ({}, 404),
                           runs=SimpleNamespace(values=lambda: [])), ask_routes


def test_causes_gathers_each_fact_from_the_tool_that_answers_it(monkeypatch):
    reg, up, down = _model()
    rows = {SPECIES.replace("SPECIES-A", "PROT-X"): ROWS, **REG_ROWS}
    run = _ReplayRun(rows, {**{sp: INITIAL for sp in rows}, **REG_INITIAL})
    entries = {sp.split("[")[0]: {"compartments": [{"species": sp}]} for sp in rows}
    h, ask_routes = _handler(reg, entries)
    monkeypatch.setattr(ask_routes, "REFS", ask.Refs(None))
    got = ask_routes.causes(h, run, "PROT-X")
    by = {}
    for f in got["facts"]:
        by.setdefault(f["fact"], []).append(f)
    # its count and its writers: exactly what summarize and changed_by answer for it
    (count,) = by["count"]
    assert count["values"]["first"]["value"] == run.species("PROT-X[c]")["count"][0]
    assert count["values"]["last"]["value"] == run.species("PROT-X[c]")["count"][-1]
    (writers,) = by["processes"]
    per, _, after = expected()
    assert {r["process"]: [r["made"], r["used"]] for r in writers["processes"]} == per
    # its regulation, and each regulator's counted form over the same run
    (r,) = by["regulation"]
    assert {t["tf"] for t in r["units"][0]["transcription_factors"]} == {"TF-UP", "TF-DOWN"}
    regs = {(f["regulator"], f["form"]): f for f in by["regulator count"]}
    assert set(regs) == {("TF-UP", "free"), ("TF-DOWN", "bound (active)")}
    for (tf, _), f in regs.items():
        sp = f["species"]
        assert f["values"]["last"]["value"] == run.species(sp)["count"][-1]
    # every fact carries its own citation, as its tool cites it; nothing was left unknown
    assert all(f["cite"]["ref"].startswith("[ref:") for f in got["facts"]) and got["notes"] == []
    assert "Interpretation:" in got["how_to_use"]


def test_causes_says_what_it_could_not_find(monkeypatch):
    reg, _, _ = _model()
    plain = SimpleNamespace(name="recorded:lin:1", meta={"generation": 1}, species_index={"PROT-X[c]": 0},
                            species=lambda sp: {"time": TIMES, "count": np.arange(len(TIMES)) + INITIAL}
                            if sp == "PROT-X[c]" else None,
                            bulk_counts=lambda sp: np.arange(len(TIMES)) if sp == "PROT-X[c]" else None)
    h, ask_routes = _handler(reg, {"PROT-X": {"compartments": [{"species": "PROT-X[c]"}]}})
    monkeypatch.setattr(ask_routes, "REFS", ask.Refs(None))
    got = ask_routes.causes(h, plain, "PROT-X")
    notes = " | ".join(got["notes"])
    assert "processes" in notes and "not known" in notes                 # a run's own output: no writers
    assert "TF-UP" in notes and "TF-DOWN" in notes                         # regulators this run did not count
    assert [f["fact"] for f in got["facts"]] == ["count", "regulation"]
    none = ask_routes.causes(h, plain, "NOT-COUNTED")
    assert any("kept no count" in n for n in none["notes"]) and any("regulation" in n for n in none["notes"])
