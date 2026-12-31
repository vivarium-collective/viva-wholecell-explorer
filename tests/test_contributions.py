"""What each process contributed to a difference (contributions.py), on small recordings whose every change is known."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from viva_wholecell_explorer import comparisons, contributions, samples

IDS = ["A[c]", "B[c]", "AB[c]"]
W = ["making", "joining", "loading"]
#: A: free and in the complex AB (two in each), and in the machine; AB a complex that is nowhere else
REG = {"monomers": {"A": {}}, "membership": {"A": [["A[c]", 1.0], ["AB[c]", 2.0]]}, "machinery": {"A": {"machine": 1.0}},
       "complex_membership": {"AB": [["AB[c]", 1.0]]}, "tfs": []}


class Run:
    """A recording: ``changes`` [(tick, process, species, change)], ``machine`` [(tick, process, added, removed)]."""
    def __init__(self, initial, changes, n=4, machine=(), volume=None):
        self.times, self.bulk_ids = np.arange(1.0, n + 1), IDS
        self.species_index = {s: i for i, s in enumerate(IDS)}
        self.writers = [{"path": f"cell/{w}", "label": w} for w in W]
        c = sorted(changes, key=lambda x: IDS.index(x[2]))
        self.offsets = np.cumsum([0] + [sum(x[2] == s for x in c) for s in IDS])
        self.tick = np.array([x[0] for x in c], int)
        self.writer = np.array([W.index(x[1]) for x in c], int)
        self.delta = np.array([x[3] for x in c], float)
        self.initial, self.has_unique, self.n_unique_ticks = np.array(initial, float), True, n
        self.unique_types, self.uniq_initial = ["machine"], np.array([1])
        self.uniq_type = np.zeros(len(machine), int)
        self.uniq_tick, self.uniq_added, self.uniq_removed = (np.array([x[i] for x in machine], int) for i in (0, 2, 3))
        self.uniq_writer = np.array([W.index(x[1]) for x in machine], int)
        self.volume = volume

    def bulk_counts(self, s):
        i = self.species_index[s]
        a, b = self.offsets[i], self.offsets[i + 1]
        return self.initial[i] + np.cumsum(np.bincount(self.tick[a:b], weights=self.delta[a:b], minlength=len(self.times)))

    def machines(self):
        d = np.bincount(self.uniq_tick, weights=self.uniq_added - self.uniq_removed, minlength=len(self.times))
        return self.uniq_initial[0] + np.cumsum(d)


RUNS = {
    "few": Run([10, 4, 2], [(0, "making", "A[c]", 6), (2, "joining", "A[c]", -4), (2, "joining", "AB[c]", 2), (2, "joining", "B[c]", -2)]),
    "many": Run([12, 4, 2], [(0, "making", "A[c]", 20), (1, "joining", "A[c]", -8), (1, "joining", "AB[c]", 4), (3, "loading", "A[c]", -3)],
                machine=[(3, "loading", 3, 0)]),
}


@pytest.fixture(autouse=True)
def _volume(monkeypatch):
    monkeypatch.setattr(samples, "run_volume", lambda run, volume: np.array([1.0, 2.0, 2.0, 4.0]))


def _compare(value, species, groups=(("many", ["many"]), ("few", ["few"])), runs=RUNS):
    s = samples.settings(value)

    def read(x):
        r = runs[x["run"]]
        v = samples.run_values(r, s, ("v", "fL"))
        w = contributions.weights(r, s, ("v", "fL"))
        return v | {"A[total]": v["A[c]"] + 2 * v["AB[c]"] + float((r.machines() * w).sum())}
    spec = {"name": "t", "groups": [{"name": n, "samples": [{"run": r} for r in rs]} for n, rs in groups],
            "design": {"preset": "reference", "reference": groups[-1][0]}, "value": value, "stats": {"min_mean": 1e-9}}
    res = comparisons.compute(spec, read)

    def shares(x):
        if x["run"] == "bare":
            raise contributions.NoLedger("did not store changes by process")
        return contributions.shares(runs[x["run"]], s, ("v", "fL"))
    return contributions.explain(res, species, shares, read, REG)


def _parts(c):
    return {t["label"]: round(t["value"], 9) for t in c["terms"]}


def test_a_mean_splits_into_the_initial_count_and_each_process():
    c = _compare({"per": "cell"}, "A[c]")["contrasts"][0]
    # each change counts for the share of the time steps it is there for
    assert _parts(c) == {"initial count": 2.0, "making": 14.0, "joining": -4.0, "loading": -0.75}
    assert c["from"] == {"name": "few", "value": 14.0} and c["to"]["value"] == 25.25 and c["difference"] == 11.25
    assert [t["label"] for t in c["terms"]] == ["making", "joining", "initial count", "loading"]      # largest first
    # a process's page goes by its whole path, not its name alone
    assert [t.get("path") for t in c["terms"]] == ["cell/making", "cell/joining", None, "cell/loading"]


@pytest.mark.parametrize("per", ["cell", "um3"])
@pytest.mark.parametrize("at", ["mean", "birth", "division"])
@pytest.mark.parametrize("species", [*IDS, "A[total]"])
def test_the_parts_add_up_to_the_difference_compared(per, at, species):
    c = _compare({"per": per, "at": at}, species)["contrasts"][0]
    assert sum(t["value"] for t in c["terms"]) == pytest.approx(c["difference"])
    assert contributions.REST not in _parts(c)


def test_in_a_total_moving_between_forms_cancels_out():
    p = _parts(_compare({"per": "cell"}, "A[total]")["contrasts"][0])
    assert p == {"making": 14.0, "initial count": 2.0}                            # not joining, nor loading


def test_the_last_steps_machinery_counts_though_a_dividing_cell_left_it_unchecked(monkeypatch):
    for r in RUNS.values():
        monkeypatch.setattr(r, "n_unique_ticks", 3)                               # its last of 4 steps: "loading"
    p = _parts(_compare({"per": "cell", "at": "division"}, "A[total]")["contrasts"][0])
    assert p == {"making": 14.0, "initial count": 2.0}
    for r in RUNS.values():                                                       # a check that failed earlier is heeded
        monkeypatch.setattr(r, "n_unique_ticks", 2)
    assert contributions.REST in _parts(_compare({"per": "cell", "at": "division"}, "A[total]")["contrasts"][0])


def test_what_no_process_recorded_is_its_own_line():
    s = samples.settings({"per": "cell"})
    read = lambda x: samples.run_values(RUNS[x["run"]], s) | {"A[total]": 50.0 if x["run"] == "many" else 20.0}      # noqa: E731
    spec = {"name": "t", "groups": [{"name": n, "samples": [{"run": n}]} for n in ("many", "few")], "value": {"per": "cell"},
            "design": {"preset": "reference", "reference": "few"}, "stats": {"min_mean": 1e-9}}
    res, sh = comparisons.compute(spec, read), lambda x: contributions.shares(RUNS[x["run"]], s, None)
    assert _parts(contributions.explain(res, "A[total]", sh, read, REG)["contrasts"][0])[contributions.REST] == pytest.approx(30 - 16)
    tf = dict(REG, tf_parts={"A": [[0, 1.0]]})
    assert contributions.PROMOTERS in _parts(contributions.explain(res, "A[total]", sh, read, tf)["contrasts"][0])


def test_replicates_are_averaged_and_one_without_changes_is_named():
    runs = RUNS | {"few2": RUNS["few"], "bare": RUNS["few"]}
    both = _compare({"per": "cell"}, "A[c]", (("x", ["many", "few2"]), ("few", ["few"])), runs)["contrasts"][0]
    assert _parts(both)["making"] == 7.0 and both["difference"] == 11.25 / 2
    c = _compare({"per": "cell"}, "A[c]", (("x", ["many", "bare"]), ("few", ["few"])), runs)["contrasts"][0]
    assert "terms" not in c and c["missing"] == [{"label": "bare", "lineage": None, "why": "did not store changes by process"}]


def test_a_molecule_one_variant_did_not_record_has_no_difference_to_split():
    s = samples.settings({"per": "cell"})
    read = lambda x: samples.run_values(RUNS[x["run"]], s)                                                      # noqa: E731
    spec = {"name": "t", "groups": [{"name": n, "samples": [{"run": n}]} for n in ("many", "few")], "value": {"per": "cell"},
            "design": {"preset": "reference", "reference": "few"}, "stats": {"min_mean": 1e-9}}
    res = comparisons.compute(spec, read)
    without = lambda x: {k: v for k, v in read(x).items() if x["run"] == "many" or k != "A[c]"}                 # noqa: E731
    c = contributions.explain(res, "A[c]", lambda x: contributions.shares(RUNS[x["run"]], s, None), without, REG)["contrasts"][0]
    assert "terms" not in c and "difference" not in c and c["missing"] == []


def test_a_run_that_stores_no_changes_says_so_and_an_unknown_molecule_is_an_error():
    with pytest.raises(contributions.NoLedger):
        contributions.shares(SimpleNamespace(writers=[], times=[1.0]), samples.settings(None), None)
    with pytest.raises(KeyError):
        _compare({"per": "cell"}, "Z[c]")


# -- over a whole comparison ----------------------------------------------------------------------------------------

def _summary(runs, groups, kind_of=None, **spec):
    s, reads = samples.settings({"per": "cell"}), []

    def read(x):
        return samples.run_values(runs[x["run"]], s)

    def shares(x):
        reads.append(x["run"])
        if x["run"] == "bare":
            raise contributions.NoLedger("did not store changes by process")
        return contributions.shares(runs[x["run"]], s, None)
    res = comparisons.compute({"name": "t", "groups": [{"name": n, "samples": [{"run": r} for r in rs]} for n, rs in groups],
                               "design": {"preset": "reference", "reference": groups[-1][0]}, "value": {"per": "cell"},
                               "stats": {"min_mean": 1e-9}, **spec}, read, kind_of=kind_of)
    return res, contributions.summary(res, shares, read, REG), reads


def test_a_summary_counts_what_contributed_most_to_each_change():
    runs = {"ref": Run([10, 4, 100], []), "new": Run([10, 40, 10], [(0, "making", "A[c]", 60), (1, "joining", "A[c]", -5)])}
    res, (c,), reads = _summary(runs, (("new", ["new"]), ("ref", ["ref"])), kind_of=lambda m: "complexes" if m == "AB[c]" else "proteins")
    at = {m: i for i, m in enumerate(res["molecules"])}
    assert [(k["kind"], k["n"]) for k in c["kinds"]] == [("proteins", 2), ("complexes", 1)]             # in the order of the types
    by = {r["label"]: r for r in c["kinds"][0]["by"]}
    assert by["making"]["up"] == [at["A[c]"]] and by["making"]["process"] and by["initial count"]["up"] == [at["B[c]"]]
    assert c["kinds"][1]["by"][0]["down"] == [at["AB[c]"]] and c["kinds"][1]["by"][0]["label"] == "initial count"
    assert sorted(reads) == ["new", "ref"]                                                                # each read once


def test_each_changed_molecule_is_counted_once_in_each_contrast():
    runs = {"ref": Run([10, 4, 100], []), "a": Run([50, 4, 100], []), "b": Run([10, 4, 10], [(0, "making", "A[c]", 60)])}
    res, got, _ = _summary(runs, (("a", ["a"]), ("b", ["b"]), ("ref", ["ref"])))
    for k, c in enumerate(got):
        counted = [i for kd in c["kinds"] for r in kd["by"] for i in r["up"] + r["down"]]
        assert sorted(counted) == [i for i, d in enumerate(res["differs"][k]) if d] and sum(x["n"] for x in c["kinds"]) == len(counted)


def test_a_summary_names_the_replicates_it_cannot_split():
    runs = {"ref": Run([10, 4, 100], []), "bare": Run([50, 4, 100], []), "b": Run([50, 4, 10], [])}
    _, got, _ = _summary(runs, (("a", ["bare"]), ("b", ["b"]), ("ref", ["ref"])))
    assert got[0] == {"name": "a vs ref", "missing": [{"label": "bare", "lineage": None, "why": "did not store changes by process"}]}
    assert got[1]["kinds"]                                                                               # the other contrast is split


def test_the_server_loads_pyarrow_before_any_request_does():
    import subprocess
    import sys
    code = ("import sys\nfrom viva_wholecell_explorer import server\nfrom types import SimpleNamespace as N\n"
            "assert 'pyarrow' not in sys.modules\nserver.make_server(port=0, models=N()).server_close()\nassert 'pyarrow' in sys.modules")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]


def test_moves_on_and_off_promoters_are_one_net_part_with_its_parts():
    """Binding and unbinding nearly undo each other: each alone would hide what changed the molecule."""
    moves = {"label": "moves (net)", "processes": ["bind", "unbind"]}
    t = lambda k, v: {"key": k, "label": k, "value": v, "process": k != contributions.PROMOTERS}      # noqa: E731
    terms = [t("bind", -900.0), t("unbind", 890.0), t("making", 20.0), t(contributions.PROMOTERS, 10.0)]
    got = contributions.net_moves(terms, moves)
    assert [(x["label"], x["value"]) for x in got] == [("making", 20.0), ("moves (net)", 0.0)]
    assert [x["key"] for x in got[1]["parts"]] == ["bind", "unbind", contributions.PROMOTERS] and not got[1]["process"]
    assert sum(x["value"] for x in got) == sum(x["value"] for x in terms)
    assert contributions.net_moves(terms, None) == terms and contributions.net_moves(terms[:1], moves) == terms[:1]


def test_the_processes_declared_to_move_copies_are_ones_the_model_has():
    from viva_wholecell_explorer_builders.v2ecoli import process_catalog, whole_cell
    assert set(whole_cell.PROMOTER_MOVES["processes"]) <= set(process_catalog.ROLES)
