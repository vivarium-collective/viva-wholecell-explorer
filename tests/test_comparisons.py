"""Groups of runs compared (samples.py, comparisons.py, comparison_routes.py): how each sample's value is made,
what a comparison is and where it is kept, and what the server answers -- on synthetic lineages."""
from __future__ import annotations

import json
import urllib.error
import urllib.parse
import urllib.request

import numpy as np
import pytest

pytest.importorskip("scipy")
from viva_wholecell_explorer import comparisons as cmp_mod  # noqa: E402
from viva_wholecell_explorer import samples as samples_mod  # noqa: E402
from viva_wholecell_explorer import stats  # noqa: E402

VOL = "vol_fl"
#: per generation, per tick: two molecules' counts and the cell's volume, not monotone, not in step
TICKS = {1: {"X[c]": [10.0, 40.0, 25.0], "Y[c]": [7.0, 3.0, 9.0], VOL: [1.0, 2.0, 1.5]},
         2: {"X[c]": [30.0, 12.0, 60.0, 18.0], "Y[c]": [0.0, 5.0, 2.0, 4.0], VOL: [1.2, 0.8, 2.4, 1.6]},
         3: {"X[c]": [5.0, 90.0], "Y[c]": [11.0, 1.0], VOL: [0.5, 3.0]}}
SPECIES = ("X[c]", "Y[c]")


def _lineage(d, ticks=TICKS, scale=1.0, seed=0, volume=True):
    """A distilled lineage (as a runner writes one): its table, the manifest naming its counts, its summary."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    d.mkdir(parents=True)
    cols = {"global_time": [], "generation": [], "agent_id": [], "x_count": [], "y_count": []}
    if volume:
        cols[VOL] = []
    for g, t in ticks.items():
        for k in range(len(t["X[c]"])):
            cols["global_time"].append(60.0 * k)
            cols["generation"].append(g)
            cols["agent_id"].append("0" * g)
            cols["x_count"].append(t["X[c]"][k] * scale)
            cols["y_count"].append(t["Y[c]"][k] * scale)
            if volume:
                cols[VOL].append(t[VOL][k])
    pq.write_table(pa.table(cols), d / "distilled.pq")
    (d / "distilled_manifest.json").write_text(json.dumps({"bulk_species_extracted": {"x_count": "X[c]", "y_count": "Y[c]"}}))
    (d / "lin_summary.json").write_text(json.dumps({"run_config": {"experiment_id": d.name, "seed": seed},
        "gens": [{"gen": g, "agent_id": "0" * g, "divided": True} for g in ticks]}))
    return d


def _expect(at="mean", per="cell", first=None, last=None):
    out = {}
    for sp in SPECIES:
        vals = []
        for g, t in TICKS.items():
            if (first is not None and g < first) or (last is not None and g > last):
                continue
            x = np.array(t[sp]) / (np.array(t[VOL]) if per == "um3" else 1.0)
            vals.append(x.mean() if at == "mean" else x[0] if at == "birth" else x[-1])
        out[sp] = float(np.mean(vals))
    return out


@pytest.mark.parametrize("value", [{}, {"at": "birth"}, {"at": "division"}, {"per": "um3"},
                                   {"first_gen": 2}, {"last_gen": 2, "at": "division", "per": "um3"}])
def test_a_lineage_value_is_made_as_the_settings_say(tmp_path, value):
    lin = _lineage(tmp_path / "lin")
    s = samples_mod.settings(value)
    got = samples_mod.lineage_values(lin, s, (VOL, "fL"))
    want = _expect(s["at"], s["per"], s["first_gen"], s["last_gen"])
    assert got == pytest.approx(want)


def _undivided(lin, gens):
    """The lineage's summary, with no division recorded for ``gens``."""
    f = lin / "lin_summary.json"
    d = json.loads(f.read_text())
    for g in d["gens"]:
        if g["gen"] in gens:
            g["divided"] = False
    f.write_text(json.dumps(d))
    return lin


def test_a_generation_that_did_not_divide_is_left_out_unless_asked_for(tmp_path):
    last = max(TICKS)
    lin = _undivided(_lineage(tmp_path / "lin"), {last})
    s = samples_mod.settings(None)
    assert samples_mod.lineage_values(lin, s) == pytest.approx(_expect(last=last - 1))
    assert samples_mod.incomplete_gens(lin, s) == [last] and "complete" in samples_mod.describe(s)
    s = samples_mod.settings({"incomplete": True})
    assert samples_mod.lineage_values(lin, s) == pytest.approx(_expect())
    assert samples_mod.incomplete_gens(lin, s) == []
    # outside the window it is not listed
    assert samples_mod.incomplete_gens(lin, samples_mod.settings({"last_gen": last - 1})) == []


def test_a_lineage_with_no_complete_generation_says_so(tmp_path):
    lin = _undivided(_lineage(tmp_path / "lin"), set(TICKS))
    with pytest.raises(samples_mod.NotRecorded, match="no complete generation"):
        samples_mod.lineage_values(lin, samples_mod.settings(None))


def test_per_um3_needs_a_recorded_volume_in_fl(tmp_path):
    s = samples_mod.settings({"per": "um3"})
    with pytest.raises(samples_mod.NotRecorded, match="no volume"):
        samples_mod.lineage_values(_lineage(tmp_path / "a", volume=False), s, (VOL, "fL"))
    with pytest.raises(samples_mod.NotRecorded, match="not fL"):
        samples_mod.lineage_values(_lineage(tmp_path / "b"), s, (VOL, "nm3"))
    with pytest.raises(samples_mod.NotRecorded, match="names no volume"):
        samples_mod.lineage_values(_lineage(tmp_path / "c"), s, None)
    with pytest.raises(samples_mod.NotRecorded, match="window"):
        samples_mod.lineage_values(_lineage(tmp_path / "d"), samples_mod.settings({"first_gen": max(TICKS) + 1}))


def test_bad_settings_are_refused():
    for bad in ({"at": "noon"}, {"per": "litre"}, {"first_gen": "x"}, {"first_gen": 3, "last_gen": 2}):
        with pytest.raises(ValueError):
            samples_mod.settings(bad)


def test_the_volume_is_found_from_a_whole_cell_spec():
    spec = {"panels": [{"unit": "fL", "series": [{"key": "mass", "column": "m"}, {"key": "volume", "column": VOL}]}]}
    assert samples_mod.volume_column(spec) == (VOL, "fL")
    assert samples_mod.volume_column({"panels": []}) is None


# -- what a comparison is ----------------------------------------------------------------------------------------

def _spec(**kw):
    base = {"name": "knockouts", "groups": [{"name": "wt", "samples": [{"lineage": "/a"}, {"lineage": "/b"}]},
                                            {"name": "ko", "samples": [{"lineage": "/c"}, {"run": "r1"}]}]}
    base.update(kw)
    return base


def test_a_comparison_is_checked():
    ok = cmp_mod.normalize(_spec())
    assert ok["design"] == {"preset": "reference", "reference": "wt"} and ok["value"] == samples_mod.DEFAULT
    bad = [_spec(groups=[{"name": "wt", "samples": [{"lineage": "/a"}]}]),
           _spec(groups=[{"name": "wt", "samples": [{"lineage": "/a"}]}, {"name": "wt", "samples": [{"lineage": "/b"}]}]),
           _spec(groups=[{"name": "wt", "samples": [{"lineage": "/a"}]}, {"name": "ko", "samples": []}]),
           _spec(groups=[{"name": "wt", "samples": [{"lineage": "/a"}]}, {"name": "ko", "samples": [{"lineage": "/a"}]}]),
           _spec(design={"preset": "reference", "reference": "nope"}),
           _spec(design={"preset": "steps", "order": ["wt"]}),
           _spec(design={"preset": "sideways"}),
           _spec(stats={"alpha": 2})]
    for b in bad:
        with pytest.raises(ValueError):
            cmp_mod.normalize(b)


def test_presets_give_the_contrasts_they_name():
    names = ["low", "mid", "high", "none"]
    groups = [{"name": n, "samples": [{"lineage": f"/{n}"}]} for n in names]
    pairs = cmp_mod.contrasts(cmp_mod.normalize(_spec(groups=groups, design={"preset": "pairs"})))
    assert len(pairs) == len(names) * (len(names) - 1) // 2
    ref = cmp_mod.contrasts(cmp_mod.normalize(_spec(groups=groups, design={"preset": "reference", "reference": "none"})))
    assert all(w["none"] == -1.0 for w in ref.values()) and len(ref) == len(names) - 1
    order = ["none", "low", "mid", "high"]
    (tr,) = cmp_mod.contrasts(cmp_mod.normalize(_spec(groups=groups, design={"preset": "trend", "order": order}))).values()
    slope = 0.7                                       # group means on an exact line: the contrast gives its slope
    assert sum(tr[g] * (slope * i) for i, g in enumerate(order)) == pytest.approx(slope)


def test_a_saved_comparison_is_its_recipe_and_comes_back_the_same(tmp_path):
    store = cmp_mod.Store(tmp_path / "cmp")
    saved = store.save(_spec(value={"at": "birth"}))
    assert (tmp_path / "cmp" / f"{saved['slug']}.yaml").exists()
    assert store.get("knockouts") == cmp_mod.normalize(_spec(value={"at": "birth"}))
    (listed,) = store.list()
    assert listed["groups"] == ["wt", "ko"] and listed["samples"] == 4
    assert store.delete("knockouts") and store.list() == []


def test_the_groups_the_runs_already_form_are_found_once_each():
    sets = {"/x/exp_seed0": ["/x/exp_seed0", "/x/exp_seed1"], "/x/exp_seed1": ["/x/exp_seed0", "/x/exp_seed1"],
            "/y/alone_s3": ["/y/alone_s3"], "/z/states": ["/z/states"]}
    lins = [{"path": p, "label": p.rsplit("/", 1)[1]} for p in sets]
    got = cmp_mod.auto_groups(lins, lambda p: {"seeds": [{"path": q, "seed": i} for i, q in enumerate(sets[p])]},
                              lambda p: "saved states only" if p == "/z/states" else "full history")
    assert [(g["name"], len(g["samples"])) for g in got] == [("exp", 2), ("alone", 1)]


# -- results -----------------------------------------------------------------------------------------------------

#: per-sample values: two groups of three seeds; A raised 6-fold in "ko", B the same, a third group of one run
RNG = np.random.default_rng(1213)
BASE = {f"M{i}[c]": float(RNG.lognormal(4, 1.5)) for i in range(60)}


def _values(group, i):
    v = {m: b * float(np.exp(RNG.normal(0, 0.08))) for m, b in BASE.items()}
    if group == "ko":
        v["M0[c]"] *= 6
    return v


def test_results_name_groups_contrasts_and_how_they_were_made(tmp_path):
    vals = {f"/{g}{i}": _values(g, i) for g in ("wt", "ko") for i in range(3)}
    vals["run:one"] = _values("wt", 9)
    spec = {"name": "t", "groups": [{"name": "wt", "samples": [{"lineage": f"/wt{i}"} for i in range(3)]},
                                    {"name": "ko", "samples": [{"lineage": f"/ko{i}"} for i in range(3)] + [{"lineage": "/gone"}]},
                                    {"name": "single", "samples": [{"run": "one"}]}]}

    def read(x):
        if x.get("lineage") == "/gone":
            raise samples_mod.NotRecorded("no lineage there")
        return vals[x["lineage"]] if x.get("lineage") else vals[f"run:{x['run']}"]
    res = cmp_mod.compute(spec, read)
    assert [g["n"] for g in res["groups"]] == [3, 3, 1]
    gone = [s for s in res["groups"][1]["samples"] if not s["ok"]]
    assert len(gone) == 1 and "no lineage" in gone[0]["problem"]
    ko = [c["name"] for c in res["contrasts"]].index("ko vs wt")
    i = res["molecules"].index("M0[c]")
    assert res["call"][ko][i] == 1 and res["status"][ko][i] == stats.TESTED
    assert res["contrasts"][ko]["up"] >= 1
    said = dict(res["methods_rows"])["Reference"]                # which side the changes are relative to, and which way
    assert res["methods_rows"][0][0] == "Reference" and said == "wt (fold change = variant ÷ reference)" and said in res["methods"]
    assert "wt (n=3)" in res["methods"] and "moderated t" in res["methods"] and "mean count over each generation" in res["methods"]
    text = cmp_mod.to_csv(res)
    assert text.startswith("# t: Molecules: every molecule recorded") and len(text.strip().splitlines()) == 3 + len(BASE)   # methods, column units, header
    one = cmp_mod.molecule(res, {cmp_mod.sample_key(x): read(x) for g in spec["groups"] for x in g["samples"]
                                 if x.get("lineage") != "/gone"}, "M0[c]")
    assert [len(g["samples"]) for g in one["groups"]] == [3, 3, 1]
    assert one["groups"][1]["samples"][0]["value"] == pytest.approx(vals["/ko0"]["M0[c]"], rel=1e-3)


@pytest.mark.parametrize("preset, says", [("pairs", "The second variant of each contrast"), ("steps", "The variant before it"), ("trend", None)])
def test_the_methods_say_what_each_contrast_is_relative_to(preset, says):
    spec = {"name": "t", "design": {"preset": preset, "order": ["a", "b"]}, "groups": [{"name": g, "samples": [{"run": g}]} for g in "ab"]}
    res = cmp_mod.compute(spec, lambda x: {"M[c]": 10.0 if x["run"] == "a" else 40.0})
    said = dict(res["methods_rows"]).get("Reference")
    assert said.startswith(says) if says else said is None
    if preset == "pairs":                                            # the second named is the one divided by
        first = res["contrasts"][0]["name"].split(" vs ")[0]
        assert (res["lfc"][0][0] > 0) == (first == "b")


def test_a_group_with_no_readable_sample_is_refused():
    spec = {"name": "t", "groups": [{"name": "a", "samples": [{"lineage": "/a"}]}, {"name": "b", "samples": [{"lineage": "/b"}]}]}

    def read(x):
        if x["lineage"] == "/b":
            raise samples_mod.NotRecorded("nothing")
        return {"M[c]": 1.0}
    with pytest.raises(ValueError, match="no replicate of b"):
        cmp_mod.compute(spec, read)


# -- through the server ------------------------------------------------------------------------------------------

def _server(tmp_path, monkeypatch):
    import threading

    from viva_wholecell_explorer import comparison_routes, server
    monkeypatch.setattr(comparison_routes, "FOLDER", tmp_path / "ws" / ".explorer" / "comparisons")
    monkeypatch.setattr(server, "LINEAGE_ROOTS", [tmp_path / "out"])

    class _Index:
        meta = {"cache_dir": ""}
        entries = {"X": {"name": "made-up X"}}

        def search(self, q, limit=12):
            return []
    model = server.Model(tmp_path, index_dir=str(tmp_path / "idx"), index=_Index(),
                         catalog=lambda: {"processes": {}, "listener_fields": []}, regulation=lambda: {})
    models = server.Models(model)
    srv = server.make_server(models=models, port=0, runs=server.RunRegistry(models=models))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def test_the_server_compares_saves_lists_exports_and_deletes(tmp_path, monkeypatch):
    wt = [_lineage(tmp_path / "out" / f"wt_s{i}", seed=i, scale=1 + 0.05 * i) for i in range(3)]
    ko = [_lineage(tmp_path / "out" / f"ko_s{i}", seed=i, scale=4 + 0.1 * i) for i in range(3)]
    srv, base = _server(tmp_path, monkeypatch)
    spec = {"name": "ko vs wt", "groups": [{"name": "wt", "samples": [{"lineage": str(p)} for p in wt]},
                                           {"name": "ko", "samples": [{"lineage": str(p)} for p in ko]}]}

    def post(path, body, origin=base):
        req = urllib.request.Request(f"{base}{path}", data=json.dumps(body).encode(), method="POST",
                                     headers={"Content-Type": "application/json", **({"Origin": origin} if origin else {})})
        with urllib.request.urlopen(req, timeout=60) as r:
            return json.load(r)

    def get(path, **q):
        with urllib.request.urlopen(f"{base}{path}?{urllib.parse.urlencode(q)}", timeout=60) as r:
            return r.read()
    try:
        for origin in ("https://elsewhere.example", "http://localhost:1"):   # another site, or another page here
            with pytest.raises(urllib.error.HTTPError) as e:
                post("/api/comparison", {"spec": spec}, origin)
            assert e.value.code == 403
        # no Origin: the page inside the workbench, whose forwarder does not pass it on
        assert [g["n"] for g in post("/api/comparison", {"spec": spec}, None)["groups"]] == [3, 3]
        res = post("/api/comparison", {"spec": spec, "save": True})
        assert res["slug"] and [g["n"] for g in res["groups"]] == [3, 3]
        assert res["names"]["X[c]"]["name"] == "made-up X"
        listed = json.loads(get("/api/comparisons"))
        assert [s["name"] for s in listed["saved"]] == ["ko vs wt"]
        again = json.loads(get("/api/comparison", name=res["slug"]))
        assert again["lfc"] == res["lfc"] and again["methods"] == res["methods"]
        text = get("/api/comparison.csv", name=res["slug"]).decode()
        assert text.startswith(f"# ko vs wt: {res['methods']}")
        one = json.loads(get("/api/comparison-molecule", name=res["slug"], species="X[c]"))
        assert [len(g["samples"]) for g in one["groups"]] == [3, 3]
        with pytest.raises(urllib.error.HTTPError) as e:
            get("/api/comparison", name="never-saved")
        assert e.value.code == 404
        assert post("/api/comparison-delete", {"name": res["slug"]})["deleted"]
        assert json.loads(get("/api/comparisons"))["saved"] == []
    finally:
        srv.shutdown()


# -- on the lists, and in the chat -------------------------------------------------------------------------------

def _two_compartment_result():
    """A comparison result with molecule A in two compartments (the [p] one tested with the smaller q), B tested
    and not called, and C not tested."""
    return {"name": "t", "methods": "how", "contrasts": [{"name": "ko vs wt", "weights": {"ko": 1.0, "wt": -1.0}}],
            "groups": [{"name": "wt", "n": 3}, {"name": "ko", "n": 2}], "n": [[3, 3, 3, 1], [2, 2, 2, 1]],
            "molecules": ["A[c]", "A[p]", "B[c]", "C[c]"],
            "lfc": [[0.4, 2.5, -0.1, 3.0]], "q": [[0.3, 0.001, 0.9, None]], "call": [[0, 1, 0, 0]],
            "status": [["tested", "tested", "tested", "not tested"]]}


def test_a_list_gets_a_fold_change_and_q_column_per_contrast():
    from viva_wholecell_explorer import catalog
    res = _two_compartment_result()
    built = ([catalog.col("id", "Id")], [{"id": "A"}, {"id": "B"}, {"id": "C"}, {"id": "NOT_IN_IT"}], [], {})
    cols, rows, filters, summary = catalog.overlay_comparison(built, res)
    by = {r["id"]: r for r in rows}
    k = res["molecules"].index("A[p]")                       # the compartment with the smallest q
    assert by["A"]["cmpg0_lfc"] == res["lfc"][0][k] and by["A"]["cmpg0_q"] == res["q"][0][k]
    assert "A[p]" in by["A"]["cmpg_which"] and by["A"]["cmpg_called"]
    assert by["C"]["cmpg0_q"] is None and not by["C"]["cmpg_called"]
    assert "cmpg0_lfc" not in by["NOT_IN_IT"]                # not in the comparison: empty, never 0
    assert [c["key"] for c in cols][-2:] == ["cmpg0_lfc", "cmpg0_q"]
    assert summary["cmpg_called"] == 1 and {"key": "cmpg", "label": "significant in t (BH q < α)"} in filters
    _, shown = catalog.query(rows, "", ["cmpg"], None, True, 0, 100)
    assert [r["id"] for r in shown] == ["A"]


def test_the_chat_reads_a_saved_comparison_and_its_numbers_are_checked(tmp_path, monkeypatch):
    from viva_wholecell_explorer import ask, ask_routes
    monkeypatch.setattr(ask_routes, "REFS", ask.Refs(tmp_path / "refs.json"))
    wt = [_lineage(tmp_path / "out" / f"wt_s{i}", seed=i, scale=1 + 0.05 * i) for i in range(3)]
    ko = [_lineage(tmp_path / "out" / f"ko_s{i}", seed=i, scale=4 + 0.1 * i) for i in range(3)]
    srv, base = _server(tmp_path, monkeypatch)
    spec = {"name": "ko vs wt", "groups": [{"name": "wt", "samples": [{"lineage": str(p)} for p in wt]},
                                           {"name": "ko", "samples": [{"lineage": str(p)} for p in ko]}]}

    def ask_(name, **q):
        with urllib.request.urlopen(f"{base}/api/ask/{name}?{urllib.parse.urlencode(q)}", timeout=60) as r:
            return json.load(r)
    try:
        assert "refused" in ask_("groups")                                  # nothing saved yet
        req = urllib.request.Request(f"{base}/api/comparison", data=json.dumps({"spec": spec, "save": True}).encode(),
                                     method="POST", headers={"Content-Type": "application/json", "Origin": base})
        with urllib.request.urlopen(req, timeout=60) as r:
            slug = json.load(r)["slug"]
        assert [c["comparison"] for c in ask_("groups")["comparisons"]] == [slug]
        summ = ask_("groups", comparison=slug)
        (c,) = summ["contrasts"]
        assert summ["cite"]["ref"].startswith("[ref:") and "wt (n=3)" in summ["methods"]
        one = ask_("groups", comparison=slug, molecule="X[c]")
        (fig,) = one["contrasts"]
        assert fig["status"] == "tested" and fig["fold_change"] == pytest.approx(2 ** fig["log2_fold_change"], rel=1e-3)
        assert [len(g["samples"]) for g in one["group_values"]] == [3, 3]
        ref = one["cite"]["ref"]
        good = ask_("check_answer", text=f"X is {fig['fold_change']}-fold higher in ko {ref}.")
        bad = ask_("check_answer", text=f"X is {fig['fold_change'] * 3 + 1}-fold higher in ko {ref}.")
        assert good["ok"] and good["matched"] == 1 and bad["mismatches"] == 1
        assert "refused" in ask_("groups", comparison=slug, molecule="NOPE[c]")
        assert "refused" in ask_("groups", comparison="never-saved")
    finally:
        srv.shutdown()


# -- cell properties ---------------------------------------------------------------------------------------------

def _with_fields(d, ticks=TICKS, scale=1.0):
    """A distilled lineage that also kept a single-number field, an array field and its volume."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    _lineage(d, ticks, scale)
    t = pq.read_table(d / "distilled.pq")
    n = t.num_rows
    growth = [float(scale * (1 + (i % 3))) for i in range(n)]               # not monotone
    arr = [[float(i), float(i % 2), 2.0 * scale] for i in range(n)]
    t = t.append_column("rate_field", pa.array(growth)).append_column("arr_field", pa.array(arr))
    pq.write_table(t, d / "distilled.pq")
    return d, t


def test_cell_properties_are_read_as_the_settings_say(tmp_path):
    lin, t = _with_fields(tmp_path / "lin")
    s = samples_mod.settings({"at": "division"})
    got = samples_mod.lineage_properties(lin, s, ["col:rate_field", "col:arr_field", "col:arr_field|mean", "col:absent",
                                                 samples_mod.GEN_TIME])
    gen = np.asarray(t["generation"].to_pylist())
    last = [np.flatnonzero(gen == g)[-1] for g in TICKS]
    rate = np.asarray(t["rate_field"].to_pylist())
    arr = t["arr_field"].to_pylist()
    assert got["col:rate_field"] == pytest.approx(np.mean(rate[last]))
    assert got["col:arr_field|mean"] == pytest.approx(np.mean([np.mean(arr[i]) for i in last]))
    assert "array" in got["col:arr_field!"] and got["col:absent!"] == "not recorded"
    assert "col:arr_field" not in got and "col:absent" not in got           # never a value for what it lacks


def test_properties_are_tested_on_their_own_scale_with_q_across_them(tmp_path):
    from scipy.stats import ttest_ind
    a = [{"lineage": f"/a{i}"} for i in range(4)]
    b = [{"lineage": f"/b{i}"} for i in range(3)]
    # a positive amount (a ratio), a signed quantity (a difference), and one only group a recorded
    amount = {"/a0": 10.0, "/a1": 12.0, "/a2": 9.0, "/a3": 11.0, "/b0": 20.0, "/b1": 24.0, "/b2": 19.0}
    signed = {"/a0": -1.0, "/a1": 0.5, "/a2": -0.2, "/a3": 0.1, "/b0": 2.0, "/b1": 1.5, "/b2": 2.6}
    only_a = {k: v for k, v in amount.items() if k.startswith("/a")}

    def read_props(x, keys):
        out = {}
        for k, src in (("col:amount", amount), ("col:signed", signed), ("col:only_a", only_a)):
            if x["lineage"] in src:
                out[k] = src[x["lineage"]]
            else:
                out[k + "!"] = "not recorded"
        return out
    spec = cmp_mod.normalize({"name": "p", "groups": [{"name": "a", "samples": a}, {"name": "b", "samples": b}],
                              "properties": ["col:amount", "col:signed", "col:only_a"]})
    used = a + b
    got = cmp_mod.properties(spec, used, ["a"] * 4 + ["b"] * 3, read_props)
    by = {p["key"]: p for p in got["items"]}
    assert by["col:amount"]["scale"] == "ratio" and by["col:signed"]["scale"] == "difference"
    assert by["col:only_a"]["scale"] is None and len(by["col:only_a"]["missing"]) == len(b)
    (c,) = by["col:signed"]["contrasts"]
    want = ttest_ind([signed[x["lineage"]] for x in b], [signed[x["lineage"]] for x in a])   # pooled variance
    assert c["estimate"] == pytest.approx(np.mean([signed[x["lineage"]] for x in b]) - np.mean([signed[x["lineage"]] for x in a]), rel=1e-3)
    assert c["p"] == pytest.approx(want.pvalue, rel=1e-2)
    (r,) = by["col:amount"]["contrasts"]
    ratio = np.exp(np.mean(np.log([amount[x["lineage"]] for x in b])) - np.mean(np.log([amount[x["lineage"]] for x in a])))
    assert r["estimate"] == pytest.approx(ratio, rel=1e-3)
    ps = [by[k]["contrasts"][0]["p"] for k in ("col:amount", "col:signed")]
    assert [by[k]["contrasts"][0]["q"] for k in ("col:amount", "col:signed")] == pytest.approx(stats.bh(np.array(ps)), rel=1e-2)


def test_a_comparison_can_test_only_some_kinds_of_molecule():
    vals = {f"/{g}{i}": _values(g, i) for g in ("wt", "ko") for i in range(3)}
    groups = [{"name": g, "samples": [{"lineage": f"/{g}{i}"} for i in range(3)]} for g in ("wt", "ko")]
    kind = lambda m: "proteins" if int(m[1:].split("[")[0]) % 2 == 0 else "metabolites"   # noqa: E731
    every = cmp_mod.compute({"name": "t", "groups": groups}, lambda x: vals[x["lineage"]], kind_of=kind)
    assert every["kinds"] == [kind(m) for m in every["molecules"]] and "every molecule" in every["methods"]
    some = cmp_mod.compute({"name": "t", "groups": groups, "molecules": ["proteins"]}, lambda x: vals[x["lineage"]], kind_of=kind)
    assert set(some["kinds"]) == {"proteins"} and len(some["molecules"]) == sum(kind(m) == "proteins" for m in BASE)
    assert "only proteins" in some["methods"]
    assert cmp_mod.normalize({"name": "t", "groups": groups, "molecules": cmp_mod.DEFAULT_KINDS})["molecules"] is None
    assert "free" in cmp_mod.normalize({"name": "t", "groups": groups, "molecules": list(cmp_mod.KINDS)})["molecules"]   # asked for
    with pytest.raises(ValueError):
        cmp_mod.normalize({"name": "t", "groups": groups, "molecules": ["lipids"]})


def test_the_minimum_abundance_is_2_unless_the_comparison_says_otherwise():
    spec = {"name": "t", "groups": [{"name": g, "samples": [{"run": g}]} for g in "ab"]}
    assert cmp_mod.normalize(spec)["stats"]["min_mean"] == 2
    assert cmp_mod.normalize({**spec, "stats": {"min_mean": 10}})["stats"]["min_mean"] == 10
    with pytest.raises(ValueError, match="min_mean"):
        cmp_mod.normalize({**spec, "stats": {"min_mean": 0}})


def test_the_methods_say_a_single_run_is_its_one_generation_when_lineages_are_compared_with_runs():
    """A generations window applies to lineages: a single run is the one generation it recorded. Where the two are compared,
    the methods say so; where only one kind is, they say nothing extra."""
    lin = [{"lineage": f"/wt{i}"} for i in range(3)]
    vals = {f"/wt{i}": _values("wt", i) for i in range(3)} | {"run:one": _values("ko", 9), "run:two": _values("wt", 9)}
    read = lambda x: vals[x["lineage"]] if x.get("lineage") else vals[f"run:{x['run']}"]      # noqa: E731
    value = {"first_gen": 2}
    mixed = cmp_mod.compute({"name": "t", "value": value, "groups": [{"name": "wt", "samples": lin},
                                                                      {"name": "ko", "samples": [{"run": "one"}]}]}, read)
    assert "generations 2–last" in mixed["methods"] and "a single run is its one generation" in mixed["methods"]
    row = dict(mixed["methods_rows"])["Value per replicate"]
    assert row.endswith("single runs: their one generation")
    alone = cmp_mod.compute({"name": "t", "value": value, "groups": [{"name": "wt", "samples": lin[:2]},
                                                                      {"name": "ko", "samples": [lin[2]]}]}, read)
    assert "single run" not in alone["methods"] and "single runs" not in dict(alone["methods_rows"])["Value per replicate"]
    runs = cmp_mod.compute({"name": "t", "value": value, "groups": [{"name": "wt", "samples": [{"run": "two"}]},
                                                                     {"name": "ko", "samples": [{"run": "one"}]}]}, read)
    assert "single run is its one generation" not in runs["methods"] and "over the run" in runs["methods"]


def test_the_methods_name_each_single_runs_generation_beside_lineages():
    from types import SimpleNamespace
    from viva_wholecell_explorer import comparison_routes
    runs = {"a1": SimpleNamespace(meta={"generation": 1}), "b": SimpleNamespace(meta={"generation": 3}), "c": SimpleNamespace(meta={})}
    h = SimpleNamespace(_run=lambda q: runs.get(q["run"]))
    spec = {"groups": [{"name": "glucose", "samples": [{"lineage": "/g0"}, {"lineage": "/g1"}]},
                       {"name": "acetate", "samples": [{"run": "a1"}]},
                       {"name": "mixed", "samples": [{"run": "b"}, {"run": "c"}]}]}
    (row,) = comparison_routes._single_runs(h, spec)
    assert row == ["Single runs", "acetate: one run, generation 1; mixed: 2 runs, generation 3, not recorded. "
                                  "The generations window applies to lineages only"]
    assert comparison_routes._single_runs(h, {"groups": [spec["groups"][1], spec["groups"][2]]}) == []     # runs only
    assert comparison_routes._single_runs(h, {"groups": [spec["groups"][0]]}) == []                         # lineages only


def test_a_molecule_a_replicate_did_not_record_is_left_out_of_its_mean_not_counted_as_zero():
    vals = {"a1": {"M[c]": 100.0, "N[c]": 50.0}, "a2": {"N[c]": 50.0}, "a3": {"M[c]": 110.0, "N[c]": 50.0},
            "b1": {"M[c]": 100.0, "N[c]": 50.0}, "b2": {"M[c]": 105.0, "N[c]": 50.0}}
    spec = {"name": "t", "groups": [{"name": g, "samples": [{"run": r} for r in sorted(vals) if r[0] == g]} for g in "ab"]}
    res = cmp_mod.compute(spec, lambda x: vals[x["run"]])
    i, a = res["molecules"].index("M[c]"), [g["name"] for g in res["groups"]].index("a")
    assert res["means"][a][i] == pytest.approx(105) and res["n"][a][i] == 2
    assert [s["molecules"] for s in res["groups"][a]["samples"]] == [2, 1, 2]


def test_only_a_molecule_that_could_not_be_tested_differs_by_its_fold_change_alone():
    from types import SimpleNamespace
    status = np.array([[stats.NO_VARIANCE], [stats.NO_VARIANCE], [stats.TOO_RARE], [stats.MISSING]], dtype=object)
    r = SimpleNamespace(status=status, lfc=np.array([[-2.0], [0.4], [3.0], [np.nan]]), called=lambda: np.zeros((4, 1), int))
    assert cmp_mod.differing(r)[:, 0].tolist() == [-1, 0, 0, 0]


def test_what_is_read_from_a_lineage_is_kept_in_the_index_folder_not_beside_it(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from viva_wholecell_explorer import comparison_routes
    monkeypatch.setattr(comparison_routes, "_volume", lambda h, lin: None)
    monkeypatch.setattr(comparison_routes, "_wanted", lambda h: [])
    lin, idx = _lineage(tmp_path / "lin"), tmp_path / "idx"
    before = sorted(p.name for p in lin.rglob("*"))
    h = SimpleNamespace(models=SimpleNamespace(default=SimpleNamespace(index_dir=str(idx))))
    got, _ = comparison_routes._lineage_values(h, {"lineage": str(lin)}, samples_mod.settings(None))
    assert got["X[c]"] == pytest.approx(_expect()["X[c]"])
    assert sorted(p.name for p in lin.rglob("*")) == before and list((idx / "means").glob("*.json"))


def test_the_quantities_to_compare_include_what_the_catalog_lists_by_name_and_unit():
    from types import SimpleNamespace

    from viva_wholecell_explorer import comparison_routes
    field = {"listener": "mass", "column": "listeners__mass__zz_mass", "area": "Cell", "array": False}
    h = SimpleNamespace(_family=lambda: None, catalog=lambda: {"processes": {}, "listener_fields": [field], "column_units": {field["column"]: "fg"}})
    got = {f["key"]: f for f in comparison_routes.fields(h)}
    assert got["col:listeners__mass__zz_mass"]["unit"] == "fg" and got["col:listeners__mass__zz_mass"]["label"] == "zz mass"
