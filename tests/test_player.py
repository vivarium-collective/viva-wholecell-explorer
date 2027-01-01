"""The Cell player (player_routes.py): what each model declares for it is consistent, and a frame is the tick's
own lists, never another tick's."""
from __future__ import annotations

import pytest
from types import SimpleNamespace

from viva_wholecell_explorer import player_routes
from viva_wholecell_explorer_builders import whole_cell

FAMILIES = ["v2ecoli", "mgen"]


@pytest.mark.parametrize("family", FAMILIES)
def test_what_a_model_declares_for_the_player_names_its_own_quantities(family):
    spec = whole_cell(family)
    keys = {x["key"] for p in spec["panels"] for x in p["series"]} | {x["key"] for x in spec.get("extra") or []}
    cell = spec.get("cell") or {}
    named = [cell.get("volume"), cell.get("division"), cell.get("mass_total"), *(cell.get("machinery") or []),
             *(cell.get("mass_parts") or [])]
    for k in [k for k in named if k]:
        assert k in keys, f"{family}: the player's {k!r} is not one of its declared quantities"
    chrom = spec.get("chromosome") or {}
    for k in ("copied_fraction", "segregated_fraction"):
        if chrom.get(k):
            assert chrom[k] in keys, f"{family}: the chromosome's {k} is not one of its declared quantities"
    for col in player_routes._columns(chrom):
        assert col.startswith("listeners__"), f"{family}: {col!r} is not a recorded listener column"
    layer_keys = [x["key"] for x in (chrom.get("layers") or []) + (chrom.get("events") or [])]
    assert len(layer_keys) == len(set(layer_keys))
    for x in chrom.get("layers") or []:
        if x.get("count"):
            assert x["count"] in keys, f"{family}: the {x['key']!r} layer's count is not one of its declared quantities"


def test_a_list_shorter_than_its_recorded_count_is_not_drawn_as_complete():
    """A layer's list at a tick, against the count the model declares for it: the same length is the tick's list;
    another length (a listener's empty default before it first ran) was not written for that tick."""
    listed = [12, -40, 77]
    assert player_routes._listed_in_full(listed, float(len(listed)))
    assert not player_routes._listed_in_full([], float(len(listed)))            # empty while there are some: unlisted
    assert not player_routes._listed_in_full(listed, float(len(listed) + 2))
    assert player_routes._listed_in_full([], 0.0)                               # truly none: none
    assert player_routes._listed_in_full(listed, None)                          # no count declared: the list stands
    assert player_routes._listed_in_full(listed, float("nan"))                  # count not recorded: cannot say


def test_a_frame_reads_only_its_own_tick():
    import pyarrow as pa
    arrays = {"c": pa.array([[1, -2], [], None, [5]]), "s": pa.array([7, 8, 9, 10])}
    assert player_routes._at(arrays, "c", 0) == [1, -2]
    assert player_routes._at(arrays, "c", 1) == []
    assert player_routes._at(arrays, "c", 2) == []            # nothing listed that tick: an empty list, not another tick's
    assert player_routes._at(arrays, "s", 3) == [10]
    assert player_routes._at(arrays, "absent", 0) is None     # not recorded: None, said by the page


def test_a_followed_step_is_none_where_its_tick_was_not_recorded():
    """One entity's values at the player's ticks: a tick the run did not record is None, never 0, and a quantity
    the run did not record at all is None for the whole."""
    import numpy as np

    values = np.array([[3.0, 0.0, 5.0, 2.0, 7.0], [1.0, 4.0, 0.0, 6.0, 2.0]])     # two entities, five ticks
    recorded = np.array([True, True, False, True, True])

    class Series:
        a = {"k": values}

        def _series(self, key, i):
            return np.where(recorded, values[i], 0.0), recorded.copy()

    idx = np.array([4, 2, 0, 1])                                                  # the player's ticks, in its order
    got = player_routes._ticks_of(Series(), idx, "k", 1)
    assert got == [values[1, j] if recorded[j] else None for j in idx]
    assert got[1] is None                                                         # tick 2 was not recorded: None
    assert player_routes._ticks_of(Series(), idx, "absent", 1) is None            # never recorded: no series at all
    assert player_routes._ticks_of(None, idx, "k", 1) is None


def test_a_complex_is_counted_where_its_copies_are():
    """A complex's copies after each tick: its own species, plus each larger complex it is in (times how many that
    holds), plus active machinery holding it, plus copies bound to promoters when it is a TF; a model table that does
    not say where complexes are gives None, not 0."""
    import numpy as np
    from viva_wholecell_explorer import regulation as regm

    own, bigger, active = np.array([5.0, 3.0, 8.0]), np.array([1.0, 4.0, 0.0]), np.array([2.0, 0.0, 6.0])
    held = 3.0                                                  # copies of the complex in one larger complex

    class Run:
        times = [0.0, 1.0, 2.0]
        n_unique_ticks = 3

        def bulk_counts(self, sid):
            return {"C[c]": own, "BIG[c]": bigger}.get(sid)

        def unique_counts(self, utype):
            return {"machine": active}.get(utype)

    reg = {"tfs": [], "complex_membership": {"C": [["C[c]", 1.0], ["BIG[c]", held]]},
           "complex_machinery": {"C": {"machine": 1.0}}}
    s = regm.ExpressionSeries.__new__(regm.ExpressionSeries)
    s.run, s.reg = Run(), reg
    total, parts = s.complex_total("C")
    assert list(total) == list(own + held * bigger + active)
    assert {p["kind"] for p in parts} == {"free", "complex", "machinery"}
    s.reg = {"tfs": []}                                         # a table built before it said where complexes are
    assert s.complex_total("C") is None


def test_an_rna_is_counted_where_its_copies_are():
    """An RNA gene's RNA after each tick: its own species, its charged form (a tRNA), each complex holding it (times
    how many), and active machinery holding it; a model table that does not say where RNAs are gives None, not 0."""
    import numpy as np
    from viva_wholecell_explorer import regulation as regm

    own, charged, sub, active = np.array([4.0, 1.0, 6.0]), np.array([2.0, 7.0, 3.0]), np.array([0.0, 5.0, 2.0]), np.array([9.0, 2.0, 4.0])

    class Run:
        times = [0.0, 1.0, 2.0]
        n_unique_ticks = 3

        def bulk_counts(self, sid):
            return {"R[c]": own, "charged-R[c]": charged, "SUB[c]": sub}.get(sid)

        def unique_counts(self, utype):
            return {"machine": active}.get(utype)

    held = 2.0
    reg = {"tfs": [], "rna_membership": {"R": [["R[c]", 1.0], ["charged-R[c]", 1.0], ["SUB[c]", held]]},
           "rna_machinery": {"R": {"machine": 1.0}}}
    s = regm.ExpressionSeries.__new__(regm.ExpressionSeries)
    s.run, s.reg = Run(), reg
    total, _ = s.rna_total("R")
    assert list(total) == list(own + charged + held * sub + active)
    assert s.rna_total("NOT-AN-RNA") is None
    s.reg = {"tfs": []}
    assert s.rna_total("R") is None


@pytest.mark.parametrize("family", FAMILIES)
def test_what_a_model_declares_for_each_molecule_names_live_flags_counts_and_fields(family):
    """Each molecule on its own, where a model declares it: each kind has its live flag, the count it must equal,
    and the fields the player reads, all columns of the output; and the paths a recording adds to keep them."""
    pm = (whole_cell(family) or {}).get("per_molecule")
    if not pm:
        pytest.skip(f"{family} declares no per-molecule output")
    assert pm["emit_paths"] and all(isinstance(p, list) and p for p in pm["emit_paths"])
    assert {"rna", "rnap", "ribosome"} <= set(pm["kinds"])
    for k, kind in pm["kinds"].items():
        assert kind["live"].startswith("unique__") and kind["count"].startswith("listeners__"), k
        assert all(c.startswith("unique__") for c in kind["fields"].values()), k


def test_each_molecule_is_read_only_where_its_live_rows_number_what_the_run_counts():
    """Per tick: only live rows (never a free slot), only the followed units' transcripts and the ribosomes on them,
    a transcript still being made placed at its own polymerase, ids as strings; and a tick whose live rows do not
    number the run's own count is unlisted, not drawn from."""
    import pyarrow as pa

    pm = whole_cell("v2ecoli")["per_molecule"]
    K = pm["kinds"]
    big = 2 ** 62                                    # a 64-bit id, beyond what a page's numbers hold exactly
    # two ticks; slot 2 of each array is free (flag 0); the followed unit is 7, another is 3
    rna = {"id": [big + 5, big + 9, 0, big + 1], "unit": [7, 3, 0, 7], "polymerase": [41, 42, 0, 0],
           "length": [900, 400, 0, 2600], "finished": [False, False, False, True], "translatable": [True, True, False, False]}
    rnap = {"id": [42, 41, 0], "coordinate": [-1200, 5300, 0], "domain": [2, 1, 0], "forward": [False, True, False]}
    ribo = {"id": [11, 12, 0, 13], "protein": [4, 8, 0, 4], "mrna": [big + 5, big + 9, 0, big + 1], "position": [30, 60, 0, 2400]}
    live = {"rna": [1, 1, 0, 1], "rnap": [1, 1, 0], "ribosome": [1, 1, 0, 1]}
    cols = {"global_time": [10.0, 20.0]}
    for k, F in (("rna", rna), ("rnap", rnap), ("ribosome", ribo)):
        for f, c in K[k]["fields"].items():
            cols[c] = [F[f], F[f]]
        cols[K[k]["live"]] = [live[k], live[k]]
        n = sum(live[k])
        cols[K[k]["count"]] = [n, n + 1]             # the second tick's count disagrees: unlisted
    table = pa.table(cols)

    class Run:
        def read_history(self, columns):
            return table.select([c for c in columns if c in table.column_names])

    import viva_wholecell_explorer.player_routes as pr
    got = pr._molecule_frames(Run(), pm, {7}, {10.0: 0, 20.0: 1})
    first, second = got[0], got[1]
    assert set(second["unlisted"]) == {"rna", "rnap", "ribosome"} and "rna" not in second
    want = [j for j in range(len(rna["id"])) if live["rna"][j] and rna["unit"][j] == 7]
    assert [r[0] for r in first["rna"]] == [str(rna["id"][j]) for j in want]
    pol = {rnap["id"][j]: j for j in range(len(rnap["id"])) if live["rnap"][j]}
    for r, j in zip(first["rna"], want):
        if rna["finished"][j]:
            assert r[5] is None and r[6] is None
        else:
            p = pol[rna["polymerase"][j]]
            assert (r[5], r[6]) == (rnap["coordinate"][p], rnap["domain"][p])
    on = {str(rna["id"][j]) for j in want}
    assert sorted(x[0] for x in first["ribo"]) == sorted(str(m) for j, m in enumerate(ribo["mrna"]) if live["ribosome"][j] and str(m) in on)


def test_each_finished_transcript_keeps_its_own_ribosomes_at_its_own_tick():
    """The polysome lists: per player tick, the ribosomes on each finished transcript of the followed units, in the
    run's own order; a tick whose lists disagree in length, or hold nothing, is None, never another tick's."""
    import numpy as np
    import pyarrow as pa

    import viva_wholecell_explorer.player_routes as pr

    cols = ("listeners__ribosome_data__mRNA_TU_index", "listeners__ribosome_data__n_ribosomes_on_each_mRNA")
    tus = [[4, 9, 4, 2], [9, 9], [4], None]
    rib = [[7, 3, 12, 5], [1, 6], [8, 2], None]          # tick 2: lengths disagree
    times = [30.0, 10.0, 20.0, 40.0]                      # not in time order
    table = pa.table({"global_time": times, cols[0]: tus, cols[1]: rib})

    class Run:
        name = "synthetic-polysomes"
        def read_history(self, columns):
            return table.select([c for c in columns if c in table.column_names])

    class Series:
        POLYSOME = cols

    run = Run()
    run.times = np.array(sorted(times))
    idx = np.array([2, 0, 1, 3])                          # the player's ticks: rows of run.times, in its own order
    got = pr._polysomes(run, Series(), [4, 9], idx)
    for j, r in enumerate(idx):
        k = times.index(run.times[r])
        ok = tus[k] is not None and rib[k] is not None and len(tus[k]) == len(rib[k])
        for u in (4, 9):
            want = [n for t, n in zip(tus[k], rib[k]) if t == u] if ok else None
            assert got[u][j] == want, (u, j)


def test_the_copies_family_tree_follows_the_run_and_the_models_numbering():
    """The chromosome copies' family tree: a copy being copied at the first tick has, as its two new copies, the two
    lowest-numbered copies above it seen before any new round (its sibling may have gone to the other cell); a round
    started later gets the next numbers above the highest there has been, in pairs, in the order of its parents; and
    where the run kept the model's own list of each copy's children, that list is used."""
    import pyarrow as pa

    import viva_wholecell_explorer.player_routes as pr

    chrom = {"forks": {"coordinate": "fc", "domain": "fd"}, "layers": [{"key": "p", "coordinate": "pc", "domain": "pd"}],
             "tree": {"domains": "td", "children": "tc", "live": "tl"}}
    born, gone = 11, 12                                  # the copy being copied at birth; its sibling went elsewhere
    a, b = born + 3, born + 4                            # its two new copies (the next numbers above, skipping gone)
    fd = [[born], [born], [born, a, b], [a, b]]          # a new round on both new copies at the third tick
    pd = [[born, a, b], [a, b], [a, b], [a, b]]
    top = max(born, gone, a, b)
    table = pa.table({"global_time": [0.0, 1.0, 2.0, 3.0], "fd": fd, "fc": [[0] * len(x) for x in fd], "pd": pd,
                      "pc": [[0] * len(x) for x in pd]})

    class Run:
        name = "synthetic-tree"
        def read_history(self, columns):
            return table.select([c for c in columns if c in table.column_names])

    got = pr._copy_tree(Run(), chrom)
    assert got[a] == born and got[b] == born
    assert gone not in got
    assert {k for k, p in got.items() if p == a} == {top + 1, top + 2}          # the round on a: the first new pair
    assert {k for k, p in got.items() if p == b} == {top + 3, top + 4}          # the round on b: the next pair

    # the run's own list wins where it is kept: here it pairs the later round the other way round from the numbering
    own = {born: [a, b], a: [top + 3, top + 4], b: [top + 1, top + 2]}
    t2 = table.append_column("td", pa.array([list(own)] * 4)).append_column("tc", pa.array([list(own.values())] * 4)) \
        .append_column("tl", pa.array([[1] * len(own)] * 4))
    class Run2(Run):
        name = "synthetic-tree-kept"
        def read_history(self, columns):
            return t2.select([c for c in columns if c in t2.column_names])
    got2 = pr._copy_tree(Run2(), chrom)
    assert got2[a] == born and got2[b] == born
    assert {k for k, p in got2.items() if p == a} == {top + 3, top + 4}
    assert {k for k, p in got2.items() if p == b} == {top + 1, top + 2}


def test_a_run_recorded_with_another_build_is_said_so_not_said_unrecorded(monkeypatch):
    """A run whose listeners are there but whose layout is not known to be this build's: its gene-level steps are
    not read (a build can number genes differently), and the page is told why -- never that the run did not record
    them. A readable run, or one without the listeners, is not that case."""
    from types import SimpleNamespace
    from viva_wholecell_explorer import regulation as regm
    kept = {"yes": True}
    monkeypatch.setattr(regm.ExpressionSeries, "available", staticmethod(lambda run: kept["yes"]))
    h = lambda same: SimpleNamespace(_same_layout=lambda run: same)            # noqa: E731
    run = SimpleNamespace(meta={})
    assert player_routes._other_build(h(False), run)
    assert not player_routes._other_build(h(True), run)
    kept["yes"] = False
    assert not player_routes._other_build(h(False), run), "no listeners kept: it truly did not record them"


@pytest.mark.parametrize("family", FAMILIES)
def test_the_players_meta_gives_every_declared_quantitys_values_and_the_cells_birth(family, monkeypatch):
    """What the page plays from: each quantity the model declares comes back with its values tick by tick, beside
    the run's times and its recorder's start time (the cell's birth, for the clock)."""
    from types import SimpleNamespace
    from viva_wholecell_explorer import run_view
    spec = whole_cell(family)
    keys = [x["key"] for x in run_view.CellSeries.quantities(spec)]
    time = [0.0, 3.0, 1.5 + 3.0, 4.0 + 3.0]                         # uneven steps
    vals = {k: [float(j * (i % 3) - i) for i in range(len(time))] for j, k in enumerate(keys, 1)}   # non-monotone
    start = time[1] * 7.0
    cs = SimpleNamespace(time=time, series=vals, units={k: "" for k in keys})
    monkeypatch.setattr(player_routes, "_spec", lambda h: spec)
    monkeypatch.setattr(player_routes, "_series", lambda h, run, sp: cs)
    monkeypatch.setattr(run_view.CellSeries, "available", staticmethod(lambda run: True))
    run = SimpleNamespace(name="r", meta={"start_time_s": start})
    h = SimpleNamespace(_run=lambda qs: run, _json=lambda body, code=200: body, _replichores=lambda run: None,
                        _model_facts=lambda run: {"genome": {"origin": 7, "length": 9, "before": -1}},
                        _model_name=lambda: family)
    got = player_routes.meta(h, {})
    assert got["time"] == time and got["start_s"] == start
    assert got["genome"] == {"origin": 7, "length": 9, "before": -1}
    assert got["series"] == vals, "a declared quantity's values are missing or changed"


def test_a_followed_molecule_is_where_the_models_index_puts_it_each_compartment_once_in_order():
    """The follow route's ``where``: the compartments of the molecule's species, as its name index lists them, each
    once (a species per compartment), in that order; none for a molecule the index does not have."""
    from types import SimpleNamespace
    species = [("y", "the wall"), ("x", "inside"), ("y", "the wall")]               # out of order, one twice
    entries = {"M": {"compartments": [{"tag": t, "label": lab, "species": f"M[{t}]", "count": 1} for t, lab in species]}}
    h = SimpleNamespace(index=SimpleNamespace(entries=entries))
    want = [{"tag": t, "label": lab} for t, lab in dict.fromkeys(species)]
    assert player_routes._where(h, "M") == want
    assert player_routes._where(h, "not there") == []


@pytest.mark.parametrize("family", FAMILIES)
def test_a_models_envelope_names_each_compartment_once_at_a_layer_the_player_draws(family):
    """What a model declares for the Cell player's envelope: each compartment (by its tag) once, at one of the layers
    the player draws, with a name; the periplasm-like "between" only with both membranes it lies between."""
    env = (whole_cell(family).get("cell") or {}).get("envelope") or []
    tags = [e["tag"] for e in env]
    assert len(tags) == len(set(tags)), f"{family}: a compartment declared twice"
    for e in env:
        assert e["at"] in {"outer", "between", "inner", "envelope", "outside"}, e
        assert e.get("label"), e
    ats = {e["at"] for e in env}
    if "between" in ats:
        assert {"outer", "inner"} <= ats, f"{family}: a layer between membranes it does not declare"


@pytest.mark.parametrize("family", FAMILIES)
def test_a_models_cell_shape_is_a_rod_of_a_positive_width_where_it_declares_one(family):
    """What a model declares of its cell's shape for the Cell player: a rod (a capsule of fixed width that grows by
    lengthening) of a width in µm above zero; a model that declares none is drawn as before."""
    shape = (whole_cell(family).get("cell") or {}).get("shape")
    if shape is None:
        return
    assert shape.get("kind") == "rod" and shape.get("width_um", 0) > 0, shape


@pytest.mark.parametrize("family", FAMILIES)
def test_a_models_slice_names_its_own_quantities_and_layers_with_sizes(family):
    """What a model declares for the Cell player's slice: a thickness above zero, only with a rod's shape (the slice's
    share of the volume needs its width); each thing drawn in it one of its declared quantities, or one of its
    chromosome's layers, with a look the player draws and a size across above zero; its nucleoids and forks counted
    by declared quantities."""
    spec = whole_cell(family)
    cell = spec.get("cell") or {}
    sl = cell.get("slice")
    if sl is None:
        return
    assert sl.get("thickness_nm", 0) > 0, sl
    assert (cell.get("shape") or {}).get("kind") == "rod", f"{family}: a slice declared without a rod's shape"
    keys = {x["key"] for p in spec["panels"] for x in p["series"]} | {x["key"] for x in spec.get("extra") or []}
    layers = {x["key"] for x in (spec.get("chromosome") or {}).get("layers") or []}
    for k in ("nucleoids", "forks"):
        if sl.get(k):
            assert sl[k] in keys, f"{family}: the slice's {k} ({sl[k]!r}) is not one of its declared quantities"
    things = (sl.get("cytoplasm") or []) + (sl.get("on_dna") or [])
    assert things, f"{family}: a slice with nothing drawn in it"
    for d in things:
        assert d.get("look") in {"ribosome", "polymerase", "factor"}, d
        assert d.get("nm", 0) > 0, d
        assert d.get("key") or d.get("layer"), f"{family}: each thing is counted by a quantity or a layer: {d}"
        if d.get("key"):
            assert d["key"] in keys, f"{family}: the slice's {d['key']!r} is not one of its declared quantities"
        if d.get("layer"):
            assert d in (sl.get("on_dna") or []), f"{family}: a chromosome layer drawn off the DNA: {d}"
            assert d["layer"] in layers, f"{family}: the slice's layer {d['layer']!r} is not one of its chromosome's"


@pytest.mark.parametrize("family", FAMILIES)
def test_a_models_process_pictures_name_a_recorded_column_a_reaction_type_and_a_picture(family):
    """What a model declares for the Cell player's Process card: each process once, with a label, a picture the player
    draws, the type of its reactions, the listener column of their events (a binding: of its molecules' rates, and what
    lists those molecules), and the process's name in the run's record."""
    procs = whole_cell(family).get("processes") or []
    keys = [p["key"] for p in procs]
    assert len(keys) == len(set(keys)), f"{family}: a process declared twice"
    for p in procs:
        assert p.get("label") and p.get("picture") in {"assembly", "binding", "relay", "occupancy", "sites", "track", "template", "rounds", "pieces"}, p
        assert p.get("writer"), p
        if p["picture"] == "occupancy":          # factors on their sites: listener columns, one value per factor
            assert p.get("factors") and p.get("release"), p
            for k in ("chance", "sites", "bound", "site_copies"):
                assert str(p.get(k)).startswith("listeners__"), f"{family}: {p['key']}'s {k} is not a listener column"
            layers = {x["key"]: x for x in (whole_cell(family).get("chromosome") or {}).get("layers") or []}
            assert {"unit", "which"} <= set(layers[p["layer"]]), f"{family}: {p['key']}'s layer does not say which is where"
            continue
        if p["picture"] == "sites":              # a protein on its sites: listener columns, one entry per site
            assert set(p["columns"]) == {"coordinate", "domain", "pool", "form"} and p.get("unbound") and len(p["site"]) == 2, p
            assert all(str(c).startswith("listeners__") for c in [*p["columns"].values(), p["total"]]), p
            forms = [f["value"] for f in p["forms"]]
            assert 0 not in forms and len(set(forms)) == len(forms), f"{family}: 0 is an empty site"
            assert all(set(q["forms"]) <= set(forms) for q in p["pools"]) and sum(bool(q.get("per_origin")) for q in p["pools"]) <= 1
            assert p["origins"] in {x["key"] for q in whole_cell(family)["panels"] for x in q["series"]}, p
            continue
        if p["picture"] == "track":              # polymerases on a unit: a chromosome layer that can say which unit each is on
            assert "makes" not in p or len(p["makes"]) == 2, p
            assert len(p["what"]) == 2 and all(c["column"].startswith("listeners__") and c["label"] for c in p["cell"]), p
            layers = {x["key"]: x for x in (whole_cell(family).get("chromosome") or {}).get("layers") or []}
            assert {"id", "initiations", "count"} <= set(layers[p["layer"]]), f"{family}: {p['key']}'s layer does not say what is where"
            continue
        if p["picture"] == "rounds":             # rounds of replication: the chromosome's forks, and what starts one
            assert (whole_cell(family)["chromosome"].get("forks") or {}).get("coordinate"), p
            assert p["origins"] in {x["key"] for q in whole_cell(family)["panels"] for x in q["series"]}, p
            assert p["starts"] and not p["starts"][-1].get("where"), f"{family}: no start for a run without the settings"
            for x in p["starts"]:
                if x["by"] == "sites":
                    q = next(q for q in procs if q["key"] == x["process"])
                    assert next(g for g in q["pools"] if g["value"] == x["pool"]).get("per_origin") and x["called"], x
                    assert x["form"] in [f["value"] for f in q["forms"]] and x["hold"] and x["delay"], x
                else:
                    assert x["by"] == "share" and x["what"] and x["needed"], x
                    assert all(str(x[k]).startswith("listeners__") for k in ("share", "needed")), x
            continue
        if p["picture"] == "pieces":             # RNAs cut into mature ones: two listener columns, and the enzymes' order
            assert all(str(p[k]).startswith("listeners__") for k in ("enzymes", "trimmed")) and p["enzymes_of"], p
            continue
        if p["picture"] == "template":           # ribosomes on mRNAs: listener columns, and what to know of how the model does it
            assert len(p["what"]) == 2 and str(p["lost"]).startswith("listeners__"), p
            assert all(c["column"].startswith("listeners__") and c["label"] for c in p["cell"]), p
            if p.get("fate"):                    # what becomes of the proteins: who degrades them, and what to know of it
                assert p["fate"]["writer"] and str(p["fate"]["used"]).startswith("listeners__") and all(p["fate"]["notes"]), p
            continue
        assert p.get("reactions"), p
        if p["picture"] == "relay":              # no listener: read from the run's record, its systems from the model facts
            assert p.get("systems"), f"{family}: {p['key']} does not say which facts list its systems"
            assert {"name", "mark", "with", "without", "gained", "lost"} <= set(p.get("group") or {}), p
            continue
        col = p.get("events" if p["picture"] == "assembly" else "rates")
        assert str(col).startswith("listeners__"), f"{family}: {p['key']}'s events are not a listener column"
        assert p["picture"] != "binding" or p.get("rates_of"), f"{family}: {p['key']} does not say what its rates are of"


def test_a_processs_events_are_read_at_each_of_the_players_ticks_and_unrecorded_ones_said():
    """The events of each reaction, as the run's listener wrote them, at each of the player's ticks, matched by time; a
    tick whose row is missing (or of another length) is said not recorded, not 0."""
    import pyarrow as pa

    class Run:
        name = "fake-events"

        def read_history(self, columns):
            return pa.table({"global_time": [0.0, 1.0, 3.0],
                             "listeners__x__events": [[1, 0], [2, 5], [0, 1, 9]]})

    P = {"key": "k", "events": "listeners__x__events"}
    player_routes._EVENTS.pop(("fake-events", "k"), None)
    E = player_routes._events(None, Run(), P, 4, [0.0, 1.0, 2.0, 3.0])
    assert E["rec"].tolist() == [[True, True], [True, True], [False, False], [False, False]]
    assert E["ev"][:2].tolist() == [[1, 0], [2, 5]]


def test_what_the_events_say_a_process_did_to_a_species_sums_each_reaction_by_its_stoichiometry():
    """A complex that one reaction makes and another uses (a larger complex built from it): the events say the process
    changed it by (made × its coefficient) + (used × its coefficient there); a tick not recorded counts nothing."""
    import numpy as np
    reactions = {"make": {"stoich": {"A": -2, "AA": 1}}, "use": {"stoich": {"AA": -1, "B": -1, "AAB": 1}},
                 "other": {"stoich": {"C": -1, "CC": 1}}}
    rids = ["make", "use", "other"]
    ev = np.array([[3, 1, 7], [0, 2, 1], [-1, -1, -1]])
    rec = ev >= 0
    assert player_routes._by_events(ev, rec, rids, reactions, "AA").tolist() == [2.0, -2.0, 0.0]
    assert player_routes._by_events(ev, rec, rids, reactions, "AA", but="make").tolist() == [-1.0, -2.0, 0.0]
    assert player_routes._by_events(ev, rec, rids, reactions, "A").tolist() == [-6.0, 0.0, 0.0]


# a binding network with each case: P binds L (PL is that reaction's alone); D binds two ligands, and the form with the
# first is also used up by a third reaction, so what is each one's alone differs
_BIND = {"bind": {"stoich": {"P": -1, "L": -2, "PL": 1}}, "with_t": {"stoich": {"D": -1, "T": -1, "DT": 1}},
         "with_u": {"stoich": {"D": -1, "U": -2, "DU": 1}}, "turn": {"stoich": {"DT": -1, "DU": 1, "H": 1}}}
_BIND_P = {"key": "b", "picture": "binding", "writer": "binder", "rates": "listeners__b__rates", "rates_of": "made"}
_BIND_NET = [[3, 2, 0, 1], [-2, 0, -1, 0], [0, -4, 5, 2], [1, 1, 1, 0]]      # ticks x reactions, forward − back


def _bind_run(name, record, step=1.0, times=None, spoil=None):
    """A run of that network: its own record of each molecule's change, or only the listener's rates."""
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    net, made = np.array(_BIND_NET, dtype=float), ["PL", "DT", "DU", "H"]
    times = times or [step * i for i in range(len(net))]
    change = {sp: sum(net[:, j] * r["stoich"].get(sp, 0) for j, r in enumerate(_BIND.values()))
              for sp in {s for r in _BIND.values() for s in r["stoich"]}}
    if spoil:
        change[spoil[0]][spoil[1]] = spoil[2]
    rates = [[change[sp][i] / step for sp in made] for i in range(len(net))]
    run = SimpleNamespace(name=name, times=times, writers=[{"path": "cell/binder"}] if record else [],
                          writer_delta=lambda sp, w: change.get(sp),
                          read_history=lambda cols: pa.table({"global_time": times, "listeners__b__rates": rates}))
    h = SimpleNamespace(index=SimpleNamespace(reactions=_BIND), _model_facts=lambda r: {"ids": {"made": made}})
    player_routes._EVENTS.pop((name, "b"), None)
    return player_routes._net_events(h, run, _BIND_P, list(_BIND), times)


def test_net_events_are_read_from_a_molecule_that_is_the_reactions_alone():
    """Forward and back, each reaction's own count: never from a molecule another reaction also changes."""
    E = _bind_run("bind-record", record=True)
    assert E["source"] == "record" and E["rec"].all()
    assert E["ev"].tolist() == _BIND_NET
    for r, sp in zip(_BIND, E["basis"]):
        assert [q for q in _BIND if sp in _BIND[q]["stoich"]] == [r]


@pytest.mark.parametrize("step", [1.0, 2.0])
def test_net_events_from_the_listeners_rates_agree_and_the_inseparable_ones_are_not_recorded(step):
    """Without the run's own record: rate × time step, for the reactions with a listed molecule of their own; the others
    (every listed molecule shared) are not recorded, never split between reactions."""
    E = _bind_run(f"bind-listener-{step}", record=False, step=step)
    assert E["source"] == "listener"
    assert E["basis"] == ["PL", None, None, "H"]
    for j, sp in enumerate(E["basis"]):
        assert E["rec"][:, j].all() == (sp is not None) and E["rec"][:, j].any() == (sp is not None)
        if sp:
            assert E["ev"][:, j].tolist() == [row[j] for row in _BIND_NET]


def test_a_change_that_is_not_a_whole_number_of_events_is_not_recorded_rather_than_rounded():
    E = _bind_run("bind-half", record=True, spoil=("PL", 1, 0.5))
    assert E["rec"][:, 0].tolist() == [True, False, True, True] and E["rec"][:, 1:].all()


def test_rates_over_time_steps_of_different_lengths_are_not_turned_into_events():
    E = _bind_run("bind-uneven", record=False, times=[0.0, 1.0, 3.0, 4.0])
    assert "not all the same length" in E["why"]


def test_a_reaction_is_named_by_what_it_makes_that_is_not_a_small_molecule():
    from types import SimpleNamespace
    h = SimpleNamespace(index=SimpleNamespace(entries={"pi": {"kind": "metabolite"}, "X": {"kind": "protein"}}))
    assert player_routes._main_product(h, [{"id": "pi"}, {"id": "X"}])["id"] == "X"
    assert player_routes._main_product(h, [{"id": "pi"}])["id"] == "pi"
    assert player_routes._main_product(h, []) is None


# a relay: a sensor in two states (its ligand bound or not) and a regulator, each with a form with the group and one without
_RELAY = {"key": "r", "label": "Relays", "picture": "relay", "writer": "relayer", "systems": "relays",
          "group": {"name": "phosphate", "mark": "~P"}}
_RELAY_SYS = [{"id": "R", "reactions": ["pass"], "idle": [{"of": "S", "name": "Sen", "off": "SX", "ligand": "X"}], "proteins": [
    {"role": "sensor", "name": "Sen", "off": "SL", "on": "SLp", "ligand": "L"},
    {"role": "sensor", "name": "Sen", "off": "S", "on": "Sp", "ligand": None},
    {"role": "regulator", "name": None, "off": "R", "on": "Rp", "ligand": None}]},
    {"id": "Q", "reactions": [], "proteins": [{"role": "sensor", "name": "Qen", "off": "T", "on": "Tp", "ligand": None},
                                              {"role": "regulator", "name": "Q", "off": "Q", "on": "Qp", "ligand": None}]}]
_RELAY_ON = {"SLp": [2, 0, -1, 0], "Sp": [0, 0, 0, 0], "Rp": [5, -3, 0, 4], "Tp": [0, 0, 0, 0], "Qp": [0, 0, 1, 0]}


def _relay_reply(record=True, spoil=None, **qs):
    """The route's reply for a run of those systems: what the process did to one form, the opposite to the other."""
    import numpy as np
    from types import SimpleNamespace
    change = {"relayer": {sp: np.array(v, dtype=float) for sp, v in _RELAY_ON.items()}, "maker": {"R": np.array([0, 7, 0, 0.0])}}
    change["relayer"].update({sp[:-1]: -v for sp, v in list(change["relayer"].items())})
    if spoil:
        change["relayer"][spoil[0]][spoil[1]] += 1
    n = len(_RELAY_ON["Rp"])
    run = SimpleNamespace(
        name="relay", times=list(range(n)),
        writers=[{"path": "cell/relayer", "label": "relayer"}, {"path": "cell/maker", "label": "maker"}] if record else [],
        writer_delta=lambda sp, w: change[w].get(sp),
        bulk_counts=lambda sp: 100 + np.cumsum(sum(c.get(sp, np.zeros(n)) for c in change.values())))
    h = SimpleNamespace(
        index=SimpleNamespace(reactions={}, _participant=lambda sp: {"species": sp, "short": sp.lower(), "name": f"full {sp}"}),
        _model_of=lambda r: SimpleNamespace(facts=lambda: {"relays": {"systems": _RELAY_SYS}}), _model_name=lambda: "m",
        _cell_cache={"relay": SimpleNamespace(time=[float(t) for t in range(n)] + [float(n)])}, _family=lambda: "v2ecoli",
        _json=lambda body, status=200: (status, body))
    return player_routes._relay(h, run, _RELAY, qs)


def test_a_relays_net_changes_are_each_proteins_own_and_an_unrecorded_tick_is_null():
    status, D = _relay_reply(id="R")
    assert status == 200
    for p in D["proteins"]:
        assert p["events"] == [*_RELAY_ON[p["on"]["species"]], None]            # the player's last tick: not in the record
        assert p["on"]["count"][-1] is None and p["off"]["count"][-1] is None
    assert D["check"] == {"ticks": len(_RELAY_ON["Rp"]), "agree": len(_RELAY_ON["Rp"])}
    reg = D["proteins"][-1]
    assert reg["role"] == "regulator" and [o["writer"] for o in reg["others"]] == ["maker"]      # not the process itself
    # a count's change from tick to tick is this process's and the others', together
    for f, sign in (("on", 1), ("off", -1)):
        c = reg[f]["count"]
        for t in range(1, len(c) - 1):
            assert c[t] - c[t - 1] == sign * reg["events"][t] + sum((o[f] or [0] * len(c))[t] for o in reg["others"])


def test_a_relays_proteins_are_named_with_their_ligand_and_by_the_index_where_the_model_gives_no_name():
    _, D = _relay_reply(id="R")
    assert [p["name"] for p in D["proteins"]] == ["l-bound Sen", "Sen", "r"]


def test_a_relay_whose_two_forms_do_not_mirror_each_other_says_at_how_many_ticks():
    _, D = _relay_reply(spoil=("Rp", 1), id="R")
    assert D["check"]["ticks"] - D["check"]["agree"] == 1


def test_relays_are_listed_by_how_much_they_changed_with_the_regulators_gains_and_losses():
    _, L = _relay_reply()
    assert [r["id"] for r in L["reactions"]] == ["R", "Q"]
    r = L["reactions"][0]
    assert r["made"] == "Sen → r"                                               # one sensor, though it has two states
    assert r["formed"] == sum(x for x in _RELAY_ON["Rp"] if x > 0) and r["back"] == -sum(x for x in _RELAY_ON["Rp"] if x < 0)


def test_a_run_without_a_record_of_each_processs_changes_says_so_for_a_relay():
    status, D = _relay_reply(record=False, id="R")
    assert status == 404 and "no record" in D["error"] and "proteins" not in D


def test_a_relays_switched_off_sensor_is_given_with_its_count_and_the_sensor_it_is_a_form_of():
    _, D = _relay_reply(id="R")
    (d,) = D["idle"]
    assert d["name"] == "x-bound Sen" and D["proteins"][d["of"]]["off"]["species"] == "S"
    assert len(d["count"]) == len(D["events"]) and d["count"][-1] is None
    assert _relay_reply(id="Q")[1]["idle"] == []


# an occupancy: two factors over five ticks. A has an inactive form and two units; B is always active, with one unit.
# The run's record: each tick the bound copies are released, the process binds anew, and a fork may take one off
_OCC = {"key": "o", "label": "Occupancy", "picture": "occupancy", "writer": "binder", "release": "releaser", "factors": "occ",
        "layer": "tf", "chance": "chance", "sites": "sites", "bound": "bound", "site_copies": "copies"}
_OCC_ACTIVE, _OCC_INACTIVE = [6, 6, 3, 0], [2, 6, 9, 9]                       # when the process runs
_OCC_BOUND, _OCC_FORK, _OCC_SITES = [3, 2, 1, 0], [0, 1, 0, 0], [4, 4, 5, 5]


def _occ_reply(record=True, said=None, chance=None, **qs):
    """The route's reply: the listener's columns (their first row empty: the process had not run) and the run's record."""
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    left = [b - f for b, f in zip(_OCC_BOUND, _OCC_FORK)]                      # bound at the end of each tick
    share = [a / (a + i) if a else 0.0 for a, i in zip(_OCC_ACTIVE, _OCC_INACTIVE)]
    t = pa.table({
        "global_time": [0.0, 1.0, 2.0, 3.0, 4.0],
        "chance": [[]] + [[c, 1.0] for c in chance or share], "sites": [[]] + [[n, 2] for n in _OCC_SITES],
        "bound": [[]] + [[b, 2] for b in said or _OCC_BOUND], "copies": [[]] + [[2, 2, 1]] * 4,
        "u": [[]] + [[0] * n + [2, 2] for n in left], "w": [[]] + [[0] * n + [1, 1] for n in left],
        "c": [[]] + [[10] * n + [30, 30] for n in left]})
    d = lambda v: np.array([0, *v], dtype=float)                               # noqa: E731
    change = {"releaser": {"A": d([0, *left[:-1]])}, "binder": {"A": -d(_OCC_BOUND), "B": -d([2] * 4)},
              "fork": {"A": d(_OCC_FORK)}}
    after = {"A": d(np.subtract(_OCC_ACTIVE, left)), "A0": d(_OCC_INACTIVE), "B": d([5] * 4)}
    paths = ["cell/releaser", "cell/binder", "cell/fork"] if record else []
    name = f"occ-{record}-{said}-{chance}"
    run = SimpleNamespace(name=name, times=[0.0, 1.0, 2.0, 3.0, 4.0], writers=[{"path": x, "label": x[5:]} for x in paths],
                          read_history=lambda columns: t.select([c for c in columns if c in t.column_names]),
                          writer_delta=lambda sp, w: change[w].get(sp), bulk_counts=lambda sp: after.get(sp))
    unit = lambda i, b: {"id": f"U{i}[c]", "coordinate": 10 * (i + 1), "basal_prob": b}                       # noqa: E731
    reg = {"tus": [unit(0, 0.5), unit(1, 0.0), unit(2, 0.1)], "tfs": [
        {"id": "A", "gene": "abcD", "targets": [{"tu": 0, "delta": -0.1, "fold_bound": 0.8}, {"tu": 1, "delta": 0.2, "fold_bound": 1.2}]},
        {"id": "B", "gene": None, "targets": [{"tu": 2, "delta": 0.0, "fold_bound": 1.0}]}]}
    facts = {"occ": {"factors": [{"id": "A", "active": "A", "inactive": "A0"}, {"id": "B", "active": "B", "inactive": None}]}}
    h = SimpleNamespace(
        index=SimpleNamespace(entries={"U0": {"short": "unit zero"}}, _participant=lambda sp: {"species": sp, "short": sp, "name": sp}),
        _model_of=lambda r: SimpleNamespace(facts=lambda: facts, regulation=lambda: reg), _model_name=lambda: "m",
        _cell_cache={name: SimpleNamespace(time=[0.0, 1.0, 2.0, 3.0, 4.0, 5.0])}, _family=lambda: "v2ecoli",
        _json=lambda body, status=200: (status, body))
    spec = {"chromosome": {"layers": [{"key": "tf", "coordinate": "c", "unit": "u", "which": "w"}]},
            "promoter_moves": {"processes": ["binder", "releaser", "fork"]}}
    from unittest import mock
    with mock.patch.object(player_routes, "_spec", lambda h: spec), \
            mock.patch.object(player_routes, "_series", lambda h, run, spec: h._cell_cache[run.name]):
        return player_routes._occupancy(h, run, _OCC, qs)


def test_a_factors_copies_chance_and_sites_are_those_at_the_moment_it_binds_and_unrecorded_ticks_null():
    status, D = _occ_reply(id="A")
    assert status == 200 and D["name"] == "AbcD"
    pad = lambda v: [None, *v, None]                 # noqa: E731 -- before the process first ran; after the record ends
    assert D["active"]["count"] == pad(_OCC_ACTIVE) and D["inactive"]["count"] == pad(_OCC_INACTIVE)
    assert D["bound"] == pad(_OCC_BOUND) and D["sites"] == pad(_OCC_SITES)
    assert [x["writer"] for x in D["removed"]] == ["fork"] and D["removed"][0]["count"] == pad(_OCC_FORK)
    n = len(_OCC_BOUND)
    assert D["check"] == {"ticks": n, "agree": n, "chance_ticks": n, "chance_agree": n}
    # what is released at a tick is what was still bound at the end of the one before
    assert D["released"][2:-1] == [b - f for b, f in zip(_OCC_BOUND, _OCC_FORK)][:-1]


def test_a_factors_units_say_how_many_copies_are_bound_and_what_binding_does_the_largest_change_first():
    _, D = _occ_reply(id="A")
    by = {u["id"]: u for u in D["units"]}
    assert list(by) == ["U0", "U1"]                  # the largest change first, whichever way
    assert by["U1"]["fold"] == 1.2 and by["U0"]["fold"] == 0.8 and by["U0"]["name"] == "unit zero"
    assert by["U0"]["bound"] == [None, *(b - f for b, f in zip(_OCC_BOUND, _OCC_FORK)), None]
    assert by["U1"]["bound"] == [None, 0, 0, 0, 0, None] and by["U1"]["copies"] == [None, 2, 2, 2, 2, None]
    assert (D["raises"], D["lowers"], D["n_units"]) == (1, 1, 2)
    assert [p[:2] for p in D["places"]] == [[0, 10], [1, 20]]


def test_a_factor_always_active_has_no_inactive_form_and_its_chance_still_checks():
    _, D = _occ_reply(id="B")
    assert D["inactive"] is None and D["name"] == "B" and D["raises"] == D["lowers"] == 0
    assert D["check"]["chance_ticks"] == D["check"]["chance_agree"] > 0


def test_a_listener_that_disagrees_with_the_record_or_a_chance_that_is_not_the_active_share_is_counted():
    _, D = _occ_reply(said=[_OCC_BOUND[0] + 1, *_OCC_BOUND[1:]], id="A")
    assert D["check"]["ticks"] - D["check"]["agree"] == 1 and D["bound"][1] == _OCC_BOUND[0]    # the record's number is shown
    _, D = _occ_reply(chance=[0.123, *(a / (a + i) if a else 0.0 for a, i in zip(_OCC_ACTIVE[1:], _OCC_INACTIVE[1:]))], id="A")
    assert D["check"]["chance_ticks"] - D["check"]["chance_agree"] == 1


def test_factors_are_listed_by_how_many_promoters_they_were_bound_to_and_a_run_without_a_record_says_so():
    _, L = _occ_reply()
    assert [r["id"] for r in L["reactions"]] == ["B", "A"]
    a = L["reactions"][1]
    assert a["bound"] == round(sum(_OCC_BOUND) / len(_OCC_BOUND), 3) and a["sites"] == sum(_OCC_SITES) / len(_OCC_SITES)
    status, D = _occ_reply(record=False)
    assert status == 404 and "no record" in D["error"] and "reactions" not in D


# sites: a protein with two forms on two groups of sites, the second counted at each origin. Four ticks; at the third a
# fork passes a filled site of the first group (two empty ones in its place) and the origin is replicated
_SI = {"key": "s", "label": "Sites", "picture": "sites", "writer": "binder", "releases": ["fork"], "what": "Pro", "site": ["box", "boxes"],
       "columns": {"coordinate": "x", "domain": "d", "pool": "p", "form": "f"}, "total": "n", "origins": "ori",
       "forms": [{"value": 1, "species": "T", "label": "Pro-T"}, {"value": 2, "species": "D", "label": "Pro-D"}],
       "pools": [{"value": 0, "label": "far", "forms": [1, 2]}, {"value": 1, "label": "near", "forms": [1], "per_origin": True}],
       "unbound": "the steps were off"}
_SI_ROWS = [  # (coordinate, domain, pool, form) of every site at each tick
    [(50, 0, 0, 0), (90, 0, 0, 2), (1, 0, 1, 0), (2, 0, 1, 0)],
    [(50, 0, 0, 1), (90, 0, 0, 2), (1, 0, 1, 1), (2, 0, 1, 0)],
    [(50, 1, 0, 0), (50, 2, 0, 0), (90, 0, 0, 2), (1, 1, 1, 1), (2, 1, 1, 1), (1, 2, 1, 0), (2, 2, 1, 0)],
    [(50, 1, 0, 0), (50, 2, 0, 2), (90, 0, 0, 2), (1, 1, 1, 0), (2, 1, 1, 0), (1, 2, 1, 1), (2, 2, 1, 0)]]
_SI_FREE = {"T": [9, 7, 7, 8], "D": [5, 5, 5, 4]}                              # after each tick
_SI_TOOK = {"binder": {"T": [0, -2, -1, 1], "D": [0, 0, 0, -1]}, "fork": {"T": [0, 0, 1, 0]}}


def _sites_run(name, rows=None, record=True, drop=(), total=None):
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    rows = rows or _SI_ROWS
    t = pa.table({"global_time": [float(k) for k in range(len(rows))], "n": total or [r and len(r) for r in rows],
                  **{c: [r and [s[j] for s in r] for r in rows] for j, c in enumerate("xdpf")}})
    change = {w: {sp: np.array(v, dtype=float) for sp, v in d.items()} for w, d in _SI_TOOK.items()}
    return SimpleNamespace(name=name, times=[float(k) for k in range(len(rows))],
                           writers=[{"path": f"cell/{w}"} for w in change] if record else [],
                           read_history=lambda columns: t.select([c for c in columns if c in t.column_names and c not in drop]),
                           writer_delta=lambda sp, w: change[w].get(sp) if record else None,
                           bulk_counts=lambda sp: np.array(_SI_FREE[sp]))


def _sites_reply(run, **qs):
    import numpy as np
    from types import SimpleNamespace
    from unittest import mock
    cs = SimpleNamespace(time=[*run.times, 9.0], series={"ori": np.array([1.0, 1.0, 2.0, 2.0, np.nan])})     # 9.0: not kept
    h = SimpleNamespace(index=SimpleNamespace(_participant=lambda sp: {"species": sp, "name": f"full {sp}"}),
                        _json=lambda body, status=200: (status, body))
    with mock.patch.object(player_routes, "_spec", lambda h: {}), mock.patch.object(player_routes, "_series", lambda *a: cs):
        return player_routes._sites(h, run, _SI, qs)


# rounds: ten ticks. A round there from the start ends at tick 3 (its two arms not the same length); at tick 4 one starts on
# both copies; tick 6 is not recorded
_RO_FORKS = [[(0, 60), (0, -60)], [(0, 80), (0, -80)], [(0, 100)], [], *[[(d, s * x) for d in (1, 2) for s in (1, -1)] for x in (0, 20)],
             None, *[[(d, s * x) for d in (1, 2) for s in (1, -1)] for x in (60, 80, 100)]]
_RO_CHROM = {"forks": {"coordinate": "c", "domain": "d"}}


def _rounds_reply(name, forks=None, share=(.7, .8, .9, .95, 1.0, .5, .6, .7, .8, .9), needed=100., settings=None, sites=None, starts=None, **qs):
    """What the card is told of a run with these forks; sites: at each tick the (copy, filled) of an origin's sites."""
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    from unittest import mock
    forks = _RO_FORKS if forks is None else forks
    n, kept = len(forks), [k for k, f in enumerate(forks) if f is not None]
    cols = {"global_time": [float(k) for k in kept], "c": pa.array([[x for _, x in forks[k]] for k in kept], pa.list_(pa.int64())),
            "d": pa.array([[d for d, _ in forks[k]] for k in kept], pa.list_(pa.int64()))}
    if share is not None:
        cols |= {"s": [share[k] for k in kept], "need": [needed] * len(kept)}
    if sites:
        cols |= {k: [[(x[0], 0, x[1], 5)[j] for x in sites[t]] for t in kept] for j, k in enumerate(("bd", "bp", "bf", "bc"))}
        cols["bn"] = [len(sites[k]) for k in kept]
    t = pa.table(cols)
    run = SimpleNamespace(name=name, meta={"settings": settings or {}}, times=[float(k) for k in range(n)],
                          read_history=lambda want: t.select([c for c in want if c in t.column_names]))
    box = {"key": "b", "label": "Boxes", "what": "Pro", "site": ["box", "boxes"], "total": "bn", "forms": [{"value": 1, "label": "Pro-T"}],
           "columns": {"coordinate": "bc", "domain": "bd", "pool": "bp", "form": "bf"}, "pools": [{"value": 0, "label": "near", "per_origin": True}]}
    P = {"key": "r", "label": "Rounds", "picture": "rounds", "writer": "w", "origins": "ori", "starts": starts or [
        {"by": "sites", "where": {"BY_SITES": ["1"]}, "process": "b", "pool": 0, "form": 1, "called": "near boxes", "hold": "HOLD", "delay": "WAIT"},
        {"by": "share", "share": "s", "needed": "need", "what": "mass", "unit": "fg"}]}
    cs = SimpleNamespace(time=run.times, series={"ori": np.array([2.0] * 4 + [4.0] * (n - 5) + [np.nan])})
    h = SimpleNamespace(_json=lambda body, status=200: (status, body))
    with mock.patch.object(player_routes, "_spec", lambda h: {"chromosome": _RO_CHROM, "processes": [box]}), \
            mock.patch.object(player_routes, "_series", lambda *a: cs):
        return player_routes._rounds(h, run, P, {"id": "r", **qs})


def test_forks_that_start_together_are_one_round_on_every_copy_that_has_them():
    """Its start and end, the copies being replicated, and how far each fork has gone: one that has finished before the
    other, and a tick the run did not record, are said missing, not 0."""
    status, D = _rounds_reply("ro-a")
    assert status == 200 and len(D["rounds"]) == 2
    a, b = D["rounds"]
    assert (a["start"], a["end"], a["copies"], a["up"], a["down"]) == (None, 3, [0], [60, 80, 100], [60, 80, None])
    assert (b["start"], b["end"], b["copies"], b["first"], b["apart"]) == (4, None, [1, 2], 4, 0)
    assert b["up"] == b["down"] == [0, 20, None, 60, 80, 100]
    assert D["started"] == 1 and D["origins"] == [2] * 4 + [4] * 5 + [None]


def test_rounds_that_start_at_different_ticks_or_are_at_different_places_at_first_are_told_apart():
    forks = [[(0, 90), (0, -90), (1, 30), (1, -30), (2, 30), (2, -30)]] + [[(3, x), (3, -x)] for x in (0, 10)] + [[(3, 20), (3, -20), (4, 0), (4, 0)]]
    _, D = _rounds_reply("ro-b", forks=forks, share=[.5] * 4)
    assert [(r["start"], r["copies"]) for r in D["rounds"]] == [(None, [0]), (None, [1, 2]), (1, [3]), (3, [4])]
    assert _rounds_reply("ro-b2", forks=[[], [], []], share=[.5] * 3)[1]["rounds"] == []


def test_a_round_by_mass_is_checked_against_the_tick_the_mass_was_reached():
    _, D = _rounds_reply("ro-c")
    T = D["trigger"]
    assert T["by"] == "share" and T["reached"] == [4] and T["per"][0] == 70 and T["per"][6] is None and T["needed"][6] is None
    assert D["check"] == {"starts": 1, "agree": 1, "also": 0}
    # reached at a tick at which none started, and not at the one at which one did
    assert _rounds_reply("ro-d", share=[.5, 1.1] + [.5] * 8)[1]["check"] == {"starts": 1, "agree": 0, "also": 1}
    # nothing to reach, or no such column: said not known
    for name, kw in (("ro-e", {"needed": 0.0}), ("ro-f", {"share": None})):
        _, D = _rounds_reply(name, **kw)
        assert D["check"] is None and (D["trigger"] is None or set(D["trigger"]["per"]) == {None})


def test_a_round_by_sites_is_checked_against_when_its_origins_sites_had_all_been_filled():
    """A run with that setting: full at ticks 0 and 1 (held for 2 s by tick 2), and the round starts 2 s later, at 4."""
    full, half = [(d, 1) for d in (1, 1, 2, 2)], [(1, 1), (1, 0), (2, 1), (2, 1)]
    env = {"BY_SITES": "1", "HOLD": "2", "WAIT": "2"}
    _, D = _rounds_reply("ro-g", settings=env, sites=[full, full] + [half] * 8)
    T = D["trigger"]
    assert (T["by"], T["hold"], T["delay"], T["form"]) == ("sites", 2.0, 2.0, "Pro-T")
    assert T["origins"][0] == [[1, 2, 2], [2, 2, 2]] and T["origins"][2] == [[1, 1, 2], [2, 2, 2]] and T["origins"][6] is None
    assert D["check"] == {"starts": 1, "agree": 1} and D["rounds"][1]["full"] == 0 and D["rounds"][0].get("full") is None
    _, D = _rounds_reply("ro-h", settings=env, sites=[full, half] + [half] * 8)
    assert D["check"] == {"starts": 1, "agree": 0} and D["rounds"][1]["full"] is None
    # the times not among the run's settings: not made up, so nothing is checked; without the setting, by mass
    _, D = _rounds_reply("ro-i", settings={"BY_SITES": "1"}, sites=[full] * 10)
    assert D["trigger"]["hold"] is None and D["trigger"]["delay"] is None and D["check"] is None
    assert _rounds_reply("ro-j", settings={"BY_SITES": "0"}, sites=[full] * 10)[1]["trigger"]["by"] == "share"


def test_a_round_is_not_checked_where_a_time_step_its_sites_were_to_be_full_at_was_not_recorded():
    full = [(d, 1) for d in (1, 1, 2, 2)]
    env = {"BY_SITES": "1", "HOLD": "2", "WAIT": "2"}
    _, D = _rounds_reply("ro-k", forks=[None, *_RO_FORKS[1:]], settings=env, sites=[None] + [full] * 9)
    assert D["trigger"]["origins"][0] is None and D["trigger"]["origins"][1] == [[1, 2, 2], [2, 2, 2]]
    assert D["check"] is None


def test_without_fork_places_the_rounds_say_so_and_without_an_id_only_name_what_to_follow():
    from unittest import mock
    with mock.patch.dict(_RO_CHROM, {"forks": {"coordinate": "gone", "domain": "d"}}):
        status, D = _rounds_reply("ro-k")
    assert status == 404 and "did not record" in D["error"] and "rounds" not in D
    _, D = _rounds_reply("ro-l", id="")
    assert [r["id"] for r in D["reactions"]] == ["r"] and "rounds" not in D


# pieces: five ticks. A (100 nt, the way coordinates rise) holds two RNAs of 30 and 20 nt and needs both enzymes; B (40 nt, the
# other way, across the terminus of a chromosome of 1,000 bp) holds one of 40 and needs none; C is not cut
_PC = {"key": "p", "label": "Cutting", "picture": "pieces", "writer": "w", "enzymes": "e", "enzymes_of": "enz", "trimmed": "trim"}
_PC_ROLES = {"tu": {"A": {"makes": ["m2", "m1"]}, "B": {"makes": ["m3"]}}, "cut_by": {"A": ["E1[c]", "E2[m]"], "B": []},
             "cistrons": {"m1": {"start": 110, "length": 30, "kind": "16S rRNA"}, "m2": {"start": 160, "length": 20, "kind": "tRNA"},
                          "m3": {"start": 490, "length": 40, "kind": "tRNA"}}}


def _pieces_reply(name, cut=((0, 1, 2, 0, 1), (0, 0, 1, 1, 0)), left=((1, 2, 0, 1, 0), (0, 1, 1, 0, 3)), trim=(0, 50, 100, 0, 50),
                  roles=None, drop=(), **qs):
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    from unittest import mock
    a = {k: v for k, v in {"processed": np.array(cut, dtype=float), "copies": np.array([[0] * 5, [1, 1, 2, 2, 2], [1] * 5])}.items() if k not in drop}
    have = np.array([t > 0 for t in range(5)])                       # no row of the process at the first tick
    S = SimpleNamespace(a=a, valid={k: have for k in a}, rows=np.arange(5), _series=lambda k, i: (a[k][i], have))
    run = SimpleNamespace(name=name, times=[float(t) for t in range(5)], bulk_counts=lambda sp: np.array(left["AB".index(sp[0])], dtype=float))
    # 9.0: a tick not kept
    cs = SimpleNamespace(time=[*run.times, 9.0], series={})
    history = pa.table({"global_time": run.times, "e": [[3, 0], [3, 1], [3, 1], [3, 1], [3, 1]], "trim": list(trim)})
    reg = {"tus": [{"id": "C[c]", "unproc_pos": -1, "coordinate": 0, "forward": True, "length": 9},
                   {"id": "A[c]", "unproc_pos": 0, "coordinate": 100, "forward": True, "length": 100},
                   {"id": "B[c]", "unproc_pos": 1, "coordinate": -510, "forward": False, "length": 40}], "tu_index": {"C": 0, "A": 1, "B": 2},
           "cistrons": [{"id": "m1", "gene_id": "g1", "folded_into": "m9"}, {"id": "m2", "gene_id": "g2"}, {"id": "m3"}, {"id": "m9", "gene_id": "g9"}]}
    h = SimpleNamespace(regulation=lambda: reg, _series_of=lambda r: S, _rna_roles=lambda: _PC_ROLES if roles is None else roles,
                        _model_facts=lambda r: {"replichores": [500, 500], "ids": {"enz": ["E1[c]", "E2[m]"]}},
                        index=SimpleNamespace(entries={"A": {"short": "ay"}, "E2": {"name": "cutter"}}), _json=lambda body, status=200: (status, body))
    with mock.patch.multiple(player_routes, _spec=lambda h: {"processes": [{"key": "made", "picture": "track"}, _PC]}, _series=lambda *a: cs), \
            mock.patch.object(player_routes.run_view, "history_table", lambda r, cols: history.select([c for c in cols if c not in drop])):
        return player_routes._pieces(h, run, _PC, qs)


def test_the_rnas_that_are_cut_are_listed_by_how_many_were():
    status, D = _pieces_reply("pc-a")
    assert status == 200 and [(r["id"], r["made"], r["cut"]) for r in D["reactions"]] == [("A", "ay", 4), ("B", "B", 2)]
    assert _pieces_reply("pc-b", id="C")[0] == 404                       # a unit that is not cut
    status, D = _pieces_reply("pc-c", drop=("processed",))
    assert status == 404 and "did not record" in D["error"]


def test_an_rna_says_where_each_mature_one_is_on_it_and_what_is_trimmed_off():
    _, D = _pieces_reply("pc-d", id="A")
    assert [(p["id"], p["gene"], p["at"], p["length"], p["counted_as"]) for p in D["pieces"]] == [("m1", "g1", 10, 30, "g9"), ("m2", "g2", 60, 20, None)]
    assert (D["length"], D["trimmed"], D["made_by"]) == (100, 50, "made")
    # a tick without a row of the process, or not kept: not recorded, not 0
    assert D["cut"] == [None, 1, 2, 0, 1, None] and D["all"] == [None, 1, 3, 1, 1, None] and D["waiting"] == [1, 2, 0, 1, 0, None]
    assert D["copies"] == [None, 1, 2, 2, 2, None]
    # the other way, across the terminus: it begins at its unit's start all the same
    _, D = _pieces_reply("pc-e", id="B")
    assert [(p["id"], p["at"]) for p in D["pieces"]] == [("m3", 0)] and D["trimmed"] == 0


def test_each_enzyme_an_rna_needs_has_its_own_count_and_none_is_not_the_same_as_not_known():
    _, D = _pieces_reply("pc-f", id="A")
    assert [(e["id"], e["name"], e["count"]) for e in D["enzymes"]] == [("E1", "E1", [3] * 5 + [None]), ("E2", "cutter", [0, 1, 1, 1, 1, None])]
    assert _pieces_reply("pc-g", id="B")[1]["enzymes"] == []
    assert _pieces_reply("pc-h", roles={k: v for k, v in _PC_ROLES.items() if k != "cut_by"}, id="A")[1]["enzymes"] is None
    assert [e["count"] for e in _pieces_reply("pc-i", drop=("e",), id="A")[1]["enzymes"]] == [None, None]


def test_cutting_is_checked_against_those_waiting_and_against_the_nucleotides_trimmed():
    _, D = _pieces_reply("pc-j", id="A")
    assert D["next"] == {"ticks": 4, "agree": 4} and D["checked"] == {"ticks": 4, "agree": 4} and D["kinds"] == 2
    # one left uncut (of the RNA not picked), and one tick's trimmed not what the pieces leave
    _, D = _pieces_reply("pc-k", left=((1, 2, 0, 1, 0), (0, 2, 1, 0, 3)), trim=(0, 50, 101, 0, 50), id="A")
    assert D["next"] == {"ticks": 4, "agree": 3} and D["checked"] == {"ticks": 4, "agree": 3}
    assert _pieces_reply("pc-l", drop=("trim",), id="A")[1]["checked"] == {"ticks": 0, "agree": 0}


# the fate of the "template" card's proteins: five ticks 60 s apart, and one not kept. A (2 of x, 1 of y) goes in most ticks and is also in a complex; B (3 of y)
# never does
_BK = {"key": "b", "fate": {"writer": "w", "used": "u", "notes": ["n"]}}
_BK_PARTS = {"codes": ["X", "Y"], "ids": ["x[c]", "y[c]"], "water": "h[c]", "of": {"A": [2, 1], "B": [0, 3]}}


def _protein_fate_of(name, gone=(0, 4, 3, 0, 5), extra=0, water=0, parts=_BK_PARTS, writes=True, drop=(), mid="A", P=None):
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    from unittest import mock
    g = np.array(gone, dtype=float)
    odd = np.array([0, 0, 1, 0, 0])
    did = {("A[c]", "w"): -g, ("B[c]", "w"): -0 * g, ("x[c]", "w"): 2 * g + extra * odd, ("y[c]", "w"): g, ("h[c]", "w"): -2 * g + water * odd}
    free = {"A[c]": np.array([50, 40, 30, 45, 20]), "B[c]": np.zeros(5)}
    run = SimpleNamespace(name=name, times=[60. * t for t in range(5)], meta={}, bulk_counts=free.get,
                          writer_delta=lambda sp, w: did.get((sp, w)) if writes else None)
    S = SimpleNamespace(protein_total=lambda mid: (free[f"{mid}[c]"] + 7., [{"where": f"{mid}[c]", "kind": "free", "mean": 37.}, {"where": "C[c]", "kind": "complex", "mean": 5.},
                                                                         {"where": "big_machine", "kind": "machinery", "mean": 2.}, {"where": "D[c]", "kind": "complex", "mean": 0.}]))
    reg = {"monomers": {"B": {"id": "B[c]", "index": 0, "cistron": 0, "half_life_min": None, "length": 3}, "A": {"id": "A[c]", "index": 1, "cistron": 0, "half_life_min": 9., "length": 3}},
           "cistrons": [{"gene_id": "g"}], "sources": {"monomers": {"A": {"half_life": {"kind": "measured"}}}}}
    history = pa.table({"global_time": run.times, "u": [10, 20, 30, 40, 50]})
    h = SimpleNamespace(regulation=lambda: reg, _series_of=lambda r: S, _model_facts=lambda r: {"protein_parts": parts},
                        index=SimpleNamespace(entries={"A": {"short": "ay"}, "x": {"name": "ex"}}))
    # the last: a tick not kept
    with mock.patch.object(player_routes.run_view, "history_table", lambda r, cols: history.select([c for c in cols if c not in drop])):
        return player_routes._protein_fate(h, run, P or _BK, reg, S, np.array([0, 1, 2, 3, 4, -1]), [*run.times, 999.], reg["monomers"][mid], mid)


def test_a_proteins_fate_says_how_many_went_and_are_free_and_a_tick_not_kept_is_not_0():
    F = _protein_fate_of("bk-d")
    assert F["gone"] == [0, 4, 3, 0, 5, None] and F["free"] == [50, 40, 30, 45, 20, None] and F["used"] == [10, 20, 30, 40, 50, None]
    assert [(p["id"], p["name"]) for p in F["held"]] == [("C", "C"), (None, "big machine")]        # not the free ones, nor where it never is
    assert F["back"] == [None if x is None else 3 * x for x in F["gone"]] and F["all"] == F["gone"] and F["kinds"] == 2
    assert _protein_fate_of("bk-e", drop=("u",))["used"] is None
    # a run that kept no record of who changed what, and a model that declares none
    assert _protein_fate_of("bk-c", writes=False) == {"recorded": False}
    assert _protein_fate_of("bk-n", P={"key": "b"}) is None


def test_the_half_life_seen_is_of_the_free_copies_and_none_where_too_few_went():
    import math
    H = _protein_fate_of("bk-f")["half_life"]
    assert H["model"] == 9 and H["source"] == {"kind": "measured"} and H["lost"] == 12
    assert math.isclose(H["min"], math.log(2) * (50 + 40 + 30 + 45) / 12)      # each a minute long
    assert _protein_fate_of("bk-g", mid="B")["half_life"] == {"model": None, "source": None, "lost": 0, "min": None}


def test_what_is_given_back_is_checked_against_what_the_proteins_gone_are_made_of():
    assert _protein_fate_of("bk-i", mid="B")["check"] == {"ticks": 5, "agree": 5}
    assert _protein_fate_of("bk-j", extra=1, mid="B")["check"] == {"ticks": 5, "agree": 4}
    assert _protein_fate_of("bk-k", water=1, mid="B")["check"] == {"ticks": 5, "agree": 4}
    F = _protein_fate_of("bk-l", parts=None)                             # a model that does not say what they are made of
    assert F["check"] is None and F["back"] is None and F["gone"][1] == 4


def test_each_group_of_sites_says_how_many_hold_each_form_and_each_origin_its_own():
    status, D = _sites_reply(_sites_run("si-a"), id="s")
    assert status == 200 and [f["label"] for f in D["forms"]] == ["Pro-T", "Pro-D"]
    count = lambda pool, *forms: [sum(1 for s in r if s[2] == pool and s[3] in forms) for r in _SI_ROWS] + [None]    # noqa: E731
    for q, p in enumerate(D["pools"]):
        assert p["sites"] == count(q, 0, 1, 2)
        assert p["bound"] == {"1": count(q, 1), "2": count(q, 2)}, p["label"]
    assert "origins" not in D["pools"][0]
    for r, got in zip(_SI_ROWS, D["pools"][1]["origins"]):
        assert got == [[d, sum(1 for s in r if s[1] == d and s[2] == 1 and s[3]), sum(1 for s in r if s[1] == d and s[2] == 1)]
                       for d in sorted({s[1] for s in r if s[2] == 1})]
    assert D["pools"][1]["origins"][-1] is None and D["total"] == [*map(len, _SI_ROWS), None]
    assert D["starts"] == [2]


def test_free_copies_are_those_the_process_found_and_the_change_in_bound_ones_is_checked_against_them():
    import copy
    _, D = _sites_reply(_sites_run("si-b"), id="s")
    # before the process and all that ran after it: the count after the tick, less what they changed
    after = lambda sp: [c - sum(d.get(sp, [0] * 4)[k] for d in _SI_TOOK.values()) for k, c in enumerate(_SI_FREE[sp])]    # noqa: E731
    assert [f["free"] for f in D["forms"]] == [[*after("T"), None], [*after("D"), None]] and D["free_at"] == "binding"
    assert D["check"] == {"ticks": 3, "agree": 3, "net": 0}
    rows = copy.deepcopy(_SI_ROWS)
    rows[3][0] = (50, 1, 0, 1)                         # one more bound at the last tick than was taken
    _, D = _sites_reply(_sites_run("si-c", rows), id="s")
    assert D["check"] == {"ticks": 3, "agree": 2, "net": 1}


def test_copies_freed_from_other_sites_are_not_counted_as_leaving_these():
    """The protein also sits elsewhere (a factor on promoters): put there each tick, released at the next one's start.
    A fork that frees one of those gives a free copy that came off none of these sites."""
    from unittest import mock
    changes = {**_SI_TOOK, "put": {"T": [-3, -3, -3, -3]}, "lift": {"T": [0, 3, 2, 3]},      # one fewer lifted after tick 1
               "fork": {"T": [0, 1, 1, 0]}}                                                  # freed by the fork in tick 1
    with mock.patch.dict(globals(), _SI_TOOK=changes):
        _, D = _sites_reply(_sites_run("si-j"), id="s")
        assert D["check"]["agree"] == D["check"]["ticks"] - 1                                # not told apart: a miss
        with mock.patch.dict(_SI, elsewhere={"writer": "put", "release": "lift"}):
            _, D = _sites_reply(_sites_run("si-k"), id="s")
    assert D["check"]["agree"] == D["check"]["ticks"] == 2 and D["check"]["net"] == 0        # the last tick has no next one


def test_a_run_whose_sites_never_bind_or_were_not_kept_says_which_and_gives_no_numbers():
    empty = [[(*s[:3], 0) for s in r] for r in _SI_ROWS]
    status, D = _sites_reply(_sites_run("si-d", empty, record=False))
    assert status == 404 and D["error"] == _SI["unbound"] and "reactions" not in D
    # the process ran and bound nothing: a measurement, drawn
    assert _sites_reply(_sites_run("si-e", empty))[0] == 200
    status, D = _sites_reply(_sites_run("si-f", drop=("f",)))
    assert status == 404 and "did not keep" in D["error"]


def test_a_tick_whose_list_of_sites_is_not_whole_is_not_recorded_rather_than_drawn():
    n = [len(r) for r in _SI_ROWS]
    _, D = _sites_reply(_sites_run("si-g", total=[n[0], n[1] + 1, *n[2:]]), id="s")
    assert D["total"] == [n[0], None, *n[2:], None] and D["pools"][1]["origins"][1] is None
    assert D["check"]["ticks"] == 1                    # neither the change into that tick nor the one out of it
    _, E = _sites_reply(_sites_run("si-i", [_SI_ROWS[0], None, *_SI_ROWS[2:]]), id="s")      # no list at all: the same
    assert E["total"] == D["total"] and E["pools"] == D["pools"] and E["check"] == D["check"]


def test_a_run_without_a_record_of_its_processes_gives_free_copies_after_the_tick_and_says_so():
    _, D = _sites_reply(_sites_run("si-h", record=False), id="s")
    assert D["free_at"] == "end" and D["check"] is None
    assert [f["free"] for f in D["forms"]] == [[*_SI_FREE["T"], None], [*_SI_FREE["D"], None]]


# track: polymerases on two units that overlap, unit 1 the one followed (from 100, going down, 60 long). One is there from
# birth (unit not known) and leaves its stretch after the second tick; one is cut short and one finishes at the last tick
_TK = {"key": "t", "label": "Track", "picture": "track", "what": ["pol", "pols"], "layer": "pol", "free": "F", "stop_chance": "chance",
       "cell": [{"column": "all", "label": "started"}, {"column": "gone", "label": "never kept"}]}
_TK_TUS = [{"id": "A[c]", "coordinate": 0, "forward": True, "length": 90, "attenuation_pos": None},
           {"id": "B[c]", "coordinate": 100, "forward": False, "length": 60, "attenuation_pos": 0}]
_TK_LISTS = [[(80, -1)], [(60, -1), (95, 1)], [(20, -1), (70, 1), (99, 1), (30, 0)], [(45, 1), (75, 1), (97, 1), (55, 0)], [(60, 1), (80, 0)]]
_TK_SERIES = {"init": [[0, 0, 1, 0, 0], [0, 1, 1, 1, 0]], "finished": [[0] * 5, [0, 0, 0, 0, 1]], "cut_short": [[0] * 5, [0, 0, 0, 0, 1]],
              "atten": [[0] * 5], "target_synth": [[.5] * 5, [.25, .25, .5, .5, .5]], "actual_synth": [[.5] * 5, [.25, .25, .4, .5, .5]],
              "overcrowded": [[0] * 5, [0, 0, 1, 0, 0]], "copies": [[1] * 5, [1, 1, 1, 2, 2]]}


def _track_reply(name, series=None, lists=None, listed=None, chance=0.0, follow=True, drop=(), **qs):
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    from unittest import mock
    lists, n = lists or _TK_LISTS, len(_TK_LISTS)
    a = {k: np.array(v, dtype=float) for k, v in (series or _TK_SERIES).items() if k not in drop}
    have = {k: np.array([k != "init" or t > 0 for t in range(n)]) for k in a}             # initiation has no row at the first tick
    S = SimpleNamespace(a=a, valid=have, rows=np.arange(n), _series=lambda k, i: (a[k][i], have[k]))
    run = SimpleNamespace(name=name, times=[float(t) for t in range(n)], bulk_counts=lambda sp: np.arange(n) + 5.0)
    cs = SimpleNamespace(time=[*run.times, 9.0], series={"npol": np.array([*(listed or map(len, lists)), np.nan])})      # 9.0: not kept
    off = np.concatenate([[0], np.cumsum([len(x) for x in lists])])
    found = {"rows": {float(t): (int(off[t]), int(off[t + 1])) for t in range(n)}, "unit": np.array([u for x in lists for _, u in x]),
             "starts": {0: {2.0: {0: 1}}, 1: {1.0: {0: 1}, 3.0: {1: 2, 0: 1}}}}
    table = ({float(t): t for t in range(n)}, {"x": pa.array([[c for c, _ in x] for x in lists])}, [])
    history = pa.table({"global_time": run.times, "all": [3, 4, 5, 6, 7], "chance": [[chance]] * n})
    h = SimpleNamespace(regulation=lambda: {"tus": _TK_TUS, "tu_index": {"A": 0, "B": 1}}, _series_of=lambda r: S if series != {} else None,
                        index=SimpleNamespace(entries={"B": {"short": "bee"}}), _json=lambda body, status=200: (status, body))
    spec = {"chromosome": {"layers": [{"key": "pol", "coordinate": "x", "count": "npol"}]}}
    with mock.patch.multiple(player_routes, _spec=lambda h: spec, _series=lambda *a: cs, _table=lambda *a: table), \
            mock.patch.object(player_routes.polymerases, "of_run", lambda *a: found if follow else None), \
            mock.patch.object(player_routes.run_view, "history_table", lambda r, cols: history.select([c for c in cols if c in history.column_names])):
        return player_routes._track(h, run, _TK, qs)


def test_a_units_starts_say_which_copy_they_were_on_where_the_run_tells():
    assert _track_reply("tk-o", id="B")[1]["starts_on"] == {"1": [[0, 1]], "3": [[0, 1], [1, 2]]}
    assert _track_reply("tk-p", follow=False, id="B")[1]["starts_on"] is None


def test_what_is_made_on_a_unit_is_named_only_where_the_model_names_it():
    from unittest import mock
    assert _track_reply("tk-m", id="B")[1]["makes"] is None
    with mock.patch.dict(_TK, makes=["thread", "threads"]):
        assert _track_reply("tk-n", id="B")[1]["makes"] == ["thread", "threads"]


def test_units_are_listed_by_how_many_started_on_them():
    status, D = _track_reply("tk-a")
    assert status == 200 and [(r["id"], r["made"], r["started"]) for r in D["reactions"]] == [
        ("B", "bee", sum(_TK_SERIES["init"][1])), ("A", "A", sum(_TK_SERIES["init"][0]))]


def test_what_is_on_a_unit_is_counted_apart_from_what_only_may_be():
    _, D = _track_reply("tk-b", id="B")
    lo, hi = 40, 100
    assert D["on"] == [sum(u == 1 for _, u in x) for x in _TK_LISTS] + [None]              # never those of the unit it overlaps
    assert D["unknown"] == [sum(u < 0 and lo <= c <= hi for c, u in x) for x in _TK_LISTS] + [None]
    assert D["started"] == [None, *_TK_SERIES["init"][1][1:], None]                        # a tick without a row: not recorded, not 0
    assert D["given"][2] < D["wanted"][2] and D["crowded"][2] == 1
    assert [c["v"] for c in D["cell"]] == [[3, 4, 5, 6, 7, None], None] and D["free"][:5] == [5, 6, 7, 8, 9]


def test_the_change_in_what_is_on_a_unit_is_checked_against_its_starts_and_ends():
    import copy
    _, D = _track_reply("tk-c", id="B")
    sure = [i for i in range(1, 5) if not D["unknown"][i] and not D["unknown"][i - 1]]
    assert D["check"] == {"ticks": len(sure), "agree": len(sure)} and sure
    more = copy.deepcopy(_TK_SERIES)
    more["finished"][1][4] += 1                          # one more said to have finished than left
    assert _track_reply("tk-d", series=more, id="B")[1]["check"] == {"ticks": len(sure), "agree": len(sure) - 1}


def test_a_tick_that_did_not_list_every_polymerase_has_no_number_on_the_unit():
    n = [len(x) for x in _TK_LISTS]
    _, D = _track_reply("tk-e", listed=[*n[:3], n[3] + 1, n[4]], id="B")
    assert D["on"][3] is None and D["unknown"][3] is None and D["on"][4] is not None and D["check"]["ticks"] == 0


def test_a_run_that_cannot_say_which_unit_a_polymerase_is_on_gives_starts_and_ends_only():
    _, D = _track_reply("tk-f", follow=False, id="B")
    assert D["on"] is None and D["unknown"] is None and D["check"] is None and sum(x or 0 for x in D["started"]) == 3


def test_stopping_early_is_named_only_for_units_that_can_and_said_to_be_off_only_when_its_chance_was_always_0():
    ends = lambda **k: {e["key"]: e for e in _track_reply(**k)[1]["ends"]}                 # noqa: E731
    assert "stopped" not in ends(name="tk-g", id="A")
    assert ends(name="tk-h", id="B")["stopped"]["off"] and not ends(name="tk-i", id="B", chance=0.2)["stopped"]["off"]
    assert ends(name="tk-j", id="B", drop=("cut_short",))["cut_short"]["v"] is None        # not recorded, not none


def test_a_run_without_the_per_unit_records_says_so():
    status, D = _track_reply("tk-k", series={})
    assert status == 404 and "did not record" in D["error"] and "reactions" not in D
    assert _track_reply("tk-l", id="Z")[0] == 404


# what becomes of the RNAs (_fate): two mRNA units with gene g on both and h on the first only, and a tRNA t. A synthetic cell is stepped by the
# model's rule (a cut copy leaves the translatable count at once; one cut and full length is gone the step after), and
# keeps the truth the card has to work out from the counts

def _decay_cell(n=60, seed=3, fork=()):
    import numpy as np
    rng, out = np.random.default_rng(seed), {k: np.zeros((2, n)) for k in ("full", "nascent", "init", "finished", "cut_short", "cut", "waiting", "removed", "held")}
    for u in range(2):
        rna = []                                       # [steps left to be made, cut]
        for t in range(n):
            out["removed"][u, t] = sum(1 for m, c in rna if c and m <= 0)
            rna = [x for x in rna if not (x[1] and x[0] <= 0)]
            started = int(rng.integers(0, 4))
            rna += [[int(rng.integers(2, 6)), False] for _ in range(started)]
            out["init"][u, t] = started
            if t in fork and any(m > 0 for m, _ in rna):
                rna.remove(next(x for x in rna if x[0] > 0))
                out["cut_short"][u, t] = 1
            for x in rna:
                if not x[1] and rng.random() < 0.15:
                    x[1] = True
                    out["cut"][u, t] += 1
                if x[0] > 0:
                    x[0] -= 1
                    # the listener counts every finished transcript, cut or not
                    out["finished"][u, t] += x[0] == 0
            for k, want in (("full", (False, False)), ("nascent", (True, False)), ("waiting", (False, True)), ("held", (True, True))):
                out[k][u, t] = sum(1 for m, c in rna if (m > 0, c) == want)
    return out


def _fate_of(cell, u, drop=(), wrong=0, delta=None, declared=True, entries=None, starts=None):
    import numpy as np
    from types import SimpleNamespace
    n = cell["full"].shape[1]
    tus = [{"id": "A[c]", "is_mRNA": True, "mrna_pos": 1, "cistrons": [0, 1], "coordinate": 5, "forward": True, "length": 90, "half_life_min": 2.0},
           {"id": "B[c]", "is_mRNA": True, "mrna_pos": 0, "cistrons": [0], "coordinate": 9, "forward": True, "length": 50, "half_life_min": 3.0},
           {"id": "C[c]", "is_mRNA": False, "is_tRNA": True, "mrna_pos": -1, "cistrons": [2, 3], "coordinate": 0, "forward": True, "length": 9}]
    genes = [{"id": "g", "is_mRNA": True, "tus": [0, 1]}, {"id": "h", "is_mRNA": True, "tus": [0]},
             {"id": "t", "is_mRNA": False, "tus": [2], "mature_pos": 0, "half_life_min": 60.0}, {"id": "s", "is_mRNA": False, "tus": [2], "mature_pos": 1}]
    lost_t = np.arange(n) % 3
    gene = np.array([cell["removed"].sum(axis=0), cell["removed"][0], lost_t, np.zeros(n)])
    gene[0, n // 2] += wrong
    a = {"mrna_tu_full": cell["full"][::-1], "mrna_tu_partial": cell["nascent"][::-1], "init": np.vstack([cell["init"], np.zeros(n)]),
         "finished": np.vstack([cell["finished"], np.zeros(n)]), "cut_short": np.vstack([cell["cut_short"], np.zeros(n)]),
         "c_degraded": gene, "matured": np.full((1, n), 4.0)}
    a = {k: v for k, v in a.items() if k not in drop}
    have = {k: np.ones(n, bool) for k in a}
    S = SimpleNamespace(a=a, valid=have, rows=np.arange(n), _series=lambda k, i: (a[k][i], have[k]),
                        rna_total=lambda c: (100 + np.arange(n), []) if c == "t" else None)
    changes = {("t[c]", "decay"): -lost_t.astype(float) if delta is None else delta, ("s[c]", "decay"): np.zeros(n)}
    run = SimpleNamespace(writer_delta=lambda s, w: changes.get((s, w)))
    reg = {"tus": tus, "cistrons": genes, "rna_membership": {"t": [["t[c]", 1], ["ct[c]", 1]], "s": [["s[c]", 1]]}}
    h = SimpleNamespace(index=SimpleNamespace(entries=entries or {"t": {"short": "tee", "gene": {"symbol": "tA"}}}), _rna_roles=lambda: {"cistrons": {"t": {"kind": "small RNA"}, **{k: {"start": s} for k, s in (starts or {}).items()}}})
    return player_routes._fate(h, run, {"fate": "decay"} if declared else {}, reg, S, np.arange(n), [float(x) for x in range(n)], u)


def _matches(got, want):
    """Equal wherever a number is given; and how many are."""
    known = [(g, w) for g, w in zip(got, want) if g is not None]
    assert all(g == w for g, w in known)
    return len(known)


def test_an_mrnas_cuts_and_removals_worked_out_from_its_counts_are_those_that_happened():
    cell = _decay_cell()
    n = cell["full"].shape[1]
    F = _fate_of(cell, 0)
    assert _matches(F["cut"], cell["cut"][0]) == n - 1 and _matches(F["removed"], cell["removed"][0]) == n - 2
    assert _matches(F["waiting"], cell["waiting"][0]) == n - 1 and F["full"] == cell["full"][0].tolist()
    # those cut at the first tick are not known, so at least as many are held as it says, and exactly once they are gone
    assert all(a <= b for a, b in zip(F["held"], cell["held"][0])) and F["held"][10:] == cell["held"][0][10:].tolist()
    assert F["cut"][0] is None and F["removed"][:2] == [None, None]                    # nothing before the first tick: not 0
    assert F["check"] == {"genes": 2, "ticks": n - 2, "agree": n - 2}


def test_an_mrnas_removals_that_disagree_with_the_runs_count_for_a_gene_are_said_to():
    C = _fate_of(_decay_cell(), 0, wrong=1)["check"]
    assert C["agree"] == C["ticks"] - 1


def test_how_many_were_cut_is_not_known_where_a_fork_took_a_transcript():
    cell = _decay_cell(fork=(20, 31))
    F = _fate_of(cell, 0)
    lost = [t for t, x in enumerate(cell["cut_short"][0]) if x]
    assert lost and [t for t, x in enumerate(F["cut"]) if x is None] == [0, *lost]
    assert F["check"]["agree"] == F["check"]["ticks"] and None not in F["removed"][2:]


def test_the_half_life_seen_is_from_the_copies_and_how_many_were_lost_and_not_from_a_few():
    import math
    cell = _decay_cell()
    H = _fate_of(cell, 0)["half_life"]
    live, cut = (cell["full"] + cell["nascent"])[0], cell["cut"][0][1:].sum()
    assert H["model"] == 2.0 and H["lost"] == cut and math.isclose(H["min"], math.log(2) * live[:-1].sum() / cut / 60)
    assert player_routes._seen_half_life([5] * 4, [None, 1, 1, 1], range(4)) == {"lost": 3, "min": None}


def test_the_other_rnas_a_unit_makes_say_how_many_were_degraded_checked_against_the_runs_record():
    import numpy as np
    cell = _decay_cell()
    n = cell["full"].shape[1]
    lost = [t % 3 for t in range(n)]
    whole = {"ticks": n, "agree": n}
    assert _fate_of(cell, 2)["rnas"] == [{"id": "t", "name": "tee", "gene": "tA", "kind": "small RNA", "removed": lost, "copies": [100 + t for t in range(n)], "counted_as": None, "units": 1, "check": whole},
                                         {"id": "s", "name": "s", "gene": "s", "kind": None, "removed": [0] * n, "copies": None, "counted_as": None, "units": 1, "check": whole}]
    assert _fate_of(cell, 2, delta=np.zeros(n))["rnas"][0]["check"]["agree"] == lost.count(0)


def test_two_rnas_of_a_unit_with_one_name_are_told_apart_by_their_genes():
    same = {"t": {"short": "tee", "gene": {"symbol": "tA"}}, "s": {"name": "tee"}}
    assert [x["name"] for x in _fate_of(_decay_cell(), 2, entries=same)["rnas"]] == ["tee (tA)", "tee (s)"]      # s: no gene named, so its id
    other = {**same, "s": {"name": "ess", "gene": {"symbol": "sA"}}}
    assert [x["name"] for x in _fate_of(_decay_cell(), 2, entries=other)["rnas"]] == ["tee", "ess"]


def test_the_rnas_of_a_unit_are_listed_in_their_order_along_it():
    ids = lambda **at: [x["id"] for x in _fate_of(_decay_cell(), 2, starts=at)["rnas"]]
    assert ids(t=1, s=5) == ["t", "s"] and ids(t=5, s=1) == ["s", "t"]
    assert ids(t=-7, s=5) == ["s", "t"]                      # t lies past the terminus, where the numbering starts again


def test_what_becomes_of_the_rnas_is_left_out_where_not_declared_or_not_recorded():
    cell = _decay_cell()
    assert _fate_of(cell, 0, declared=False) is None and _fate_of(cell, 0, drop=("c_degraded",)) is None
    assert _fate_of(cell, 0, drop=("mrna_tu_full",)) is None and _fate_of(cell, 2, drop=("mrna_tu_full",)) is not None


# template: ribosomes making two proteins, P (gene g, on both units) and Q (gene h, on unit 1 only, read the other way).
# One making P is lost with its mRNA at the fourth tick. The last of the player's ticks is not in the run's record
_TP = {"key": "tl", "label": "Reading", "picture": "template", "writer": "reader", "what": ["reader", "readers"], "lost": "gone",
       "notes": ["said behind the button"], "cell": [{"column": "all", "label": "started"}, {"column": "gone", "label": "lost"}]}
_TP_ON, _TP_BEGAN, _TP_DONE = [[2, 3, 4, 2, 3], [0, 1, 1, 1, 0]], [[1, 2, 2, 0, 1], [0, 1, 0, 0, 0]], [[0, 1, 1, 1, 0], [0, 0, 0, 0, 1]]
_TP_ON_PART, _TP_FULL, _TP_PART = [1, 0, 2, 0, 1], [[1, 1, 2, 2, 1], [0, 1, 1, 1, 1]], [[0, 1, 0, 0, 1], [1, 0, 0, 1, 2]]
_TP_REG = {"monomers": {"P": {"index": 0, "id": "P[c]", "cistron": 0, "length": 30}, "Q": {"index": 1, "id": "Q[c]", "cistron": 1, "length": 20}},
           "cistrons": [{"id": "g_RNA", "gene_id": "g", "tus": [0, 1, 2]}, {"id": "h_RNA", "gene_id": "h", "tus": [1]}],
           "tus": [{"id": "A[c]", "coordinate": 100, "forward": True, "length": 200, "mrna_pos": 0, "cistrons": [0]},
                   {"id": "B[c]", "coordinate": 900, "forward": False, "length": 300, "mrna_pos": 1, "cistrons": [0, 1]},
                   {"id": "C[c]", "coordinate": 100, "forward": True, "length": 400, "mrna_pos": 2, "cistrons": [0]}]}      # C: never made


def _template_reply(name, record=True, drop=(), gap=None, gone=None, **qs):
    import numpy as np
    import pyarrow as pa
    from types import SimpleNamespace
    from unittest import mock
    n = len(_TP_ON[0])
    a = {"p_init": _TP_BEGAN, "p_ribo": _TP_ON, "p_ribo_partial": [_TP_ON_PART, [0] * n], "mrna_tu_full": [*_TP_FULL, [0] * n], "mrna_tu_partial": [*_TP_PART, [0] * n]}
    a = {k: np.array(v, dtype=float) for k, v in a.items() if k not in drop}
    have = {k: np.array([not (k == "p_ribo" and t == gap) for t in range(n)]) for k in a}
    S = SimpleNamespace(a=a, valid=have, rows=np.arange(n), _series=lambda k, i: (a[k][i], have[k]), protein_total=lambda m: (np.arange(n) + 7.0, None))
    done = {"P[c]": _TP_DONE[0], "Q[c]": _TP_DONE[1]}
    run = SimpleNamespace(name=name, times=[float(t) for t in range(n)],
                          writer_delta=lambda sp, w: np.array(done[sp], dtype=float) if record and w == "reader" else None)
    lost = [0, *(sum(o[t - 1] + b[t] - d[t] - o[t] for o, b, d in zip(_TP_ON, _TP_BEGAN, _TP_DONE)) for t in range(1, n))]
    history = pa.table({"global_time": run.times, "all": [sum(x) for x in zip(*_TP_BEGAN)], "gone": gone or lost})
    h = SimpleNamespace(regulation=lambda: _TP_REG, _series_of=lambda r: S, index=SimpleNamespace(entries={"P": {"short": "Pee"}, "B": {"short": "bee"}}),
                        _json=lambda body, status=200: (status, body))
    with mock.patch.multiple(player_routes, _spec=lambda h: {"processes": [{"key": "tx", "picture": "track"}, _TP]}, _where=lambda *a: [],
                             _series=lambda *a: SimpleNamespace(time=[*run.times, 9.0], series={})), \
            mock.patch.object(player_routes.run_view, "history_table", lambda r, cols: history.select([c for c in cols if c in history.column_names])):
        assert len(set(asked := [c["column"] for c in _TP["cell"]] + [_TP["lost"]])) < len(asked)      # one column asked for twice is read once
        return player_routes._reading(h, run, _TP, qs)


def test_proteins_are_listed_by_how_many_ribosomes_started_making_them():
    status, D = _template_reply("tp-a")
    assert status == 200 and [(r["id"], r["made"], r["gene"], r["started"]) for r in D["reactions"]] == [
        ("P", "Pee", "g", sum(_TP_BEGAN[0])), ("Q", "Q", "h", sum(_TP_BEGAN[1]))]


def test_ribosomes_lost_with_their_mrna_are_those_not_accounted_for_by_starts_and_ends():
    import json
    _, D = _template_reply("tp-b", id="P[c]")
    on, began, done = _TP_ON[0], _TP_BEGAN[0], _TP_DONE[0]
    assert D["on"] == [*on, None] and D["started"] == [*began, None] and D["finished"] == [*done, None]
    assert D["lost"] == [None, *(on[t - 1] + began[t] - done[t] - on[t] for t in range(1, len(on))), None]      # the first: not known, not 0
    assert max(x for x in D["lost"] if x is not None) > 0
    assert D["check"] == {"ticks": len(on) - 1, "agree": len(on) - 1} and D["made_by"] == "tx"
    assert D["cell"][0]["v"] == [sum(x) for x in zip(*_TP_BEGAN)] + [None]
    json.dumps(D, allow_nan=False)


def test_a_lost_count_the_run_does_not_share_fails_the_check():
    n = len(_TP_ON[0])
    C = _template_reply("tp-c", gone=[99] * n, id="P")[1]["check"]
    assert C == {"ticks": n - 1, "agree": 0}


def test_what_a_run_did_not_record_of_its_ribosomes_is_not_worked_out():
    _, D = _template_reply("tp-d", record=False, id="P")
    assert D["finished"] is None and D["lost"] is None and D["check"] is None and D["on"][0] == _TP_ON[0][0]
    _, D = _template_reply("tp-e", gap=2, id="P")
    assert D["on"][2] is None and D["lost"][2] is None and D["lost"][3] is None and D["lost"][1] is not None
    status, D = _template_reply("tp-f", drop=("p_init",), id="P")
    assert status == 404 and "did not record" in D["error"]
    assert _template_reply("tp-g", id="Z")[0] == 404


def test_a_proteins_mrnas_are_counted_finished_and_being_made_over_the_units_with_its_gene():
    _, D = _template_reply("tp-h", id="P")
    assert [(t["id"], t["name"]) for t in D["templates"]] == [("A", "A"), ("B", "bee")]              # not C, of which there never was one
    assert D["mrnas"] == {"full": [*(a + b for a, b in zip(_TP_FULL[0], _TP_FULL[1])), None], "nascent": [*(a + b for a, b in zip(_TP_PART[0], _TP_PART[1])), None]}
    assert D["nascent"] == [*_TP_ON_PART, None]
    _, D = _template_reply("tp-i", drop=("mrna_tu_partial",), id="P")
    assert D["mrnas"]["nascent"] is None and [t["id"] for t in D["templates"]] == ["A", "B", "C"]      # which were made: not known


def test_a_units_card_names_the_proteins_made_from_its_rna_where_the_model_shows_them():
    from types import SimpleNamespace
    from unittest import mock
    h = SimpleNamespace(index=SimpleNamespace(entries={"P": {"short": "Pee"}}))
    with mock.patch.object(player_routes, "_spec", lambda h: {"processes": [_TP]}):
        assert player_routes._read_from(h, _TP_REG, 1) == {"key": "tl", "of": [{"id": "P", "name": "Pee"}, {"id": "Q", "name": "Q"}]}
    with mock.patch.object(player_routes, "_spec", lambda h: {"processes": []}):
        assert player_routes._read_from(h, _TP_REG, 1) is None


# ---- where the origin, the terminus and a gene are ----

def test_the_ends_of_the_origin_and_the_terminus_are_the_built_models_or_left_out(tmp_path):
    """The built model keeps the middle of each site; its ends come from the table it was built from, and only where their
    middle is the model's: a table that has changed since gives none, and the next table is asked."""
    from viva_wholecell_explorer_builders.v2ecoli import model_facts
    a, b, c = 40, 61, 300                                   # the origin's ends; the terminus's middle
    sd = SimpleNamespace(process=SimpleNamespace(replication=SimpleNamespace(oric_coordinate=round((a + b) / 2), terc_coordinate=c)),
                         molecule_ids=SimpleNamespace(oriC_site="O", terC_site="T"))

    def table(name, *rows):
        f = tmp_path / name
        f.write_text("# a comment\n" + "\n".join("\t".join(f'"{x}"' if isinstance(x, str) else str(x) for x in r)
                                                 for r in [("id", "left_end_pos", "right_end_pos"), *rows]) + "\n")
        return f
    moved = table("moved.tsv", ("O", a + 9, b + 9), ("T", "null", "null"))
    built = table("built.tsv", ("O", a, b), ("T", c - 4, c + 4))
    middle = {"origin": {"id": "O", "at": round((a + b) / 2)}, "terminus": {"id": "T", "at": c}}
    assert model_facts._sites(sd, []) == model_facts._sites(sd, [moved]) == middle
    assert model_facts._sites(sd, [moved, built]) == {"origin": {**middle["origin"], "from": a, "to": b},
                                                      "terminus": {**middle["terminus"], "from": c - 4, "to": c + 4}}


def test_a_genes_own_place_is_the_models_or_not_said():
    """From the model's list of genes, else from the gene's own record; a model that gives neither says nothing."""
    from viva_wholecell_explorer import player_routes
    place = {"start": -7, "length": 30, "forward": False}
    h = SimpleNamespace(_rna_roles=lambda: {"cistrons": {"g": {**place, "kind": "mRNA"}}})
    none = SimpleNamespace(_rna_roles=lambda: None)
    assert player_routes._gene_at(h, {"id": "g"}) == player_routes._gene_at(none, {"id": "x", "geometry": place}) == place
    assert player_routes._gene_at(h, {"id": "x"}) is None and player_routes._gene_at(none, {"id": "g", "geometry": None}) is None


@pytest.mark.parametrize("agrees", [True, False])
def test_the_tick_a_cell_divided_in_has_the_recorded_count_where_it_is_the_ledgers_elsewhere(tmp_path, agrees):
    """A unique molecule's count comes from the ledger, which cannot check the last tick. There the model's own recorded
    count is used, if it is the ledger's at every tick that was checked; if not, the tick stays unknown."""
    import numpy as np
    from viva_wholecell_explorer import run_view

    ledger, last = np.array([4.0, 5.0, 7.0]), 9.0
    q = {"key": "machines", "label": "machines", "unique": "machine", "recorded": "listeners__counts__machine"}
    spec = {"panels": [{"title": "Machines", "series": [q]}]}

    class Run:
        dir = tmp_path
        times = np.array([0.0, 1.0, 2.0, 3.0])

        def unique_counts(self, utype):
            return ledger

    seen = np.append(ledger if agrees else ledger + [0, 1, 0], last)
    np.savez(tmp_path / run_view.CellSeries.FILE, version=np.array(run_view.CellSeries.VERSION), row_time=Run.times,
             columns=np.array(run_view.CellSeries._key([q])), **{"machines@recorded": seen})
    got = run_view.CellSeries(Run(), spec).series["machines"]
    assert list(got[:3]) == list(ledger)
    assert got[3] == last if agrees else np.isnan(got[3])


def test_the_first_tick_of_a_unit_is_given_where_it_was_recorded():
    _, D = _track_reply("tk-first", id="B")
    assert D["wanted"][:3] == [.25, .25, .5] and D["given"][:3] == [.25, .25, .4] and D["started"][0] is None


def _assembly_reply(**qs):
    """Two reactions of an assembly: A + 2 B -> AB2 + pi, and AB2 -> X."""
    from types import SimpleNamespace
    from unittest import mock

    import numpy as np
    part = lambda i, coeff=1: {"id": i, "name": f"the {i}", "species": f"{i}[c]", "coeff": coeff}     # noqa: E731
    eqs = {"r1": {"left": [part("A"), part("B", 2)], "right": [part("pi"), part("AB2")]}, "r2": {"left": [part("AB2")], "right": [part("X")]}}
    stoich = {"r1": {"stoich": {"A[c]": -1, "B[c]": -2, "pi[c]": 1, "AB2[c]": 1}}, "r2": {"stoich": {"AB2[c]": -1, "X[c]": 1}}}
    h = SimpleNamespace(_run=lambda qs: SimpleNamespace(name="asm"), _same_layout=lambda run: True, _model_name=lambda: "m",
                        _json=lambda body, status=200: (status, body),
                        index=SimpleNamespace(reaction=eqs.get, reactions=stoich, entries={"pi": {"kind": "metabolite"}}))
    P = {"key": "k", "label": "Assembly", "picture": "assembly", "reactions": "complexation"}
    E = {"ev": np.array([[1, 0], [2, 1], [0, 0]]), "rec": np.array([[True, True], [True, True], [False, False]])}
    with mock.patch.multiple(player_routes, _process=lambda h, k: P, _spec=lambda h: {}, _reactions_of=lambda h, P: ["r1", "r2"],
                             _series=lambda *a: SimpleNamespace(time=[0.0, 1.0, 2.0]), _events=lambda *a: E), \
            mock.patch.object(player_routes.run_view.CellSeries, "available", lambda run: True):
        return player_routes.process(h, {"key": "k", **qs})


def test_a_processs_reactions_are_listed_by_what_they_make_the_most_made_first():
    status, D = _assembly_reply()
    assert status == 200 and [(r["id"], r["made"], r["formed"]) for r in D["reactions"]] == [("r1", "the AB2", 3), ("r2", "the X", 1)]


def test_a_reactions_molecules_are_used_made_or_also_made():
    _, D = _assembly_reply(id="r1")
    assert {p["id"]: p["role"] for p in D["parts"]} == {"A": "used", "B": "used", "AB2": "made", "pi": "also"}
    assert {p["id"]: p["small"] for p in D["parts"]} == {"A": False, "B": False, "AB2": False, "pi": True}
    assert D["events"] == [1, 2, None] and D["rest"] == [0, -1, None]                      # what the other reaction takes of it


def test_the_proteins_being_made_are_named_by_the_models_index():
    from types import SimpleNamespace
    from unittest import mock
    h = SimpleNamespace(_run=lambda qs: SimpleNamespace(name="named"), _json=lambda body, status=200: (status, body),
                        index=SimpleNamespace(entries={"P1": {"short": "Prt", "gene": {"symbol": "prt"}}}),
                        regulation=lambda: {"monomers": {"P0": {"index": 0, "cistron": 0}, "P1": {"index": 1, "cistron": 1}}, "cistrons": [{"gene_id": "g0"}, {"gene_id": "g1"}]})
    kept = {0: {"i": 0, "rna": [], "ribo": [["77", 1, 30], ["77", 1, 90]]}, 1: {"i": 1, "rna": [], "ribo": [["78", 0, 5]]}}
    with mock.patch.multiple(player_routes, _spec=lambda h: {"per_molecule": {"x": 1}}, _series=lambda *a: SimpleNamespace(time=[0.0, 1.0, 2.0])), \
            mock.patch.dict(player_routes._MOLECULES, {("named", frozenset({3})): kept}):
        _, D = player_routes.molecules(h, {"units": "3", "i": "0", "n": "3"})
    assert D["proteins"] == {"0": {"id": "P0", "name": "P0", "gene": "g0"}, "1": {"id": "P1", "name": "Prt", "gene": "prt"}}
    assert D["frames"][2] == {"i": 2, "not_recorded": True}
