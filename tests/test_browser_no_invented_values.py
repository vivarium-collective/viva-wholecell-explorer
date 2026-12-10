"""The Explorer displays only what a run recorded or the model defines (viva_wholecell_explorer/AGENTS.md).

1. no gap-filling code: a new use fails here until it is listed below with its reason;
2. a value not recorded is null (not 0) in the API, and a column a lineage did not keep says so;
3. every point drawn is a recorded value at a recorded time, and when a lineage draws fewer ticks
   than it recorded, the reply says how many, so the panel can.
"""
import json
import math
import re
from pathlib import Path
from types import SimpleNamespace

import pyarrow as pa
import pyarrow.parquet as pq

from viva_wholecell_explorer import server
from viva_wholecell_explorer.run_view import chain_series, lineage_series
from viva_wholecell_explorer.server import Handler

BROWSER = Path(server.__file__).parent

# calls that fill, smooth or resample data. Code only: a mention in a comment or a string (ParCa's
# own interpolation, labelled as ParCa's) is not a use.
GAP_FILLING = re.compile(r"\.fillna\(|\.interpolate\(|\bnp\.interp\(|\bnan_to_num\(|\.ffill\(|\.bfill\("
                         r"|\.resample\(|scipy\.interpolate|\.fill_null\(|forward_fill|backward_fill")
# "<file>:<the line, stripped>": why it does not invent a value.
ALLOWED: dict = {
    'server.py:n = pc.list_value_length(t[P + "coordinates"]).fill_null(0).to_numpy().astype(int)':
        "a tick with no RNAP list counts 0 here only to be dropped: listed = n > 0 keeps it out of "
        "every series and average",
}


def _code(line: str) -> str:
    """The line without its comment and string literals."""
    line = re.sub(r"\"\"\".*?\"\"\"|'''.*?'''|\"(?:\\.|[^\"\\])*\"|'(?:\\.|[^'\\])*'", "\"\"", line)
    return line.split("#", 1)[0]


def test_the_explorer_has_no_gap_filling_code():
    found = []
    for f in sorted(BROWSER.glob("*.py")):
        for n, line in enumerate(f.read_text().splitlines(), 1):
            if GAP_FILLING.search(_code(line)) and f"{f.name}:{line.strip()}" not in ALLOWED:
                found.append(f"{f.name}:{n}: {line.strip()}")
    assert not found, ("The Explorer must not fill, smooth or resample data (viva_wholecell_explorer/AGENTS.md). "
                       "If one of these does not invent a value, list it in ALLOWED with the reason:\n"
                       + "\n".join(found))


def test_the_page_never_counts_a_missing_value_as_zero_in_a_running_total():
    # the one running total the page builds itself (made so far, from bins) stops at a gap
    page = (BROWSER / "static" / "index.html").read_text()
    assert "run += x || 0" not in page and "run += x ?? 0" not in page


def test_nan_and_infinity_reach_the_page_as_null_not_zero():
    obj = {"v": [1.0, float("nan"), float("inf"), 0.0], "m": {"x": float("-inf")}}
    assert json.loads(json.dumps(server._finite(obj), allow_nan=False)) == {"v": [1.0, None, None, 0.0], "m": {"x": None}}


def _lineage(root: Path, gens: dict, column="listeners__mass__dry_mass") -> Path:
    """A one-seed lineage: gens maps generation -> its recorded values, one per tick (60 s apart)."""
    lin = root / "exp"
    for g, vals in gens.items():
        part = (lin / "history" / "experiment_id=exp" / "variant=0" / "lineage_seed=0" /
                f"generation={g}" / f"agent_id={'0' * g}")
        part.mkdir(parents=True, exist_ok=True)
        pq.write_table(pa.table({"global_time": [60.0 * k for k in range(len(vals))], column: vals}), part / "0.pq")
    return lin / "history" / "experiment_id=exp" / "variant=0" / "lineage_seed=0"


def test_a_tick_recorded_as_nan_is_null_in_the_series_never_zero(tmp_path):
    d = _lineage(tmp_path, {1: [10.0, float("nan"), 12.0], 2: [20.0, 21.0, 22.0]})
    s = lineage_series(d, "listeners__mass__dry_mass")
    assert s["values"][:3] == [10.0, None, 12.0]
    assert s["generations"][0]["mean"] == 11.0          # the mean is of the recorded values only


def test_a_column_the_lineage_did_not_keep_says_so_and_has_no_values(tmp_path):
    d = _lineage(tmp_path, {1: [1.0, 2.0]})
    s = lineage_series(d, "listeners__mass__no_such_field")
    assert s["values"] == [] and s["time"] == []         # nothing drawn, not a line at 0


def test_every_point_drawn_is_a_recorded_value_at_a_recorded_time_and_the_reply_counts_them(tmp_path):
    vals = {1: [float(k) for k in range(100)], 2: [1000.0 + k for k in range(50)]}
    d = _lineage(tmp_path, vals)
    s = lineage_series(d, "listeners__mass__dry_mass", max_points_per_gen=10)
    # generation 2's clock starts where generation 1 ended (99 min), plus the 1 s gap the lineage axis keeps
    recorded = {60.0 * k: v for k, v in enumerate(vals[1])} | {60.0 * 99 + 1 + 60.0 * k: v for k, v in enumerate(vals[2])}
    assert s["time"] and all(t in recorded and recorded[t] == v for t, v in zip(s["time"], s["values"]))
    assert s["ticks"] == {"shown": len(s["time"]), "recorded": 150}
    assert s["ticks"]["shown"] < 150                      # fewer drawn: the panel says so (ticksNote)
    whole = lineage_series(d, "listeners__mass__dry_mass", max_points_per_gen=1000)
    assert whole["ticks"] == {"shown": 150, "recorded": 150}
    one = chain_series([d], "listeners__mass__dry_mass", max_points_per_gen=10)
    assert one["ticks"] == s["ticks"]


def test_a_lineage_fork_map_counts_the_ticks_it_draws():
    def gen(name, n):
        table = pa.table({"global_time": [float(k) for k in range(n)],
                          "listeners__replication_data__fork_coordinates": [[k] for k in range(n)],
                          "listeners__replication_data__fork_domains": [[0]] * n})
        return SimpleNamespace(name=name, times=[float(k) for k in range(n)], read_history=lambda cols: table.select(cols))
    me = SimpleNamespace(_lin_cache={}, LIN_POINTS=10, _replichores=lambda r: [10, 10],
                         _lineage_runs=lambda key: ({"run_name": "lin"}, [(1, gen("g1", 40)), (2, gen("g2", 40))]))
    me._forks_of = lambda r: Handler._forks_of(me, r)
    d, _ = Handler._lineage_forks(me, "lineage:/x")
    assert d["ticks"]["recorded"] == 80 and d["ticks"]["shown"] == len(set(d["t"])) < 80
    assert all(c == t - g["t0"] for t, c in zip(d["t"], d["c"]) for g in d["generations"]
               if g["t0"] <= t < g["t1"] or (g is d["generations"][-1] and t == g["t1"]))


def _rnap_gen(nb, ny, tmax, n):
    """One generation's RNAP map as _rnap_build returns it (nb x ny slices, n ticks)."""
    return {"nb": nb, "ny": ny, "tmax": tmax, "replichores": [10, 10],
            "all": [100] * (nb * ny), "stable": None, "domains": [1] * (nb * ny),
            "t": [tmax * k / n for k in range(n)], "n": [5 + k % 2 for k in range(n)], "n_stable": None}


def test_a_lineage_rnap_slice_with_no_recorded_tick_is_null_and_means_use_every_tick():
    # two generations of two slices each spread over 600 lineage slices: most hold no tick at all
    parts = [(1, _rnap_gen(2, 3, 60.0, 30)), (2, _rnap_gen(2, 3, 60.0, 30))]
    runs = [(g, SimpleNamespace(name=f"g{g}")) for g, _ in parts]
    me = SimpleNamespace(_lin_cache={}, LIN_NB=600, LIN_POINTS=10, _rnap_cache={f"g{g}": h for g, h in parts},
                         _lineage_runs=lambda key: ({"run_name": "lin"}, runs))
    d, _ = Handler._lineage_rnap(me, "lineage:/x")
    cells = d["all"]
    assert None in cells and 0 not in cells               # an empty slice is "no data", never 0 RNAPs
    assert all(v == 100 for v in cells if v is not None)  # a covered slice: the recorded mean
    assert d["ticks"] == {"shown": len(d["t"]), "recorded": 60} and len(d["t"]) < 60
    assert math.isclose(d["n_mean"], 5.5)                  # over all 60 recorded ticks, not the drawn ones


def test_a_generation_slice_with_no_recorded_tick_adds_nothing_to_the_lineage_map():
    g1, g2 = _rnap_gen(2, 1, 60.0, 30), _rnap_gen(2, 1, 60.0, 30)
    g2["all"] = [None, 300]                               # its first slice recorded no tick
    runs = [(1, SimpleNamespace(name="g1")), (2, SimpleNamespace(name="g2"))]
    me = SimpleNamespace(_lin_cache={}, LIN_NB=2, LIN_POINTS=6000, _rnap_cache={"g1": g1, "g2": g2},
                         _lineage_runs=lambda key: ({"run_name": "lin"}, runs))
    d, _ = Handler._lineage_rnap(me, "lineage:/x")
    # lineage slice 2 holds g2's two slices: only the recorded one (300) counts, not a 0 beside it
    assert d["all"] == [100, 300]


# ---- the page's own code (static/index.html): the same rules as the server's -----------------------

PAGE = BROWSER / "static" / "index.html"

# "<snippet of the line>": why this `|| 0` / `?? 0` puts no invented 0 on screen. A new one fails
# until it is listed here; a value shown to the reader goes through fmt/compact/signed/mins/num,
# which print a missing value as "—".
ZERO_DEFAULTS_ALLOWED = {
    "x.recorded.generation : (x.generation || 0)": "a sort key for the run menu, not a shown value",
    "(host._seq || 0) + 1": "a request counter",
    "x.s.time[x.s.time.length - 1] || 0)) || 1": "the time axis's extent",
    "const v = pt.v[k] || 0, y0 = Y(base)": "a histogram bin with no entries is a count of 0",
    "under[dm] = Math.max(under[dm] || 0,": "how many fork lines share a path (a line width)",
    "2 + 3 * (under[dm] || 0)": "how many fork lines share a path (a line width)",
    "bar2((other[w.writer] || {})[side] || 0, side)": "a process absent from the compared run draws no bar; its net shows –",
    "Math.abs(r.rate.forward || 0), Math.abs(r.rate.reverse || 0)": "a sort key for the reactions list",
    "(D.per_category || {}).parameters) || 0": "a count shown only when it is not 0",
    "Math.max(t[t.length - 1] || 0, ...series.map(": "the time axis's extent",
}


def _page_code():
    """The page's script lines, comments dropped (a // comment may name what it forbids)."""
    for n, line in enumerate(PAGE.read_text().splitlines(), 1):
        yield n, re.sub(r"(^|\s)//.*$", "", line)


def test_the_page_puts_no_zero_in_place_of_a_missing_value():
    found = [f"index.html:{n}: {line.strip()[:160]}" for n, line in _page_code()
             if re.search(r"(\|\||\?\?)\s*0(?![.\d])", line)
             and not any(k in line for k in ZERO_DEFAULTS_ALLOWED)]
    assert not found, ("a missing value must show as missing, not 0 (viva_wholecell_explorer/AGENTS.md). "
                       "Use fmt/compact/num, which print it as —, or list it in ZERO_DEFAULTS_ALLOWED "
                       "with the reason:\n" + "\n".join(found))
    page = PAGE.read_text()
    stale = [k for k in ZERO_DEFAULTS_ALLOWED if k not in page]
    assert not stale, f"no longer in the page, drop from ZERO_DEFAULTS_ALLOWED: {stale}"


def test_the_formatters_print_a_missing_value_as_a_dash():
    page = PAGE.read_text()
    for name in ("fmt", "compact", "signed", "mins", "num", "perS"):
        m = re.search(rf"const {name} = \((\w+)\) => \{{?\s*(.{{0,160}})", page, re.S)
        assert m, name
        body = m.group(2)
        assert re.search(rf"missing\({m.group(1)}\)|{m.group(1)} == null", body), \
            f"{name}() must print a missing value as —, not 0 (Number(null) is 0): {body[:120]}"


def test_no_line_on_the_page_is_drawn_across_a_gap():
    page = PAGE.read_text()
    # the line charts draw through segments(), which starts a new stretch at every missing value
    seg = re.search(r"function segments\(n, xAt, yAt, v\) \{(.*?)\n\}", page, re.S).group(1)
    assert "v[i] == null" in seg and "cur = null; continue;" in seg
    assert "if (v[i] == null) { pen = false; continue; }" in page          # drawLines
    # a <polyline> joins every point it is given: only the fork lines, already split per fork
    poly = [l.strip()[:140] for _, l in _page_code() if "<polyline" in l]
    assert len(poly) == 1 and "Object.values(segs)" in poly[0], poly


def test_the_page_has_no_interpolation_or_smoothing():
    found = [f"index.html:{n}: {line.strip()[:140]}" for n, line in _page_code()
             if re.search(r"\blerp\b|\binterpolat\w*\s*\(|\bmovingAverage\b|\bsmooth\w*\s*\(|"
                          r"\bspanGaps\b|\bconnectNulls\b|\bfillGaps?\b", line)]
    assert not found, "the page must not fill or smooth recorded data:\n" + "\n".join(found)


def test_every_view_draws_every_recorded_tick():
    # no sampling anywhere: a fresh session once read a panel's 543 drawn points as the whole
    # 2,707-tick series, and evenly spaced sampling hides a one-tick spike (AGENTS.md)
    import inspect
    from viva_wholecell_explorer import run_view
    for fn, arg in ((run_view.entity_series, "max_points"), (run_view.recorded_columns, "max_points"),
                    (run_view.lineage_series, "max_points_per_gen"), (run_view.chain_series, "max_points_per_gen")):
        assert inspect.signature(fn).parameters[arg].default is None, fn.__name__
    assert Handler.LIN_POINTS is None
    src = (BROWSER / "server.py").read_text()
    assert "len(t) // 600" not in src
    # and the page says so if a reply ever does carry fewer than recorded
    assert PAGE.read_text().count("thinNote(d)") >= 3


def test_charts_take_min_and_max_by_loop_not_spread():
    # Math.min(...series) passes every value as an argument: with every recorded tick drawn, a
    # multiseed line (~220,000 values) overflowed the stack and the charts never drew
    page = PAGE.read_text()
    for fn in ("drawLines", "drawCount", "drawRate", "drawMini", "drawSpark", "drawHistBars"):
        body = re.search(rf"function {fn}\(.*?\n\}}\n", page, re.S).group(0)
        assert not re.search(r"Math\.(min|max)\((\w+, )?\.\.\.", body), fn
