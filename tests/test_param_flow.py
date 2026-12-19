"""Where a parameter goes, read from a model's code (param_flow): a small made-up ParCa whose constants each reach a
process another way. A link is only ever a place in the code that reads exactly that value."""
from __future__ import annotations

import re
import textwrap
from pathlib import Path

import pytest

from viva_wholecell_explorer import builders, data_routes, model_flow, param_flow

ROOT = data_routes.SIM_DATA_ROOT
CODE = {
    "simulation_data.py": f'''
        class {ROOT}:
            def initialize(self, raw_data):
                self.constants = Constants(raw_data)
                self.growth = Growth(raw_data, self)
                self.process = Process(raw_data, self)
    ''',
    "process.py": '''
        class Process:
            def __init__(self, raw_data, sim_data):
                self.charging = Charging(raw_data, sim_data)
    ''',
    "constants.py": '''
        class Constants:
            def __init__(self, raw_data):
                parameters = raw_data.parameters
                self.__dict__.update(parameters)
    ''',
    "growth.py": '''
        class Growth:
            def __init__(self, raw_data, sim_data):
                load_into(self, raw_data.growth_table)
                self._curve = fit([d["active"] for d in raw_data.growth_table])

            def get_active(self, t):
                return use(t, self._curve)
    ''',
    "charging.py": '''
        class Charging:
            def __init__(self, raw_data, sim_data):
                self._weights(sim_data.constants)
                kms = {}
                for aa in raw_data.kms:
                    kms[aa] = raw_data.kms.get(aa, sim_data.constants.km_default)
                self.kms = order(kms)
                table = np.zeros(4)
                table["rate"] = sim_data.constants.stable_rate
                self.table = table

            def _weights(self, constants):
                if self.solver == "linear":
                    self.weight = constants.weight_linear
                else:
                    self.weight = constants.weight_other
    ''',
    "step_03_fit.py": '''
        def fit_cost(sim_data):
            used = sim_data.constants.cost_a
            left = sim_data.constants.cost_b - used
            sim_data.constants.left_over = left
            specs = {}
            specs["one"] = sim_data.constants.only_parca
            sim_data.constants.direct = specs["other"]
    ''',
    "fitting.py": '''
        def scale(total, share):
            return total * share

        def fit(sim_data, expression, extra):
            made = scale(sim_data.constants.fit_in, expression)
            extra["x"] = sim_data.constants.filled
            return made, sim_data.constants.second_place

        def other_use(sim_data):
            sim_data.constants.unrelated = scale(sim_data.constants.other_in, 2)

        def at_rate(t, a, b):
            return a * t + b

        def collect(sim_data):
            xs = []
            xs.append(sim_data.constants.first_in)
            xs.append(sim_data.constants.later_in)
            sim_data.process.charging.collected = make(xs)

        def spread(sim_data):
            sim_data.process.charging.curve = at_rate(1.5, **sim_data.constants.curve_params)
    ''',
    "step_05_store.py": '''
        from parca.fitting import fit

        class Store:
            def update(self, state):
                sd = facade(state)
                box = {}
                (made, second) = fit(sd, sd.constants.expr_in, box)
                sd.process.charging.fitted = made
                sd.process.charging.second = second
                sd.process.charging.filled_out = box
                sd.process.charging.table["col_a"] = sd.constants.col_value
    ''',
}
CONFIG = '''
    class LoadSimData:
        def get_config_by_name(self, name):
            return {"cell-charging": self.get_charging_config, "cell-other": self.get_other_config}[name]()

        def get_charging_config(self):
            constants = self.sim_data.constants
            charging = self.sim_data.process.charging
            return {"kS": convert(constants.direct), "KM": charging.kms, "w": charging.weight,
                    "left": constants.left_over, "nested": {"a": self.sim_data.growth.get_active},
                    "most": convert(constants.fast if self.variable else constants.slow), "base": constants.slow,
                    "rates": charging.table["other"], "names": charging.table["id"],
                    "fitted": charging.fitted, "second": charging.second, "filled": charging.filled_out,
                    "curve": charging.curve, "collected": charging.collected}

        def get_other_config(self):
            return {"x": self.sim_data.constants.elsewhere, "a": self.sim_data.process.charging.table["col_a"]}
'''


@pytest.fixture
def graph(tmp_path, monkeypatch):
    parca = tmp_path / "parca"
    parca.mkdir()
    for name, text in CODE.items():
        (parca / name).write_text(textwrap.dedent(text))
    (tmp_path / "config.py").write_text(textwrap.dedent(CONFIG))
    monkeypatch.setattr(data_routes, "PARCA", parca)
    monkeypatch.setattr(data_routes, "KB_PY", parca / "none.py")
    monkeypatch.setattr(data_routes, "_rel", lambda p: Path(p).name)
    monkeypatch.setattr(model_flow, "SIM_DATA_PY", tmp_path / "config.py")
    return param_flow.code_graph()


def _goes(graph, name, table="parameters"):
    got = param_flow.flow(graph, param_flow.starts_of(graph, table, name))
    return {p["process"]: (p["settings"], p["via"]) for p in got["processes"]}, got


@pytest.mark.parametrize("name, settings, via", [
    ("direct", ["kS"], []),                                       # handed over as it is, under another name
    ("km_default", ["KM"], ["charging.kms"]),                     # through a dict filled in a loop
    ("cost_a", ["left"], ["constants.left_over"]),                # through a step's arithmetic
    ("cost_b", ["left"], ["constants.left_over"]),
])
def test_a_constant_is_traced_to_the_setting_it_ends_in(graph, name, settings, via):
    assert _goes(graph, name)[0] == {"charging": (settings, via)}


@pytest.mark.parametrize("name, settings", [
    ("fit_in", ["fitted"]),            # read inside a function, out with what it gives back, stored by the step
    ("expr_in", ["fitted"]),           # handed to the function as an argument, through a helper, out again
    ("second_place", ["second"]),      # one place of the tuple it gives back: only that place
    ("filled", ["filled"]),            # put into an argument the function fills in
])
def test_a_value_is_followed_through_parcas_functions(graph, name, settings):
    to, got = _goes(graph, name)
    assert {k: v[0] for k, v in to.items()} == {"charging": settings}
    hop = got["processes"][0]["hops"][0]
    assert (hop["fn"], hop["step"]) == ("Store.update", 5)


def test_arguments_spread_with_stars_are_followed(graph):
    """``at_rate(t, **params)``: what goes into the spread argument comes out with what the function gives back."""
    assert _goes(graph, "curve_params")[0] == {"charging": (["curve"], ["charging.curve"])}


@pytest.mark.parametrize("name", ["first_in", "later_in"])
def test_values_appended_one_after_another_are_all_kept(graph, name):
    assert _goes(graph, name)[0] == {"charging": (["collected"], ["charging.collected"])}


def test_a_helper_two_functions_call_does_not_link_them(graph):
    """``scale`` is called by ``fit`` and by ``other_use``: what one hands it does not come out of the other's call."""
    assert "constants.unrelated" not in graph["edges"].get("constants.fit_in", {})
    assert "charging.fitted" not in graph["edges"].get("constants.other_in", {})
    assert _goes(graph, "other_in")[0] == {}


def test_a_column_written_reaches_only_the_processes_that_read_that_column(graph):
    """The step writes one column of a table: the process reading that column is handed it, the one reading others is not."""
    assert _goes(graph, "col_value")[0] == {"other": (["a"], ["charging.table[col_a]"])}


def test_a_table_column_is_traced_through_a_method(graph):
    assert _goes(graph, "active", "growth_table")[0] == {"charging": (["nested"], ["growth._curve", "growth.get_active"])}


def test_a_value_used_under_a_condition_says_which(graph):
    """The argument is the constants part, since every call passes it; each branch has its own condition."""
    when = {n: _goes(graph, n)[1]["processes"][0]["when"] for n in ("weight_linear", "weight_other")}
    assert when == {"weight_linear": ["self.solver == 'linear'"], "weight_other": ["not (self.solver == 'linear')"]}


def test_a_setting_handed_one_of_two_values_says_when(graph):
    """``fast if self.variable else slow``: each is handed over only on its side of the choice."""
    fast, slow = (_goes(graph, n)[1]["processes"][0] for n in ("fast", "slow"))
    assert (fast["settings"], fast["setting_when"]) == (["most"], {"most": "self.variable"})
    assert (slow["settings"], slow["setting_when"]) == (["most", "base"], {"most": "not (self.variable)"})


def test_a_table_is_not_followed_to_the_readers_of_its_other_columns(graph):
    to, got = _goes(graph, "stable_rate")
    assert to == {} and [(m["value"], m["table"]) for m in got["makes"]] == [("charging.table", True)]


def test_a_constant_only_parca_reads_says_where(graph):
    to, got = _goes(graph, "only_parca")
    assert to == {} and [(w["fn"], w["step"]) for w in got["read_by"]] == [("fit_cost", 3)]


def test_a_constant_nothing_reads_is_told_from_one_not_traced(graph, tmp_path):
    to, got = _goes(graph, "orphan")
    assert to == {} and not got["read_by"] and not got["makes"]
    assert param_flow.named_in("orphan", tmp_path) == []
    (tmp_path / "late.py").write_text("x = lookup('orphan')\ny = orphan_two\n")
    assert param_flow.named_in("orphan", tmp_path) == ["late.py"]             # named, so "nothing reads it" is not said
    assert param_flow.named_in("two", tmp_path) == []                        # a whole word


def test_only_the_processes_the_cell_runs_are_listed(graph):
    cell = {"cell/0/cell-charging_requester": {"label": "charging requester", "settings": {"kS": 1}},
            "cell/0/cell-charging_evolver": {"label": "charging", "settings": {"kS": 1}}}
    got = param_flow.in_cell(graph, _goes(graph, "direct")[1], cell)
    assert [(p["path"], p["label"], p["shown"]) for p in got["processes"]] == [("cell/0/cell-charging_evolver", "charging", {"kS": 1})]
    got = param_flow.in_cell(graph, _goes(graph, "elsewhere")[1], cell)
    assert got["processes"] == [] and got["elsewhere"] == ["other"]


def test_a_models_lists_are_ones_the_explorer_has():
    from viva_wholecell_explorer.catalog import PARAM_SUBS
    files = list(builders._source_dir().glob("*/parameter_values.json"))
    assert files
    for f in files:
        lists = param_flow.list_values(f.parent.name)
        assert lists and set(lists) <= {k for k, _, _ in PARAM_SUBS}
        assert all(re.fullmatch(r"\w+\.\w+(\[\w+\])?", v) for vs in lists.values() for v in vs)
    assert param_flow.list_values("no such model") == {}
