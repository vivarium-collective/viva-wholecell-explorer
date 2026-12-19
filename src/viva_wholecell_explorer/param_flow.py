"""Where a parameter goes: which of the cell's processes are handed it, directly or through a value ParCa makes
from it, and which of ParCa's functions read it.

Read from the model checkout's code, never from names that look alike: a parameter is an attribute of sim_data
(``constants.synthetase_charging_rate``, ``mass.cell_water_mass_fraction``, ``growth_rate_parameters.ppGpp_conc``)
or a column of a table ParCa reads, and every link here is a place in the code that reads exactly that. Three kinds of
place are followed:

* a process' configuration (``get_<process>_config``): the process is handed the value, under
  the name of the setting the read is in;
* a method of one of sim_data's classes: the fields of its object the value reaches inside the method
  (``self.KD_RelA = constants.KD_RelA_ribosome * adjustment``), and, for a method others call, the method itself;
* a function of one of ParCa's steps: the fields of sim_data it assigns from the value.

What the last two reach is followed the same way, so a value ParCa turns into another is traced to the process handed
that one. Following stops at a table (its readers take other columns of it, so they say nothing of this value), and
after DEPTH values made one from the other. A value read only under a condition carries the condition, as written.
"""
from __future__ import annotations

import ast
import copy
import json
import re
from pathlib import Path

from viva_wholecell_explorer import builders, data_routes
from viva_wholecell_explorer.data_routes import _chain

#: how many values ParCa makes one from the other are followed before the process handed the last
DEPTH = 2


def _under(c: list) -> "list | None":
    """A chain's part below sim_data, however the code names it there (``sd`` is ParCa's steps' name for it)."""
    return c[1:] if c[:1] in (["sim_data"], ["sd"]) else c[2:] if c[:2] == ["self", "sim_data"] else None


def _strip(c: list) -> "str | None":
    """A chain below sim_data as ``part.field``: ``process.transcription.rna_data.x`` -> ``transcription.rna_data``."""
    if c[:1] == ["process"]:
        c = c[1:]
    return ".".join(c[:2]) if len(c) > 1 else (c[0] if c else None)


class _Reads(ast.NodeVisitor):
    """The sim_data values and raw tables' columns one expression reads, given what local names carry."""

    def __init__(self, home, alias, taint):
        self.home, self.alias, self.taint, self.out = home, alias, taint, set()

    def value_of(self, c):
        if _under(c) is not None:
            return _strip(_under(c))
        if c and c[0] in self.alias:
            return _strip(self.alias[c[0]] + c[1:])
        if c[:1] == ["self"] and len(c) > 1 and self.home is not None:
            return f"{self.home}.{c[1]}" if self.home else _strip(c[1:])
        return None

    def visit_Attribute(self, n):
        v = self.value_of(_chain(n))
        if v:
            self.out.add(v)
        else:
            self.generic_visit(n)

    def visit_Name(self, n):
        self.out |= self.taint.get(n.id, set())

    def visit_Subscript(self, n):
        c = _chain(n.value)                                  # raw_data.mass_parameters["cell_water_mass_fraction"]
        if c[:1] == ["raw_data"] and isinstance(n.slice, ast.Constant) and isinstance(n.slice.value, str):
            self.out.add(f"raw:{'.'.join(c[1:])}[{n.slice.value}]")
        elif isinstance(n.slice, ast.Constant) and isinstance(n.slice.value, str) and self.value_of(c):
            self.out.add(f"{self.value_of(c)}[{n.slice.value}]")          # one named value of a set of them
        self.generic_visit(n)

    def visit_Call(self, n):
        # f(raw_data.table, "column"): a helper handed a table and the column to take from it
        tables = [_chain(a) for a in n.args if isinstance(a, ast.Attribute)]
        for t in tables:
            if t[:1] == ["raw_data"]:
                for a in n.args:
                    if isinstance(a, ast.Constant) and isinstance(a.value, str):
                        self.out.add(f"raw:{'.'.join(t[1:])}[{a.value}]")
        self.generic_visit(n)

    def _comp(self, n):
        rows = {}                                            # [d["column"] for d in raw_data.table]
        for g in n.generators:
            c = _chain(g.iter)
            if c[:1] == ["raw_data"] and isinstance(g.target, ast.Name):
                rows[g.target.id] = ".".join(c[1:])
        for x in ast.walk(n):
            if isinstance(x, ast.Subscript) and isinstance(x.value, ast.Name) and x.value.id in rows \
                    and isinstance(x.slice, ast.Constant) and isinstance(x.slice.value, str):
                self.out.add(f"raw:{rows[x.value.id]}[{x.slice.value}]")
        self.generic_visit(n)

    visit_ListComp = visit_SetComp = visit_GeneratorExp = visit_DictComp = _comp


def _target(t, home, alias) -> "str | None":
    """The sim_data value an assignment writes: a field of its own object, or of a part of sim_data."""
    while isinstance(t, ast.Subscript):
        t = t.value
    if not isinstance(t, ast.Attribute):
        return None
    return _Reads(home, alias, {}).value_of(_chain(t))


def _function(fn, home, where, edges, reads, bound):
    """One function: ``edges`` {value: {value made from it}}, ``reads`` {value: [place it is read]}."""
    alias = dict(bound)
    for n in ast.walk(fn):
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
            c = _chain(n.value)
            below = _under(c)
            if below and (len(below) == 1 or below[0] == "process" and len(below) == 2):
                alias[n.targets[0].id] = below
            elif home == "" and c[:2] == ["self", "process"] and len(c) == 3:      # sim_data's own methods
                alias[n.targets[0].id] = c[1:]
    taint: dict = {}
    when: list = []                              # the conditions the statement being read is under

    def get(e):
        if e is None:
            return set()
        r = _Reads(home, alias, taint)
        r.visit(e)
        return r.out

    def put(t, r):
        v = _target(t, home, alias)
        if v:
            for x in r - {v}:
                edges.setdefault(x, {}).setdefault(v, dict(where, when=when[-1] if when else None))
        elif isinstance(t, ast.Name):
            taint[t.id] = set(r)
        elif isinstance(t, (ast.Tuple, ast.List)):
            for e in t.elts:
                put(e, r)
        elif isinstance(t, (ast.Subscript, ast.Attribute, ast.Starred)):
            while isinstance(t, (ast.Subscript, ast.Attribute, ast.Starred)):
                t = t.value
            # a step's working dict holds many unrelated values: what goes in does not come out with every read of it
            if isinstance(t, ast.Name) and home is not None:
                taint.setdefault(t.id, set()).update(r)

    def run(body):
        for st in body:
            if isinstance(st, ast.Assign):
                r = get(st.value)
                for t in st.targets:
                    put(t, r)
            elif isinstance(st, (ast.AugAssign, ast.AnnAssign)):
                r = get(st.value)
                if isinstance(st, ast.AugAssign) and isinstance(st.target, ast.Name):
                    r = r | taint.get(st.target.id, set())
                put(st.target, r)
            elif isinstance(st, (ast.For, ast.AsyncFor)):
                r = get(st.iter)
                for _ in range(2):
                    put(st.target, r)
                    run(st.body)
                run(st.orelse)
            elif isinstance(st, ast.If):
                test = ast.unparse(st.test)
                for body, cond in ((st.body, test), (st.orelse, f"not ({test})")):
                    when.append(cond)
                    run(body)
                    when.pop()
            elif isinstance(st, ast.While):
                run(st.body)
            elif isinstance(st, (ast.With, ast.AsyncWith)):
                run(st.body)
            elif isinstance(st, ast.Try):
                for b in (st.body, *[h.body for h in st.handlers], st.orelse, st.finalbody):
                    run(b)
            elif isinstance(st, ast.Expr) and isinstance(st.value, ast.Call) and isinstance(st.value.func, ast.Attribute):
                put(st.value.func.value, set().union(set(), *(get(a) for a in st.value.args), *(get(k.value) for k in st.value.keywords)))
            elif isinstance(st, ast.Return) and st.value is not None and home is not None and not fn.name.startswith("__"):
                me = f"{home}.{fn.name}" if home else fn.name          # what a method gives back: the method is that value
                for x in get(st.value) - {me}:
                    edges.setdefault(x, {}).setdefault(me, dict(where, when=when[-1] if when else None))
    run(fn.body)
    every = _Reads(home, alias, {})
    for st in fn.body:
        every.visit(st)
    stored = _Reads(home, alias, {})
    loads = _Reads(home, alias, {})
    for n in ast.walk(fn):
        if isinstance(n, ast.Attribute):
            v = loads.value_of(_chain(n))
            if v:
                (loads if isinstance(n.ctx, ast.Load) else stored).out.add(v)
    for x in (every.out - stored.out) | loads.out:
        reads.setdefault(x, []).append(where)


def _bindings(trees) -> dict:
    """``{function name: {argument: chain below sim_data}}``: an argument every call gives the same part of sim_data
    (a method handed the constants), so reads of it are reads of that part."""
    args: dict = {}
    for t in trees:
        for n in ast.walk(t):
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
                names = [a.arg for a in n.args.args]
                args.setdefault(n.name, names[1:] if names[:1] == ["self"] else names)
    got: dict = {}
    for t in trees:
        for n in ast.walk(t):
            if not isinstance(n, ast.Call):
                continue
            f = getattr(n.func, "attr", None) or getattr(n.func, "id", None)
            if f not in args:
                continue
            for a, v in [*zip(args[f], n.args), *((k.arg, k.value) for k in n.keywords if k.arg)]:
                c = _chain(v)
                below = _under(c)
                got.setdefault(f, {}).setdefault(a, set()).add(tuple(below) if below else None)
    return {f: {a: list(next(iter(v))) for a, v in by.items() if len(v) == 1 and None not in v} for f, by in got.items()}


def _hosts(trees, home) -> dict:
    """``{raw table: [part]}``: the part of sim_data whose class takes every name of a table as its own attribute
    (``self.__dict__.update(raw_data.parameters)``, or ``setattr(self, name, value)`` over its rows)."""
    out: dict = {}
    for t in trees:
        for cls in (n for n in t.body if isinstance(n, ast.ClassDef) and home.get(n.name)):
            for fn in (f for f in cls.body if isinstance(f, ast.FunctionDef)):
                named = {n.targets[0].id: ".".join(_chain(n.value)[1:]) for n in ast.walk(fn) if isinstance(n, ast.Assign)
                         and isinstance(n.targets[0], ast.Name) and _chain(n.value)[:1] == ["raw_data"] and len(_chain(n.value)) > 1}
                table = lambda e: named.get(getattr(e, "id", None)) or (".".join(_chain(e)[1:]) if _chain(e)[:1] == ["raw_data"] and len(_chain(e)) > 1 else None)  # noqa: E731
                got = set()
                for n in ast.walk(fn):
                    if isinstance(n, ast.For) and any(isinstance(x, ast.Call) and (
                            _chain(x.func) == ["self", "__setattr__"] or getattr(x.func, "id", None) == "setattr"
                            and getattr(x.args[0], "id", None) == "self") for x in ast.walk(n)):
                        it = n.iter.func.value if isinstance(n.iter, ast.Call) and isinstance(n.iter.func, ast.Attribute) else n.iter
                        got.add(table(it))
                    elif isinstance(n, ast.Call) and _chain(n.func) == ["self", "__dict__", "update"] and n.args:
                        got.add(table(n.args[0]))
                    elif isinstance(n, ast.Call) and n.args and getattr(n.args[0], "id", None) == "self":
                        got.update(table(a) for a in n.args[1:])          # a helper given the object and the table
                for x in got - {None}:
                    out.setdefault(x, []).append(_strip(home[cls.name].split(".")))
    return out


def starts_of(graph: dict, table: str, name: str) -> list:
    """The names the parameter ``name`` of the raw table ``table`` has in ParCa's code."""
    table = table.replace("__", ".")
    own = [f"{p}.{n}" for p in graph["hosts"].get(table, []) for n in dict.fromkeys((name, name.lstrip("_")))]
    keyed = sorted(x for x in {*graph["reads"], *graph["edges"]} if x.endswith(f"[{name}]") and not x.startswith("raw:"))
    return [*own, f"raw:{table}[{name}]", *keyed]


def _choices(e, cond=None) -> list:
    """An expression's parts, each with the condition it is taken under: ``a if test else b`` is two."""
    got = []

    class Split(ast.NodeTransformer):
        def visit_IfExp(self, n):
            t = ast.unparse(n.test)
            for part, c in ((n.body, t), (n.orelse, f"not ({t})")):
                got.extend(_choices(part, f"{cond} and {c}" if cond else c))
            return ast.Constant(None)
    rest = Split().visit(copy.deepcopy(e))
    return [(rest, cond), *got]


def _configs(path: Path, when: dict) -> dict:
    """``{value: {process: [setting, ...]}}``: what each process' configuration is handed, and under which name.
    ``when`` is filled with the condition of a setting only sometimes handed it: ``{(value, process, setting): test}``."""
    out: dict = {}
    for cls in (n for n in ast.parse(path.read_text(encoding="utf-8")).body if isinstance(n, ast.ClassDef)):
        for m in cls.body:
            if not (isinstance(m, ast.FunctionDef) and m.name.startswith("get_") and m.name.endswith("_config")):
                continue
            proc, alias, taint = m.name[4:-7], {}, {}
            for n in ast.walk(m):
                if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                    c = _chain(n.value)
                    if c[:2] == ["self", "sim_data"] and len(c) <= 4:
                        alias[n.targets[0].id] = c[2:]
                    else:
                        r = _Reads(None, alias, taint)
                        r.visit(n.value)
                        taint[n.targets[0].id] = r.out

            def named(d, under=None):
                for k, v in zip(d.keys, d.values):
                    key = under or (k.value if isinstance(k, ast.Constant) else None)
                    if isinstance(v, ast.Dict):
                        named(v, key)
                        continue
                    for part, cond in _choices(v):
                        r = _Reads(None, alias, taint)
                        r.visit(part)
                        for x in r.out:
                            got = out.setdefault(x, {}).setdefault(proc, [])
                            if key and key not in got:
                                got.append(key)
                                if cond:
                                    when[(x, proc, key)] = cond
                            elif not cond:
                                when.pop((x, proc, key), None)
            for n in ast.walk(m):
                if isinstance(n, ast.Dict):
                    named(n)
                    break                                   # the configuration itself; nested ones are named by its keys
    return out


def _process_names(path: Path) -> dict:
    """``{configuration: [process name in the cell]}``, from the code that picks a process' configuration by its name."""
    out: dict = {}
    for n in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(n, ast.Dict):
            for k, v in zip(n.keys, n.values):
                c = _chain(v) if isinstance(v, ast.Attribute) else []
                if isinstance(k, ast.Constant) and len(c) == 2 and c[0] == "self" and c[1].startswith("get_") and c[1].endswith("_config"):
                    out.setdefault(c[1][4:-7], []).append(k.value)
    return out


def code_graph() -> dict:
    """Every read of a sim_data value in ParCa and in the processes' configurations."""
    from viva_wholecell_explorer.model_flow import SIM_DATA_PY
    scans = data_routes._scan_all()
    home = data_routes._sim_data_paths(scans)
    home[data_routes.SIM_DATA_ROOT] = ""
    edges: dict = {}
    reads: dict = {}
    trees = {s.path: ast.parse(s.path.read_text(encoding="utf-8")) for s in scans}
    bound = _bindings(trees.values())
    for s in scans:
        rel = data_routes._rel(s.path)
        step = s.path.stem.split("_")[1] if s.path.stem.startswith("step_") else None
        for top in trees[s.path].body:
            cls = top.name if isinstance(top, ast.ClassDef) else None
            part = None if cls not in home else _strip(home[cls].split(".")) if home[cls] else ""
            for fn in (top.body if cls else [top]):
                if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    _function(fn, part, {"code": f"{rel}:{fn.lineno}", "fn": f"{cls}.{fn.name}" if cls else fn.name,
                                         "step": int(step) if step and step.isdigit() else None}, edges, reads, bound.get(fn.name, {}))
    columns = data_routes.config_columns()
    tables = {f"{part}.{f}" for part, procs in columns.items() for fs in procs.values() for f, cs in fs.items() if cs != ["*"]}
    when: dict = {}
    return {"edges": edges, "reads": reads, "configs": _configs(Path(str(SIM_DATA_PY)), when), "when": when, "tables": tables,
            "hosts": _hosts(trees.values(), home), "processes": _process_names(Path(str(SIM_DATA_PY)))}


def named_in(name: str, root: Path) -> list:
    """The model's own code files that name ``name`` at all, as a whole word: a check on the tracing by plain text,
    so "nothing reads it" is said only of a parameter no code even names."""
    word = re.compile(rf"(?<!\w){re.escape(name)}(?!\w)")
    return sorted(str(p.relative_to(root)) for p in root.rglob("*.py")
                  if "tests" not in p.parts and word.search(p.read_text(encoding="utf-8", errors="ignore")))


def flow(graph: dict, starts: list) -> dict:
    """Where the values ``starts`` (the names one parameter has) go: ``processes`` [{process, settings, via}], each by
    the fewest values between (``via``: those ParCa makes on the way), and ``read_by``, the places in ParCa that read
    the parameter itself. Both empty: no code was found that reads it."""
    best: dict = {}
    seen = set(starts)
    level = [(x, [], []) for x in starts]
    while level:
        nxt = []
        for x, via, conds in level:
            for proc, keys in (graph["configs"].get(x) or {}).items():
                if x in graph["tables"]:
                    continue
                if proc not in best:
                    best[proc] = {"process": proc, "settings": list(keys), "via": via, "when": conds,
                                  "setting_when": {k: graph["when"][(x, proc, k)] for k in keys if (x, proc, k) in graph["when"]}}
                elif best[proc]["via"] == via:
                    best[proc]["settings"] += [k for k in keys if k not in best[proc]["settings"]]
                    best[proc]["setting_when"].update({k: graph["when"][(x, proc, k)] for k in keys if (x, proc, k) in graph["when"]})
            if x in graph["tables"] or len(via) >= DEPTH:
                continue
            for y, w in sorted((graph["edges"].get(x) or {}).items()):
                if y not in seen:
                    seen.add(y)
                    nxt.append((y, via + [y], conds + ([w["when"]] if w.get("when") else [])))
        level = nxt
    places, got = [], set()
    for x in starts:
        for w in graph["reads"].get(x) or []:
            if w["fn"] not in got:
                got.add(w["fn"])
                places.append(w)
    return {"processes": sorted(best.values(), key=lambda b: (len(b["via"]), b["process"])), "read_by": places,
            "makes": [{"value": y, "table": y in graph["tables"], **w} for y, w in
                      sorted({y: w for x in starts for y, w in (graph["edges"].get(x) or {}).items()}.items())]}


def list_values(family: "str | None") -> dict:
    """``{parameter list: [value, ...]}``: which values the model's builder reads each list from (its
    ``parameter_values.json``), so what reads a whole list is said once. Empty for a model that does not say."""
    f = builders._source_dir() / (family or "-") / "parameter_values.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.is_file() else {}


def in_cell(graph: dict, got: dict, processes: dict) -> dict:
    """``got`` (``flow``) with each process as the cell has it: its page and its name there, and the value
    each setting on that page has in it (``shown``). Configurations the cell builds no process from are left out of ``processes`` and counted in
    ``elsewhere``: the model's code has processes this cell does not run."""
    by = {}
    for path, p in processes.items():
        base = re.sub(r"_(requester|evolver)$", "", path.rsplit("/", 1)[-1])
        by.setdefault(base, []).append((path, p))
    out, elsewhere = [], []
    for x in got["processes"]:
        here = next((by[n] for n in [*graph["processes"].get(x["process"], []), x["process"], x["process"].replace("_", "-")] if n in by), None)
        if here is None:
            elsewhere.append(x["process"])
            continue
        path, p = next(((q, p) for q, p in here if not q.endswith("_requester")), here[0])        # the half that acts
        label = re.sub(r" (requester|evolver)$", "", p.get("label") or x["process"])
        out.append(dict(x, path=path, label=label, shown={k: p["settings"][k] for k in x["settings"] if k in (p.get("settings") or {})}))
    return dict(got, processes=out, elsewhere=elsewhere)
