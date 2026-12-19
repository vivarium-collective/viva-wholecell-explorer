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
that one. ParCa's own functions (``expressionConverge``, ``fitExpression``) are followed through their calls: what a call
is handed goes into the function's argument of that name, and what the function gives back comes out where it is called,
each place of a tuple it gives back on its own. Each function is read once into a summary (which of its arguments
reach what it gives back, what it stores on sim_data and the arguments it fills in), and every call puts its own
arguments in: a helper many places call does not link its callers to each other. Following stops at a table (its readers take other columns of it, so they say nothing of this value), and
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

#: how many values ParCa makes one from the other are followed before the process handed the last: enough to
#: follow a measured number through the fit (into a function, out of it, into what is stored on sim_data)
DEPTH = 8
#: names a function's argument has when it is the model's data itself, never one value of it
WHOLE = {"self", "cls", "sim_data", "sd", "raw_data", "state"}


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

    def __init__(self, home, alias, taint, funcs=None):
        self.home, self.alias, self.taint, self.out = home, alias, taint, set()
        self.funcs = funcs or {}

    def value_of(self, c):
        if _under(c) is not None:
            return _strip(_under(c))
        if c and c[0] in self.alias:
            return _strip(self.alias[c[0]] + c[1:])
        if c[:1] == ["self"] and len(c) > 1 and self.home is not None:
            return f"{self.home}.{c[1]}" if self.home else _strip(c[1:])
        return None

    def given(self, f, call, got) -> set:
        """``got``, a function's summary of a value, with each argument (``@name``) put as this call hands it."""
        actual = dict([*zip(f["names"], call.args), *((k.arg, k.value) for k in call.keywords if k.arg)])
        out = {x for x in got if not x.startswith("@")}
        # f(**params) / f(*values): which argument each fills is not written, so they go to every one that matters
        spread = [k.value for k in call.keywords if k.arg is None] + [a.value for a in call.args if isinstance(a, ast.Starred)]
        if spread and any(x.startswith("@") for x in got):
            for e in spread:
                r = _Reads(self.home, self.alias, self.taint, self.funcs)
                r.visit(e)
                out |= r.out
        for x in got - out:
            if x[1:] in actual:
                r = _Reads(self.home, self.alias, self.taint, self.funcs)
                r.visit(actual[x[1:]])
                out |= r.out
        return out

    def visit_Attribute(self, n):
        v = self.value_of(_chain(n))
        if v:
            self.out.add(v)
        else:
            self.generic_visit(n)

    def visit_Name(self, n):
        self.out |= self.taint.get(n.id, set())
        a = self.alias.get(n.id)
        if a and not (len(a) == 1 or a[0] == "process" and len(a) == 2) and n.id not in self.taint:
            self.out.add(self.value_of([n.id]))          # an argument every call hands the same value: that value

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
        f = self.funcs.get(getattr(n.func, "id", None))
        if f is not None:                                    # one of ParCa's functions: what it gives back, from this call
            self.out |= self.given(f, n, set().union(*f["returns"]))
            return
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


def _target(t, home, alias, tables=()) -> "str | None":
    """The sim_data value an assignment writes: a field of its own object, or of a part of sim_data; for one column of
    a table a process reads by column (``rna_data["Km_endoRNase"] = ...``), that column (``transcription.rna_data[Km_endoRNase]``)."""
    col = None
    while isinstance(t, ast.Subscript):
        col = t.slice.value if isinstance(t.slice, ast.Constant) and isinstance(t.slice.value, str) else None
        t = t.value
    if not isinstance(t, ast.Attribute):
        return None
    v = _Reads(home, alias, {}).value_of(_chain(t))
    return f"{v}[{col}]" if v in tables and col else v


def _function(fn, home, where, edges, reads, bound, funcs=None, me=None, tables=()):
    """One function: ``edges`` {value: {value made from it}}, ``reads`` {value: [place it is read]}. ``funcs`` are
    ParCa's functions followed through their calls (``_functions``); ``me``, this function when it is one of them."""
    funcs = funcs or {}
    alias = dict(bound)
    for n in ast.walk(fn):
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
            c = _chain(n.value)
            below = _under(c)
            if below and (len(below) == 1 or below[0] == "process" and len(below) == 2):
                alias[n.targets[0].id] = below
            elif home == "" and c[:2] == ["self", "process"] and len(c) == 3:      # sim_data's own methods
                alias[n.targets[0].id] = c[1:]
    taint: dict = {a: {f"@{a}"} for a in (me or {}).get("args", ()) if a not in alias}
    when: list = []                              # the conditions the statement being read is under
    line = [None]                                # the statement being read

    def get(e):
        if e is None:
            return set()
        r = _Reads(home, alias, taint, funcs)
        r.visit(e)
        return r.out

    def edge(x, y, at=None):
        if x.startswith("@"):                    # one of this function's arguments: its callers say what it is
            if me is not None:
                me["writes"].setdefault(y, set()).add(x)
            return
        here = dict(where, code=f"{where['code'].rsplit(':', 1)[0]}:{line[0]}") if where.get("code") and line[0] else where
        edges.setdefault(x, {}).setdefault(y, dict(at or here, when=when[-1] if when else None))

    def given(f, call, got):
        return _Reads(home, alias, taint, funcs).given(f, call, got)

    def calls(st):
        """Each call in ``st`` of one of ParCa's functions: what it stores on sim_data from its arguments, from the
        arguments this call hands it, and the arguments it fills in, filled with what goes into them."""
        for c in ast.walk(st):
            f = funcs.get(getattr(c, "func", None) and getattr(c.func, "id", None)) if isinstance(c, ast.Call) else None
            if f is None:
                continue
            at = dict(where, code=f"{where['code'].rsplit(':', 1)[0]}:{c.lineno}", through=f["fn"].name)
            for y, got in f["writes"].items():
                for x in given(f, c, got):
                    edge(x, y, at)
            actual = dict([*zip(f["names"], c.args), *((k.arg, k.value) for k in c.keywords if k.arg)])
            for a, got in f["mutates"].items():
                if isinstance(actual.get(a), ast.Name):
                    taint.setdefault(actual[a].id, set()).update(given(f, c, got))

    def put(t, r):
        v = _target(t, home, alias, tables)
        if v:
            for x in r - {v}:
                edge(x, v)
        elif isinstance(t, ast.Name):
            taint[t.id] = set(r)
        elif isinstance(t, (ast.Tuple, ast.List)):
            for e in t.elts:
                put(e, r)
        elif isinstance(t, (ast.Subscript, ast.Attribute, ast.Starred)):
            while isinstance(t, (ast.Subscript, ast.Attribute, ast.Starred)):
                t = t.value
            # a step's working dict holds many unrelated values: what goes in does not come out with every read of it
            if isinstance(t, ast.Name) and (home is not None or where.get("step") is None):
                taint.setdefault(t.id, set()).update(r)

    def run(body):
        for st in body:
            line[0] = st.lineno
            if not isinstance(st, (ast.If, ast.For, ast.AsyncFor, ast.While, ast.With, ast.AsyncWith, ast.Try)):
                calls(st)
            elif isinstance(st, ast.If):
                calls(st.test)
            elif isinstance(st, (ast.For, ast.AsyncFor)):
                calls(st.iter)
            f = funcs.get(getattr(st.value.func, "id", None)) if isinstance(st, ast.Assign) and isinstance(st.value, ast.Call) else None
            if f is not None and f["places"] and len(st.targets) == 1 and isinstance(st.targets[0], (ast.Tuple, ast.List)) \
                    and len(st.targets[0].elts) == f["places"]:
                for i, t in enumerate(st.targets[0].elts):              # (a, b) = f(...): each its own place
                    put(t, given(f, st.value, f["returns"][i]))
            elif isinstance(st, ast.Assign):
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
                r = set().union(set(), *(get(a) for a in st.value.args), *(get(k.value) for k in st.value.keywords))
                held = st.value.func.value
                if isinstance(held, ast.Name):       # xs.append(v), d.update(...): what it holds grows, it is not replaced
                    taint.setdefault(held.id, set()).update(r)
                else:
                    put(held, r)
            elif isinstance(st, ast.Return) and st.value is not None and me is not None:
                parts = st.value.elts if me["places"] and isinstance(st.value, ast.Tuple) else [st.value]
                for got, part in zip(me["returns"], parts):
                    got |= get(part)
            elif isinstance(st, ast.Return) and st.value is not None and home is not None and not fn.name.startswith("__"):
                own = f"{home}.{fn.name}" if home else fn.name         # what a method gives back: the method is that value
                for x in get(st.value) - {own}:
                    edge(x, own)
    run(fn.body)
    if me is not None:
        for a in me["args"]:
            if taint.get(a, set()) - {f"@{a}"}:
                me["mutates"].setdefault(a, set()).update(taint[a] - {f"@{a}"})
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


def _functions(trees: dict, bound: dict) -> dict:
    """``{name: summary}``: ParCa's functions written at the top of a file, each name once in all of ParCa (a name two
    files use is left out, never guessed). A summary says, for each place of what it gives back (one, or each place of
    the tuple every return of it gives), the values it is made from (``returns``); the values it stores on sim_data
    (``writes``) and the arguments it fills in (``mutates``), with what from; an argument as ``@name``. Only arguments
    that carry a value are followed (``args``): the model's data itself (WHOLE, or always handed the same part of
    sim_data) is not one. Filled in by ``code_graph``."""
    seen: dict = {}
    for path, t in trees.items():
        for fn in t.body:
            if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                seen.setdefault(fn.name, []).append((Path(path).stem, fn))
    out = {}
    for name, got in seen.items():
        if len(got) != 1:
            continue
        stem, fn = got[0]
        sizes = {len(r.value.elts) if isinstance(r.value, ast.Tuple) else 0
                 for r in ast.walk(fn) if isinstance(r, ast.Return) and r.value is not None}
        places = next(iter(sizes)) if len(sizes) == 1 else 0
        names = [a.arg for a in fn.args.args]
        args = [a for a in [*names, *(a.arg for a in fn.args.kwonlyargs)] if a not in WHOLE and a not in bound.get(name, {})]
        out[name] = {"names": names, "args": args, "places": places, "returns": [set() for _ in range(places or 1)],
                     "writes": {}, "mutates": {}, "fn": fn, "stem": stem,
                     "step": int(stem.split("_")[1]) if stem.startswith("step_") and stem.split("_")[1].isdigit() else None}
    return out


def _visible(tree, stem: str, funcs: dict) -> dict:
    """The functions of ``funcs`` a file calls by name: its own, and those it imports from the file that has them."""
    names = {n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    out = {k: f for k, f in funcs.items() if k in names and f["stem"] == stem}
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and n.module:
            for a in n.names:
                f = funcs.get(a.name)
                if f is not None and n.module.rsplit(".", 1)[-1] == f["stem"]:
                    out[a.asname or a.name] = f
    return out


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
    funcs = _functions(trees, bound)
    sees = {path: _visible(t, Path(path).stem, funcs) for path, t in trees.items()}
    seen = {Path(path).stem: v for path, v in sees.items()}
    columns = data_routes.config_columns()
    tables = {f"{part}.{f}" for part, procs in columns.items() for fs in procs.values() for f, cs in fs.items() if cs != ["*"]}
    by_column: dict = {}                         # {table: {process: [column, ...]}}: who reads which column of each
    for part, procs in columns.items():
        for proc, fs in procs.items():
            for f, cs in fs.items():
                by_column.setdefault(f"{part}.{f}", {})[proc] = cs
    for _ in range(8):                           # summaries use each other's: read them all until none grows
        size = lambda: sum(len(x) for f in funcs.values() for x in [*f["returns"], *f["writes"].values(), *f["mutates"].values()])  # noqa: E731
        before = size()
        for f in funcs.values():
            _function(f["fn"], None, {"code": "", "fn": f["fn"].name, "step": f["step"]}, {}, {}, bound.get(f["fn"].name, {}),
                      seen[f["stem"]], f, tables)
        if size() == before:
            break
    for s in scans:
        rel = data_routes._rel(s.path)
        step = s.path.stem.split("_")[1] if s.path.stem.startswith("step_") else None
        for top in trees[s.path].body:
            cls = top.name if isinstance(top, ast.ClassDef) else None
            part = None if cls not in home else _strip(home[cls].split(".")) if home[cls] else ""
            for fn in (top.body if cls else [top]):
                if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    _function(fn, part, {"code": f"{rel}:{fn.lineno}", "fn": f"{cls}.{fn.name}" if cls else fn.name,
                                         "step": int(step) if step and step.isdigit() else None}, edges, reads, bound.get(fn.name, {}),
                              sees[s.path], None if cls else sees[s.path].get(fn.name), tables)
    when: dict = {}
    return {"edges": edges, "reads": reads, "configs": _configs(Path(str(SIM_DATA_PY)), when), "when": when, "tables": tables,
            "columns": by_column,
            "hosts": _hosts(trees.values(), home), "processes": _process_names(Path(str(SIM_DATA_PY)))}


def named_in(name: str, root: Path) -> list:
    """The model's own code files that name ``name`` at all, as a whole word: a check on the tracing by plain text,
    so "nothing reads it" is said only of a parameter no code even names."""
    word = re.compile(rf"(?<!\w){re.escape(name)}(?!\w)")
    return sorted(str(p.relative_to(root)) for p in root.rglob("*.py")
                  if "tests" not in p.parts and word.search(p.read_text(encoding="utf-8", errors="ignore")))


def flow(graph: dict, starts: list) -> dict:
    """Where the values ``starts`` (the names one parameter has) go: ``processes`` [{process, settings, via}], each by
    the fewest values between (``via``: those ParCa makes on the way; ``hops``: where in ParCa's code each is made), and ``read_by``, the places in ParCa that read
    the parameter itself. Both empty: no code was found that reads it."""
    best: dict = {}
    seen = set(starts)
    level = [(x, [], [], []) for x in starts]
    while level:
        nxt = []
        for x, via, conds, hops in level:
            table, _, col = x[:-1].partition("[") if x.endswith("]") else (x, "", "")
            handed = graph["configs"].get(x) or {}
            if table in graph["tables"] and col and not handed:   # one column of a table: the processes that read it
                handed = {proc: keys for proc, keys in (graph["configs"].get(table) or {}).items()
                          if col in graph.get("columns", {}).get(table, {}).get(proc, [])}
            for proc, keys in handed.items():
                if x in graph["tables"]:
                    continue
                if proc not in best:
                    best[proc] = {"process": proc, "settings": list(keys), "via": via, "hops": hops, "when": conds,
                                  "setting_when": {k: graph["when"][(x, proc, k)] for k in keys if (x, proc, k) in graph["when"]}}
                elif best[proc]["via"] == via:
                    best[proc]["settings"] += [k for k in keys if k not in best[proc]["settings"]]
                    best[proc]["setting_when"].update({k: graph["when"][(x, proc, k)] for k in keys if (x, proc, k) in graph["when"]})
            if x in graph["tables"] or len(via) >= DEPTH:
                continue
            for y, w in sorted((graph["edges"].get(x) or {}).items()):
                if y not in seen:
                    seen.add(y)
                    nxt.append((y, via + [y], conds + ([w["when"]] if w.get("when") else []),
                                hops + [{k: w.get(k) for k in ("code", "fn", "step", "through")}]))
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
