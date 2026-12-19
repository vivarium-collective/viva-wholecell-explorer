"""A process' face, in process-bigraph's words: its **inputs** and **outputs** (named **ports**, each **wired** to a
**store**), its **config** (fixed when the model is built), and whether it is a **Process** (advances over a time
interval) or a **Step** (no interval of its own: it runs when its inputs change).

What a port is for comes from the process' own contract. A composite may wire every port both ways, so the wires alone
do not say what is read and what is written: a port the contract does not describe on a side is listed apart, as wired.
"""
from __future__ import annotations

import ast
import re
from functools import lru_cache
from pathlib import Path

#: the frameworks whose Step and Process a model's classes derive from
_FRAMEWORKS = ("process_bigraph", "vivarium")


def _overlap(a: str, b: str) -> bool:
    return a == b or a.startswith(b + "/") or b.startswith(a + "/")


def described(p: dict) -> bool:
    c = p.get("contract") or {}
    return bool(c.get("inputs") or c.get("outputs"))


def ports(p: dict) -> dict:
    """``{"inputs": [...], "outputs": [...], "wired": {"inputs": [...], "outputs": [...]}}``: each port with the store it
    is wired to and, where the contract describes it on that side, what for. ``store`` None: described but not wired here
    (the other half of a partitioned process has the wire)."""
    c = p.get("contract") or {}
    out = {"wired": {}}
    for side in ("inputs", "outputs"):
        says, wires = c.get(side) or {}, p.get(side) or {}
        out[side] = [{"port": k, "store": wires.get(k), "for": v} for k, v in says.items()]
        out["wired"][side] = [{"port": k, "store": v} for k, v in wires.items() if k not in says]
    return out


def users(procs: dict, path: str, store: str) -> dict:
    """Who else uses ``store`` (or a part of it, or what holds it), by what their contracts describe: ``writes`` and
    ``reads``; ``wired``, those wired to it that describe neither. Listeners, which read nearly everything, are left out."""
    out: dict = {"writes": [], "reads": [], "wired": []}
    for q, p in procs.items():
        if q == path or p["kind"] in ("listener", "unique update"):
            continue
        hit = {side: [k for k, v in (p.get(side) or {}).items() if _overlap(store, v)] for side in ("inputs", "outputs")}
        if not (hit["inputs"] or hit["outputs"]):
            continue
        c, who = p.get("contract") or {}, {"path": q, "label": p["label"]}
        w = any(k in (c.get("outputs") or {}) for k in hit["outputs"])
        r = any(k in (c.get("inputs") or {}) for k in hit["inputs"])
        if w:
            out["writes"].append(who)
        if r:
            out["reads"].append(who)
        if not (w or r):
            out["wired"].append(who)
    return out


@lru_cache(maxsize=512)
def _tree(path: str, mtime: float) -> ast.Module:
    return ast.parse(Path(path).read_text(encoding="utf-8"))


def _module(name: str, repo: Path) -> "Path | None":
    roots = [repo, *sorted((repo / ".venv" / "lib").glob("python*/site-packages"))]
    for r in roots:
        for f in (r.joinpath(*name.split(".")).with_suffix(".py"), r.joinpath(*name.split("."), "__init__.py")):
            if f.is_file():
                return f
    return None


def step_or_process(cls: "str | None", repo, _seen=frozenset()) -> "str | None":
    """"Step" or "Process": which of the framework's two classes ``cls`` (dotted) derives from, followed through its
    parents in the source, nothing imported. None when the source does not lead to either."""
    module, _, name = (cls or "").rpartition(".")
    if not module or cls in _seen:
        return None
    if name in ("Step", "Process") and module.split(".")[0] in _FRAMEWORKS:
        return name
    f = _module(module, Path(repo))
    if f is None:
        return None
    try:
        tree = _tree(str(f), f.stat().st_mtime)
    except (OSError, SyntaxError, UnicodeDecodeError):
        return None
    names = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom):
            base = n.module or ""
            if n.level:                                    # from .partition import Evolver
                up = module.split(".") if f.name == "__init__.py" else module.split(".")[:-1]
                base = ".".join([*up[:len(up) - n.level + 1], *([n.module] if n.module else [])])
            names.update({a.asname or a.name: f"{base}.{a.name}" for a in n.names})
        elif isinstance(n, ast.Import):
            names.update({a.asname or a.name.split(".")[0]: a.name if a.asname else a.name.split(".")[0] for a in n.names})
    here = next((n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == name), None)
    if here is None:                                       # handed on from another module
        return step_or_process(names[name], repo, _seen | {cls}) if name in names else None
    local = {n.name for n in tree.body if isinstance(n, ast.ClassDef)}
    for b in here.bases:
        dotted = ast.unparse(b)
        head, _, rest = dotted.partition(".")
        target = f"{module}.{dotted}" if head in local else f"{names[head]}{'.' + rest if rest else ''}" if head in names else None
        got = step_or_process(target, repo, _seen | {cls}) if target else None
        if got:
            return got
    return None


def type_of(p: dict, repo) -> dict:
    """What ``p`` runs as, and, for a process split into a request half and an evolve half, what it was written as."""
    runs = step_or_process(p.get("class"), repo)
    return {"type": runs, "written_as": step_or_process(p.get("process_class"), repo) if p.get("partitioned_as") else None}


def same_process(a: str, b: str) -> bool:
    """Whether two units are the halves of one process (or the same one)."""
    half = lambda x: re.sub(r"_(requester|evolver)$", "", x)  # noqa: E731
    return half(a) == half(b)


def config(settings: dict, feeds: list) -> list:
    """The config, a row a setting: its single value (None with ``table`` for one the process was handed as a table or a
    function) and the parameters it comes from, those traced to one first. ``feeds``: [{setting names, name, hash, via, when}] (param_flow)."""
    rows = {k: {"setting": k, "value": v, "table": False, "from": []} for k, v in settings.items()}
    for f in feeds:
        for k in f["settings"]:
            r = rows.setdefault(k, {"setting": k, "value": None, "table": True, "from": []})
            src = {"name": f["name"], "hash": f["hash"], "list": f.get("list", False), "via": f["via"],
                   "when": [*f["when"], *([f["setting_when"][k]] if k in f["setting_when"] else [])]}
            if src not in r["from"]:
                r["from"].append(src)
    return sorted(rows.values(), key=lambda r: (not r["from"], r["table"], r["setting"].lower()))
