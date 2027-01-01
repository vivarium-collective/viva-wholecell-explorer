"""The unit of each recorded column, as the model itself states it: what the families' ``units`` views share.

A view is {"units": {column: {"unit", "from"}}, "exceptions": {column: {"unit", "why"}}, "spare": [column],
"unread": {class: why}}: ``from`` is the class and file that state the unit. ``exceptions`` are the family's own
short list (``EXCEPTIONS``), for columns whose model states no unit, or a wrong one, for now: each holds only while
the model still says what it said when the exception was written, and is ``spare`` from then on, to be removed.
"""
from __future__ import annotations

import importlib
import inspect
import pkgutil
import re
from pathlib import Path
from unittest.mock import MagicMock

#: how a unit is written on the page, where the model's code writes it otherwise
_WRITTEN = [(re.compile(r"\bu(?=(?:M|m|mol|g|L)\b)"), "µ"), (re.compile(r"\bamino_acid\b"), "aa"), (re.compile(r"\s*\*\s*"), "·")]
#: a unit, and nothing a stand-in value could have left in a type
_UNIT = re.compile(r"[A-Za-zµ%°0-9][A-Za-zµ%°0-9_/*·^. -]*")


def written(unit) -> str:
    unit = str(unit).strip()
    for pattern, to in _WRITTEN:
        unit = pattern.sub(to, unit)
    return unit


def column(path) -> str:
    return "listeners__" + "__".join(str(x) for x in path)


def type_unit(declared) -> "str | None":
    """The unit in a declared type (``float[mM]``, ``overwrite[array[float[mM]]]``, ``quantity[float,fg]``), or None."""
    m = (re.search(r"\bquantity\[(?:[^\[\],]+(?:\[[^\[\]]*\])?,)?([^\[\],]+)\]", str(declared))
         or re.search(r"\b(?:float|integer)\[([^\[\],]+)\]", str(declared)))
    return m.group(1).strip() if m and _UNIT.fullmatch(m.group(1).strip()) and "Mock" not in m.group(1) else None


def classes(package: str, parts, skip=()) -> list:
    """Every class defined in the package's ``parts`` (subpackages), by module; a module that cannot be imported
    declares nothing."""
    out = []
    for part in parts:
        try:
            top = importlib.import_module(f"{package}.{part}")
        except ImportError:
            continue
        for m in pkgutil.walk_packages(top.__path__, top.__name__ + "."):
            if any(s in m.name for s in skip):
                continue
            try:
                mod = importlib.import_module(m.name)
            except Exception:                    # noqa: BLE001 -- an optional dependency is missing, say
                continue
            out += [c for c in vars(mod).values() if inspect.isclass(c) and c.__module__ == m.name
                and not inspect.isabstract(c)]
    return out


def bare(cls):
    """An instance that was never set up, for reading a declaration that does not depend on the set-up; and one
    whose missing attributes are stand-ins, for a declaration that mentions sizes."""
    yield object.__new__(cls)
    kind = type(cls.__name__, (cls,), {"__getattr__": lambda self, k: MagicMock()})
    yield object.__new__(kind)


def origin(cls, repo_root) -> str:
    try:
        f = Path(inspect.getsourcefile(cls)).resolve()
        f = f.relative_to(Path(repo_root).resolve()) if repo_root else f.name
    except (TypeError, OSError, ValueError):
        return cls.__name__
    return f"{cls.__name__}, {f}"


def view(stated, unread: dict, exceptions: dict) -> dict:
    """``stated``: (column, unit or None, from) for everything the model's code declares. Two classes that state
    different units for a column settle nothing: it has none, and ``unread`` says so."""
    found: dict = {}
    for col, unit, where in stated:
        if unit:
            found.setdefault(col, {}).setdefault(written(unit), where)
    units = {c: {"unit": next(iter(u)), "from": next(iter(u.values()))} for c, u in found.items() if len(u) == 1}
    unread = dict(unread, **{c: "stated differently: " + "; ".join(f"{k} ({w})" for k, w in sorted(u.items()))
                             for c, u in found.items() if len(u) > 1})
    used, spare = {}, []
    for c, x in exceptions.items():
        if (units.get(c) or {}).get("unit") == x["stated"] and c not in unread:
            used[c] = {"unit": x["unit"], "why": x["why"]}
        else:
            spare.append(c)
    return {"units": dict(sorted(units.items())), "exceptions": used, "spare": sorted(spare),
            "unread": dict(sorted(unread.items()))}
