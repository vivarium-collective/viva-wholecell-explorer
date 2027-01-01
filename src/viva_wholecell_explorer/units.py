"""The unit of each recorded column, read from the model's own code (its family's ``units`` view, built by that
code in a few seconds, then kept until the code changes). A column whose model states no unit has none here either:
the pages say so, and nothing is guessed from its name.
"""
from __future__ import annotations

import copy
import threading
from pathlib import Path

_LOCK = threading.Lock()
_READ: dict = {}                    # view file -> the view; {} where it could not be read (said once, in the log)
NONE: dict = {"units": {}, "exceptions": {}}


def view(repo) -> dict:
    """The ``units`` view of a model checkout; blocks the first time after its code changed."""
    from viva_wholecell_explorer import builders, checkout
    if repo is None or checkout.family_of(repo) is None:
        return NONE
    at = builders.index_dir()
    key = str(builders.view_path("units", None, repo, at))
    with _LOCK:
        if key not in _READ:
            try:
                _READ[key] = builders.build_now("units", None, repo, at)
            except builders.BuildFailed as e:
                print(f"  units of {Path(repo).name}: {e}", flush=True)
                _READ[key] = NONE
        return _READ[key]


def default_repo():
    from viva_wholecell_explorer import checkout
    try:
        return checkout.default()
    except checkout.NoCheckout:
        return None


def repo_of(model):
    """The checkout whose code reads a model (the server's ``Model``); the Explorer's own for None or a stand-in."""
    try:
        return model.code()["checkout"] if hasattr(model, "code") else default_repo()
    except Exception:                            # noqa: BLE001 -- a model whose checkout is gone
        return default_repo()


def spec_for(h) -> "dict | None":
    """``whole_cell`` of the model a request (the server's handler) is about."""
    return whole_cell(h._family(), repo_of(getattr(h, "model", None)))


def of(repo) -> dict:
    """{column: unit} for a model checkout ({} for None, or where its code cannot be read)."""
    v = view(repo)
    return {c: x["unit"] for c, x in {**v["units"], **v["exceptions"]}.items()}


def sources(repo) -> dict:
    """{column: where its unit was found}: the class and file that state it, or why the Explorer gives it."""
    v = view(repo)
    return {**{c: x["from"] for c, x in v["units"].items()}, **{c: x["why"] for c, x in v["exceptions"].items()}}


def whole_cell(family, repo=None) -> "dict | None":
    """What the whole-cell page draws for a model (``viva_wholecell_explorer_builders.whole_cell``), each quantity
    with its column's unit as the model in ``repo`` states it (default: the Explorer's own model checkout)."""
    from viva_wholecell_explorer import checkout
    from viva_wholecell_explorer_builders import whole_cell as spec_of
    spec = spec_of(family)
    if spec is None:
        return None
    repo = repo or default_repo()
    return fill(spec, of(repo) if repo is not None and checkout.family_of(repo) == family else {})


def fill(spec: dict, units: dict) -> dict:
    """``spec`` with ``units`` ({column: unit}) put in: a panel has the unit all its quantities share; where they
    differ it has none, and each label says its own."""
    spec = dict(spec, column_units=units, panels=copy.deepcopy(spec["panels"]), extra=copy.deepcopy(spec.get("extra") or []))
    for p in spec["panels"]:
        for x in p["series"]:
            x["unit"] = units.get(x.get("column") or "", "")
        each = {x["unit"] for x in p["series"]}
        p["unit"] = each.pop() if len(each) == 1 else ""
        if each:
            for x in p["series"]:
                x["label"] += f" ({x['unit']})" if x["unit"] else ""
    for x in spec["extra"]:
        x["unit"] = units.get(x.get("column") or "", "")
    for part in ("metabolism_map", "metabolic_network"):
        if (spec.get(part) or {}).get("flux_column"):
            spec[part] = dict(spec[part], flux_unit=units.get(spec[part]["flux_column"], ""))
    return spec
