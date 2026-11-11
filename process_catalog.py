"""Process catalog: what each process / step in the cell is, from the code.

For every process node of the baseline cell this records its composite path,
class, source location, the stores it reads and writes (its wiring), and its
``ProcessContract`` -- summary, governing equations (LaTeX), symbols, port
descriptions, assumptions and references -- so the browser can describe a
process from the same source that runs it.

Partitioned processes appear in the composite as generic ``Requester`` /
``Evolver`` wrappers; the real process (whose class carries the contract) lives
in the cell's ``process`` store, and is resolved from there.

Built once per (sim_data, code) from a composite constructed with the null
emitter (so building it writes nothing), and saved as JSON.
"""
from __future__ import annotations

import inspect
import json
import os
import re
import tempfile
from pathlib import Path

from v2ecoli.browser.name_index import file_sha256

CATALOG_VERSION = 4
GITHUB_BLOB = "https://github.com/vivarium-collective/v2ecoli/blob/main/{path}#L{line}"
_REPO_ROOT = Path(__file__).resolve().parents[2]


def _kind(name: str) -> str:
    if name.startswith("unique_update"):
        return "unique update"
    if name.endswith("_requester"):
        return "requester"
    if name.startswith("allocator"):
        return "allocator"
    if name.endswith("_evolver"):
        return "evolver"
    if "listener" in name or "deriver" in name:
        return "listener"
    if name in ("emitter", "global_clock", "division", "mark_d_period", "media_update",
                "exchange_data", "post-division-mass-listener"):
        return "infrastructure"
    return "process"


def _jsonable(x):
    if x is None or isinstance(x, (str, int, float, bool)):
        return x
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set)):
        return [_jsonable(v) for v in x]
    return str(x)


def _contract(cls) -> dict | None:
    c = getattr(cls, "contract", None)
    if c is None:
        return None
    fields = ("summary", "description", "math", "symbols", "inputs", "outputs",
              "assumptions", "references")
    return {f: _jsonable(getattr(c, f, None)) for f in fields}


def _source(cls) -> dict:
    try:
        f = Path(inspect.getsourcefile(cls)).resolve()
        line = inspect.getsourcelines(cls)[1]
    except (TypeError, OSError):
        return {"file": None, "line": None, "url": None}
    try:
        rel = f.relative_to(_REPO_ROOT).as_posix()
        url = GITHUB_BLOB.format(path=rel, line=line)
    except ValueError:                       # installed outside the repo
        rel, url = f.as_posix(), None
    return {"file": rel, "line": line, "url": url}


def _wiring(ports: dict | None) -> dict:
    out = {}
    for port, target in (ports or {}).items():
        if str(port).startswith("_layer"):
            continue
        if isinstance(target, (list, tuple)):
            out[str(port)] = "/".join(str(t) for t in target)
        elif isinstance(target, dict):         # nested wiring
            out[str(port)] = "{" + ", ".join(sorted(map(str, target))) + "}"
        else:
            out[str(port)] = str(target)
    return out


def _scalar(v):
    """A short, JSON-safe rendering of a scalar setting, or None for data."""
    if isinstance(v, bool) or v is None:
        return v
    if isinstance(v, (int, float)):
        return v
    if isinstance(v, str):
        return v if len(v) <= 80 else None
    if hasattr(v, "magnitude") and getattr(getattr(v, "magnitude", None), "shape", ()) == ():
        try:
            return f"{float(v.magnitude):g} {v.units:~}".strip()          # pint scalar
        except Exception:
            return None
    if hasattr(v, "asNumber") and not hasattr(v.asNumber(), "__len__"):
        return str(v)                                                       # unum scalar
    return None


def _settings(params, inst, inner, process_store, name) -> dict:
    """The scalar options a process was built with (numbers, switches, short
    strings); arrays, tables and functions are left out."""
    src = params
    if inner is not None:                    # partitioned: the real process holds the config
        base = name.rsplit("_", 1)[0]
        p = process_store.get(base)
        p = p[0] if isinstance(p, (list, tuple)) and p else p
        src = getattr(p, "parameters", None) or src
    out = {}
    for k, v in (src or {}).items():
        if str(k).startswith("_") or k in ("seed", "time_step", "timestep", "emit_unique", "name"):
            continue
        sv = _scalar(v)
        if sv is not None:
            out[str(k)] = sv
    return dict(sorted(out.items()))


def _listener_fields(listeners: dict) -> list:
    """Every field the model's ``listeners`` store declares: [{listener, column,
    array}] -- the full set a run can record, whatever it kept."""
    out = []

    def walk(d, path):
        for k, v in d.items():
            if isinstance(v, dict) and v and not any(str(x).startswith("_") for x in v):
                walk(v, path + (str(k),))
            else:
                full = path + (str(k),)
                size = getattr(v, "size", None)
                if size is None and isinstance(v, (list, tuple)):
                    size = len(v)
                out.append({"listener": full[0], "column": "listeners__" + "__".join(full),
                            "array": bool(size is not None and size != 1 and not isinstance(v, (str, bytes)))})
    walk(listeners or {}, ())
    return out


def _listener_schema(inst) -> dict:
    """The ``listeners`` part of a step's declared output schema ({} when it declares none)."""
    try:
        sch = inst.outputs() if callable(getattr(inst, "outputs", None)) else None
    except Exception:                    # noqa: BLE001 -- a schema we cannot read names nothing
        sch = None
    lst = (sch or {}).get("listeners") if isinstance(sch, dict) else None
    return lst if isinstance(lst, dict) else {}


def _writes_listeners(inst, outputs: dict) -> list:
    """The listeners a step writes: from its declared output schema (most wire
    the whole ``listeners`` store), else from a wiring into ``listeners/<name>``."""
    names = {str(k) for k in _listener_schema(inst) if not str(k).startswith("_")}
    for target in (outputs or {}).values():
        if isinstance(target, (list, tuple)) and len(target) > 1 and str(target[0]) == "listeners":
            names.add(str(target[1]))
    return sorted(names)


def _writes_fields(inst) -> dict:
    """The fields of each listener a step declares it writes: {listener: [column, ...]}, as
    ``listeners__<listener>__<field>`` (nested fields joined by ``__``)."""
    out: dict = {}

    def walk(node, name, path):
        for k, v in node.items():
            if str(k).startswith("_"):
                continue
            if isinstance(v, dict) and v and not any(str(x).startswith("_") for x in v):
                walk(v, name, path + (str(k),))
            else:
                out.setdefault(name, []).append("listeners__" + "__".join((name,) + path + (str(k),)))
    for name, node in _listener_schema(inst).items():
        if not str(name).startswith("_") and isinstance(node, dict):
            walk(node, str(name), ())
    return out


def _model_code_hash() -> str:
    """The model's process and step code, hashed: what a step declares it writes comes from it,
    so a schema change there must rebuild the catalog (it used to be keyed on simData and this
    file only, and kept listing the asking half of partitioned processes as writing nothing)."""
    import hashlib
    h = hashlib.sha256()
    for d in ("processes", "steps"):
        for f in sorted((_REPO_ROOT / "v2ecoli" / d).rglob("*.py")):
            h.update(str(f.relative_to(_REPO_ROOT)).encode())
            h.update(f.read_bytes())
    return h.hexdigest()


def build_catalog(cache_dir) -> dict:
    from v2ecoli import build_composite
    from v2ecoli.browser.ledger import _find_cell, _walk_instances

    comp = build_composite("ecoli_baseline", cache_dir=str(cache_dir), seed=0, emitter="null")
    aid, cell = _find_cell(comp.state)
    process_store = cell.get("process") or {}
    procs = {}
    flags = {"ppgpp_regulation": None, "trna_attenuation_initiation": None,
             "attenuation_enabled": bool((cell.get("attenuation_config") or {}).get("enabled", False)),
             "dnaa_autoreg_wired": False}
    for path, inst, node in _walk_instances(cell, ("agents", aid)):
        name = path[-1]
        params = getattr(inst, "parameters", None) or {}
        if name == "ecoli-transcript-initiation":
            flags["ppgpp_regulation"] = bool(params.get("ppgpp_regulation", False))
        if name == "ecoli-metabolism":
            flags["kinetic_objective_weight"] = params.get("kinetic_objective_weight")
            model = getattr(inst, "model", None)
            flags["kinetic_reactions"] = [str(x) for x in getattr(model, "kinetics_constrained_reactions", [])]
            # the orders metabolism's per-molecule lists are written in: delta_metabolites,
            # metabolite_counts_* and shadow_prices by metaboliteNamesFromNutrients;
            # target_concentrations and homeostatic_objective_values by the FBA's homeostatic targets
            flags["metabolism_molecules"] = [str(x) for x in getattr(model, "metaboliteNamesFromNutrients", [])]
            flags["homeostatic_molecules"] = [str(x) for x in getattr(inst, "homeostaticTargetMolecules", [])]
        if name == "ppgpp-initiation":
            flags["trna_attenuation_initiation"] = bool(params.get("trna_attenuation", False))
        if type(inst).__name__ == "DnaaBoxBinding":
            flags["dnaa_autoreg_wired"] = True
        kind = _kind(name)
        cls = type(inst)
        inner = None
        if kind in ("requester", "evolver"):
            base = name.rsplit("_", 1)[0]
            p = process_store.get(base)
            p = p[0] if isinstance(p, (list, tuple)) and p else p
            if p is not None:
                inner = type(p)
        described = inner or cls
        label = name.replace("ecoli-", "").replace("_evolver", "").replace("-", " ").replace("_", " ")
        procs["/".join(path)] = {
            "path": "/".join(path),
            "name": name,
            "label": label,
            "kind": kind,
            "class": f"{cls.__module__}.{cls.__qualname__}",
            "process_class": f"{described.__module__}.{described.__qualname__}",
            "partitioned_as": kind if inner else None,
            "base": name.rsplit("_", 1)[0] if inner else None,
            "source": _source(described),
            "contract": _contract(described),
            "doc": (inspect.getdoc(described) or "").strip()[:1500] or None,
            "inputs": _wiring(node.get("inputs")),
            "outputs": _wiring(node.get("outputs")),
            "writes_listeners": _writes_listeners(inst, node.get("outputs")),
            "writes_fields": _writes_fields(inst),
            "settings": _settings(params, inst, inner, process_store, name),
        }
    return {"version": CATALOG_VERSION, "agent_id": aid, "processes": procs, "flags": flags,
            "listener_fields": _listener_fields(cell.get("listeners") or {})}


def load_or_build(cache_dir, index_dir="out/browser") -> dict:
    cache_dir = Path(cache_dir)
    key = (file_sha256(cache_dir / "simData.cPickle")[:16] + "_" +
           file_sha256(Path(__file__))[:8] + "_" + _model_code_hash()[:8])
    path = Path(index_dir) / f"process_catalog_{key}_v{CATALOG_VERSION}.json"
    if path.exists():
        return json.loads(path.read_text())
    cat = build_catalog(cache_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    with os.fdopen(fd, "w") as fh:
        json.dump(cat, fh)
    json.loads(Path(tmp).read_text())
    os.chmod(tmp, 0o644)
    os.replace(tmp, path)
    return cat


def search(catalog: dict, q: str, limit: int = 4) -> list[dict]:
    """Processes whose label, name or class matches every word of the query."""
    words = [w for w in q.lower().split() if w]
    if not words:
        return []
    hits = []
    for p in catalog["processes"].values():
        if p["kind"] in ("unique update", "infrastructure"):
            continue
        # match at word starts only ('lexa' must not hit compLEXAtion); CamelCase class
        # names split into words (PolypeptideElongation -> polypeptide elongation)
        cls = re.sub(r"(?<=[a-z])(?=[A-Z])", " ", p["process_class"].rsplit(".", 1)[-1])
        tokens = re.split(r"[^a-z0-9]+", " ".join([p["label"], p["name"], cls]).lower())
        if all(any(t.startswith(w) for t in tokens) for w in words):
            exact = p["label"].lower().startswith(q.lower().strip())
            hits.append((0 if exact else 1, len(p["label"]), p))
    hits.sort(key=lambda h: h[:2])
    return [h[2] for h in hits[:limit]]
