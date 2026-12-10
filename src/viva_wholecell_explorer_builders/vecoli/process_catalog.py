"""The process catalog of a vEcoli model, built by vEcoli's own code: the same view as v2ecoli's
(viva_wholecell_explorer_builders.v2ecoli.process_catalog), read from vEcoli's cell.

vEcoli builds its cell with vivarium-core (``EcoliSim.build_ecoli``, the composite and its initial
state; nothing is run). Its processes and steps sit at ``agents/<id>/<name>``, wired by the
composite's ``topology``; a vivarium-core port is not marked as an input or an output, so each
process's wiring is given under both. A partitioned process is a ``Requester`` / ``Evolver``
holding the real process (``.process``). The fields each listener records are declared in its
``ports_schema()`` under the ports wired into ``listeners``.
"""
from __future__ import annotations

import inspect
from pathlib import Path

from viva_wholecell_explorer_builders.v2ecoli.process_catalog import (
    SCHEMA, _contract, _kind, _scalar, _wiring)

GITHUB_BLOB = "https://github.com/CovertLab/vEcoli/blob/{ref}/{path}#L{line}"


def _flat(d, path=()):
    for k, v in (d or {}).items():
        if isinstance(v, dict):
            yield from _flat(v, path + (k,))
        else:
            yield path + (k,), v


def _source(cls, repo_root=None, ref="master") -> dict:
    try:
        f = Path(inspect.getsourcefile(cls)).resolve()
        line = inspect.getsourcelines(cls)[1]
    except (TypeError, OSError):
        return {"file": None, "line": None, "url": None}
    try:
        rel = f.relative_to(Path(repo_root).resolve()).as_posix() if repo_root else f.as_posix()
        url = GITHUB_BLOB.format(ref=ref, path=rel, line=line) if (ref and repo_root) else None
    except ValueError:                       # installed outside the repo
        rel, url = f.as_posix(), None
    return {"file": rel, "line": line, "url": url}


def _is_leaf(node) -> bool:
    """A vivarium-core schema leaf: a dict of ``_default`` / ``_updater`` / ``_emit`` ... keys."""
    return isinstance(node, dict) and any(str(k).startswith("_") for k in node)


def _schema_fields(schema: dict, prefix: tuple):
    """(column path, is array) for every field under ``schema`` (a port's declared state)."""
    for k, v in (schema or {}).items():
        if str(k).startswith("_"):
            continue
        if _is_leaf(v):
            default = v.get("_default")
            size = getattr(default, "size", None)
            if size is None and isinstance(default, (list, tuple)):
                size = len(default)
            yield prefix + (str(k),), bool(size is not None and size != 1 and not isinstance(default, (str, bytes)))
        elif isinstance(v, dict):
            yield from _schema_fields(v, prefix + (str(k),))


def _listener_ports(inst, topology: dict) -> dict:
    """{port: listener path under ``listeners``} for the ports a process wires into ``listeners``."""
    out = {}
    for port, target in (topology or {}).items():
        if isinstance(target, (list, tuple)) and target and str(target[0]) == "listeners":
            out[str(port)] = tuple(str(t) for t in target[1:])
    return out


def _writes(inst, topology: dict) -> "tuple[list, dict, list]":
    """(listeners written, {listener: [columns]}, [{listener, column, array}]) from the process's
    declared ports schema, followed through its wiring into ``listeners``."""
    try:
        schema = inst.ports_schema() if callable(getattr(inst, "ports_schema", None)) else {}
    except Exception:                        # noqa: BLE001 -- a schema we cannot read names nothing
        schema = {}
    names, fields, rows = set(), {}, []
    for port, under in _listener_ports(inst, topology).items():
        for path, array in _schema_fields(schema.get(port) or {}, under):
            if not path:
                continue
            listener = path[0]
            column = "listeners__" + "__".join(path)
            names.add(listener)
            fields.setdefault(listener, []).append(column)
            rows.append({"listener": listener, "column": column, "array": array})
    return sorted(names), fields, rows


def build(cache_dir, repo_root=None, ref="master") -> dict:
    """``repo_root`` / ``ref``: the vEcoli checkout whose code builds the cell, and the git ref its
    source links point at (None: no links)."""
    from ecoli.experiments.ecoli_master_sim import CONFIG_DIR_PATH, EcoliSim

    sim = EcoliSim.from_file(CONFIG_DIR_PATH + "default.json")
    sim_data = str(Path(cache_dir) / "simData.cPickle")
    sim.sim_data_path = sim.config["sim_data_path"] = sim_data
    sim.emitter = sim.config["emitter"] = "null"
    sim.build_ecoli()
    comp = sim.ecoli
    nodes = list(_flat(comp.processes)) + list(_flat(comp.steps))
    aid = next((p[1] for p, _ in nodes if len(p) > 2 and p[0] == "agents"), None)
    procs, listener_rows = {}, {}
    flags = {"ppgpp_regulation": None, "trna_attenuation_initiation": None,
             "attenuation_enabled": None, "autoreg_wired": False}
    for path, inst in nodes:
        name = str(path[-1])
        topo = comp.topology
        for k in path:
            topo = (topo or {}).get(k, {})
        kind = _kind(name)
        inner = None
        if kind in ("requester", "evolver"):        # the real process the wrapper holds
            inner = getattr(inst, "process", None) or (getattr(inst, "parameters", None) or {}).get("process")
        real = inner if inner is not None else inst
        params = getattr(real, "parameters", None) or {}
        if name.startswith("ecoli-transcript-initiation"):
            flags["ppgpp_regulation"] = bool(params.get("ppgpp_regulation", False))
            flags["trna_attenuation_initiation"] = bool(params.get("trna_attenuation", False))
        if name.startswith("ecoli-metabolism") and inner is None:
            flags["kinetic_objective_weight"] = params.get("kinetic_objective_weight")
            model = getattr(inst, "model", None)
            flags["kinetic_reactions"] = [str(x) for x in getattr(model, "kinetics_constrained_reactions", [])]
            flags["metabolism_molecules"] = [str(x) for x in getattr(model, "metaboliteNamesFromNutrients", [])]
            flags["homeostatic_molecules"] = [str(x) for x in getattr(inst, "homeostaticTargetMolecules", [])]
        described = type(real)
        wiring = _wiring(topo)
        names, fields, rows = _writes(inst, topo)
        for r in rows:
            listener_rows.setdefault(r["column"], r)
        settings = {}
        for k, v in params.items():
            if str(k).startswith("_") or k in ("seed", "time_step", "timestep", "emit_unique", "name", "process"):
                continue
            sv = _scalar(v)
            if sv is not None:
                settings[str(k)] = sv
        cls = type(inst)
        label = name.replace("ecoli-", "").replace("_evolver", "").replace("-", " ").replace("_", " ")
        procs["/".join(map(str, path))] = {
            "path": "/".join(map(str, path)),
            "name": name,
            "label": label,
            "kind": kind,
            "class": f"{cls.__module__}.{cls.__qualname__}",
            "process_class": f"{described.__module__}.{described.__qualname__}",
            "partitioned_as": kind if inner is not None else None,
            "base": name.rsplit("_", 1)[0] if inner is not None else None,
            "source": _source(described, repo_root, ref),
            "contract": _contract(described),
            "doc": (inspect.getdoc(described) or "").strip()[:1500] or None,
            "inputs": wiring,                # vivarium-core ports are not directed: wired, both ways
            "outputs": wiring,
            "writes_listeners": names,
            "writes_fields": fields,
            "settings": dict(sorted(settings.items())),
        }
    from viva_wholecell_explorer_builders.v2ecoli import zero_reasons
    return {"version": SCHEMA, "agent_id": aid, "processes": procs, "flags": flags,
            "zero_reasons": zero_reasons.applicable(),
            "listener_fields": sorted(listener_rows.values(), key=lambda r: r["column"]),
            "ports_undirected": True}
