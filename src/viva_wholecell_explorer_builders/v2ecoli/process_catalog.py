"""The process catalog of a v2ecoli model, built by the model's own code.

For every process node of the baseline cell: its composite path, class, source location, the stores
it reads and writes (its wiring), its ``ProcessContract`` (summary, equations, symbols, ports,
assumptions, references), its settings, and the listener fields it writes. Partitioned processes
appear in the composite as ``Requester`` / ``Evolver`` wrappers; the real process (whose class
carries the contract) is resolved from the cell's ``process`` store.

Runs inside the model's checkout: the cell comes from ``v2ecoli.build_composite`` (every branch has
it), built with the null emitter so building writes nothing.
"""
from __future__ import annotations

import inspect
from pathlib import Path

from viva_wholecell_explorer_builders._common import find_cell as _find_cell, walk_instances as _walk_instances

SCHEMA = 7          # 5: zero_reasons; 6: roles; 7: allocation role

#: what each process is for, in the Explorer's role vocabulary (matching.ROLES), with the reason: its own
#: description (module or class docstring). Keyed by the step's name without its requester / evolver suffix;
#: a name the table does not know gets no role.
ROLES = {
    "ecoli-chromosome-replication": (["replication", "replication_initiation"], 'its description: "Performs initiation, elongation, and termination of active partial chromosomes"'),
    "ecoli-chromosome-structure": (["chromosome"], 'its description: "manages the structural state of the chromosome during replication, handling interactions between replication forks and bound molecules"'),
    "ecoli-transcript-initiation": (["transcription"], 'its description: "models the binding of RNA polymerase (RNAP) to each gene"'),
    "ecoli-transcript-elongation": (["transcription"], 'its description: "models nucleotide polymerization into RNA molecules by RNA polymerases"'),
    "ecoli-tf-binding": (["transcriptional_regulation"], 'its description: "models how transcription factors bind to promoters"'),
    "ecoli-tf-unbinding": (["transcriptional_regulation"], 'its description: "Unbind transcription factors from DNA"'),
    "ppgpp-initiation": (["transcriptional_regulation"], 'its description: "ppGpp-dependent transcript initiation regulation"'),
    "ecoli-two-component-system": (["transcriptional_regulation"], 'its description: "phosphotransfer ... from histidine kinases to response regulators"; their phosphorylated forms are transcription factors of the model'),
    "ecoli-equilibrium": (["transcriptional_regulation"], 'its description: "how ligands are bound to or unbound from their transcription factor binding partners"'),
    "ecoli-rna-maturation": (["rna_processing"], 'its description: "Converts unprocessed tRNA/rRNA molecules into mature tRNA/rRNAs"'),
    "ecoli-rna-degradation": (["rna_decay"], 'its description: RNA degradation by endo- and exoRNases'),
    "ecoli-polypeptide-initiation": (["translation"], 'its description: "assembly of 30S and 50S ribosomal subunits into 70S ribosomes on mRNA transcripts"'),
    "ecoli-polypeptide-elongation": (["translation", "trna_charging"], 'its description: "polymerization of amino acids into polypeptides by ribosomes"; its class: "Steady-state tRNA-charging elongation model"'),
    "ecoli-complexation": (["complexation"], 'its description: "monomers are assembled into complexes"'),
    "ecoli-protein-degradation": (["protein_decay"], 'its description: "accounts for the degradation of protein monomers"'),
    "ecoli-metabolism": (["metabolism"], 'its description: "microbial metabolism using flux-balance analysis"'),
    "exchange_data": (["metabolism"], 'its description: "Update metabolism exchange constraints according to environment concs"'),
    "media_update": (["environment"], 'its description: "Update environment concentrations according to current media ID"'),
    "shape_step": (["growth_division"], 'its description: "capsule cell geometry from mass"'),
    "mark_d_period": (["growth_division"], 'its description: "Set division flag after D period has elapsed"'),
    "division": (["growth_division"], 'its description: "Detect division and produce daughter cells"'),
}


def roles_of(path: str):
    """A step's roles and their reason (``ROLES``); the bookkeeping steps (allocators, unique-molecule updates,
    listeners, the emitter, the clock) are infrastructure."""
    name = path.split("/")[-1]
    base = name[:-len("_requester")] if name.endswith("_requester") else name[:-len("_evolver")] if name.endswith("_evolver") else name
    if base in ROLES:
        return ROLES[base]
    if base.startswith("allocator"):
        return ["allocation"], 'its description: "Reads requests from PartionedProcesses, and allocates molecules according to process priorities"'
    if base.startswith("unique_update") or base.endswith(("listener", "deriver")) or base in ("emitter", "global_clock"):
        return ["infrastructure"], "its kind: bookkeeping (unique-molecule updates, listeners, emitter, clock)"
    return [], None
GITHUB_BLOB = "https://github.com/vivarium-collective/v2ecoli/blob/main/{path}#L{line}"


def _root(repo_root=None) -> Path:
    """The checkout the catalog's code comes from: ``repo_root`` when given (``--repo`` inside a
    checkout), else wherever the imported v2ecoli lives -- the code it is built with."""
    if repo_root:
        return Path(repo_root).resolve()
    import v2ecoli
    return Path(v2ecoli.__file__).resolve().parents[1]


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








def _source(cls, repo_root=None, ref="main") -> dict:
    try:
        f = Path(inspect.getsourcefile(cls)).resolve()
        line = inspect.getsourcelines(cls)[1]
    except (TypeError, OSError):
        return {"file": None, "line": None, "url": None}
    try:
        rel = f.relative_to(_root(repo_root)).as_posix()
        url = GITHUB_BLOB.replace("/main/", f"/{ref}/").format(path=rel, line=line) if ref else None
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




def build(cache_dir, repo_root=None, ref="main") -> dict:
    """``repo_root`` / ``ref``: the checkout whose v2ecoli is imported and the git ref its source
    links point at (None: no links, for code not on GitHub)."""
    from v2ecoli import build_composite

    comp = build_composite("ecoli_baseline", cache_dir=str(cache_dir), seed=0, emitter="null")
    aid, cell = _find_cell(comp.state)
    process_store = cell.get("process") or {}
    procs = {}
    flags = {"ppgpp_regulation": None, "trna_attenuation_initiation": None,
             "attenuation_enabled": bool((cell.get("attenuation_config") or {}).get("enabled", False)),
             "autoreg_wired": False}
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
            flags["autoreg_wired"] = True      # something writes the dnaA unit's autoregulation input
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
            "source": _source(described, repo_root, ref),
            "contract": _contract(described),
            "doc": (inspect.getdoc(described) or "").strip()[:1500] or None,
            "inputs": _wiring(node.get("inputs")),
            "outputs": _wiring(node.get("outputs")),
            "writes_listeners": _writes_listeners(inst, node.get("outputs")),
            "writes_fields": _writes_fields(inst),
            "settings": _settings(params, inst, inner, process_store, name),
        }
        procs["/".join(path)]["roles"], procs["/".join(path)]["role_basis"] = roles_of("/".join(path))
    from viva_wholecell_explorer_builders.v2ecoli import zero_reasons
    return {"version": SCHEMA, "agent_id": aid, "processes": procs, "flags": flags,
            "zero_reasons": zero_reasons.applicable(),
            "listener_fields": _listener_fields(cell.get("listeners") or {})}

