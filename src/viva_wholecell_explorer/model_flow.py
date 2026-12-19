"""How the model is made, as one flow: the experimental data files, ParCa's ten steps, the model
build they write, the cell built from it, and what a run records -- for the Explorer's "Model
pipeline" page.

Everything is read from the code and the model on disk, nothing is written by hand, so the page
follows the code: the files are the ones ParCa resolves (``SourceBundle``: the pinned
``ecoli-sources`` package with v2ecoli's ``flat_overrides`` on top); each ParCa step's purpose is
its module docstring and what it reads and writes are its declared ports (``INPUT_PORTS`` /
``OUTPUT_PORTS``), parsed from the source rather than imported (importing a step loads the whole
fitting stack); the model build, the cell and the recording are the Explorer's own model and
catalog.
"""
from __future__ import annotations

from viva_wholecell_explorer.checkout import lazy

import ast
from pathlib import Path

STEPS_DIR = lazy("v2ecoli", "processes", "parca", "steps")
OVERRIDES_DIR = lazy("v2ecoli", "processes", "parca", "reconstruction", "ecoli", "flat_overrides")
# ports that only pass the pipeline along (each step's tick) or are lookup helpers, not data
_PLUMBING = {"getter", "relation", "molecule_ids", "molecule_groups"}
# the files of the model build, in the order the cell uses them
CACHE_FILES = (("simData.cPickle", "the fitted model (sim_data)"),
               ("sim_data_cache.dill", "per-process configurations, derived from sim_data"),
               ("initial_state.json", "initial cell state"),
               ("metadata.json", "build provenance (inputs, versions)"))


def _group(key: str) -> str:
    return key.split("__", 1)[0] if "__" in key else "core tables"


def sources() -> dict:
    """The data files ParCa reads, grouped by their key's prefix, and v2ecoli's overrides (as the
    model checkout's code finds them: ``provenance.parca_sources``)."""
    from viva_wholecell_explorer.provenance import parca_sources
    view = parca_sources()
    keys = sorted(view.get("files") or {})
    groups: dict = {}
    for k in keys:
        groups.setdefault(_group(k), []).append(k)
    order = sorted(groups, key=lambda g: (g == "core tables", -len(groups[g]), g))
    overrides = sorted(p.stem for p in OVERRIDES_DIR.glob("*.tsv")) if OVERRIDES_DIR.is_dir() else []
    return {"n_files": len(keys), "groups": [{"name": g, "files": groups[g]} for g in order],
            "package": view.get("package") or {"name": "ecoli-sources", "version": None, "commit": None},
            "overrides": overrides, "overrides_dir": "/".join(OVERRIDES_DIR._parts)}


def _literal(tree: ast.Module, name: str, _seen=None):
    """A module-level constant's value, read from the source: a literal, or a dict built from
    other such constants (``{'tick_1': ..., **_SUBSYSTEM_PORTS}``). None if it is anything else."""
    seen = _seen or set()
    if name in seen:
        return None
    seen.add(name)
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == name for t in node.targets):
            v = node.value
            if isinstance(v, ast.Dict) and any(k is None for k in v.keys):
                out = {}
                for k, val in zip(v.keys, v.values):
                    if k is None:                          # ** another constant
                        inner = _literal(tree, getattr(val, "id", ""), seen) if isinstance(val, ast.Name) else None
                        if not isinstance(inner, dict):
                            return None
                        out.update(inner)
                    else:
                        try:
                            out[ast.literal_eval(k)] = ast.literal_eval(val)
                        except ValueError:
                            return None
                return out
            try:
                return ast.literal_eval(v)
            except ValueError:
                return None
    return None


def _ports(d) -> dict:
    """A step's ports as the parts of sim_data it touches and the working values it passes on."""
    parts, working = [], []
    for k, v in (d or {}).items():
        if k.startswith("tick_") or k in _PLUMBING:
            continue
        (parts if isinstance(v, str) and v.startswith("sim_data.") else working).append(k)
    return {"sim_data": sorted(parts), "working": sorted(working)}


def parca_steps() -> list:
    """ParCa's steps, in order: number, name, what it does (its docstring), what it reads and writes."""
    out = []
    for f in sorted(STEPS_DIR.glob("step_*.py")):
        tree = ast.parse(f.read_text(encoding="utf-8"))
        doc = (ast.get_docstring(tree) or "").strip()
        head, _, rest = doc.partition("\n\n")
        # "Step 6 — promoter_binding.  Fit TF binding probabilities and recruitment."
        title = head.split("—", 1)[-1].strip()
        name, _, summary = title.partition(".")
        # the docstring's first paragraph after the title, without its code markup (``x``)
        paragraph = " ".join(rest.split("\n\n", 1)[0].replace("``", "").split()) if rest else ""
        num = f.stem.split("_")[1]
        out.append({"n": int(num) if num.isdigit() else None, "name": name.strip().replace("_", " "),
                    "summary": " ".join(summary.split()), "detail": paragraph[:600],
                    "reads": _ports(_literal(tree, "INPUT_PORTS")), "writes": _ports(_literal(tree, "OUTPUT_PORTS")),
                    "file": f"v2ecoli/processes/parca/steps/{f.name}"})
    return out


SIM_DATA_PY = lazy("v2ecoli", "library", "sim_data.py")
# what each part of sim_data is, in a line, for the parts whose ParCa class's docstring does not say
# (most say only "SimulationData for X", or nothing). A part whose class says what it is is described
# in its own words (part_doc): a model adding a part documents it in its code, not here.
PART_DESC = {
    "complexation": "How protein subunits assemble into complexes: every complexation reaction and its stoichiometry.",
    "constants": "Physical and model-wide constants: Avogadro's number, cell density, the C and D periods.",
    "equilibrium": "Fast binding reactions held at equilibrium (small molecules binding proteins), with their rate constants.",
    "growth_rate_parameters": "Values that change with growth rate: ribosome elongation rates, ppGpp levels, the fraction of RNAP and ribosomes active.",
    "mass": "The cell's mass: dry mass, how it divides into RNA, protein, DNA, lipid and the rest, and how that scales with doubling time.",
    "metabolism": "The metabolic network for FBA: reactions, enzymes and their kinetics, metabolite concentration targets, amino acid supply.",
    "replication": "The chromosome: its sequence, origin and terminus, the C and D periods, gene positions and DnaA boxes.",
    "rna_decay": "RNA degradation: endoRNase kinetics, fitted so each RNA decays at its measured half-life.",
    "transcription": "Every RNA: sequence, length, half-life, and its expression and synthesis probability in each condition.",
    "transcription_regulation": "Transcription factors and their targets: how strongly each binds and how much it changes each target's expression.",
    "translation": "Every protein: sequence, translation efficiency and elongation rates.",
    "two_component_system": "Two-component signalling systems: their phosphorylation reactions and kinetics.",
}


def _chain(n) -> list:
    out = []
    while isinstance(n, ast.Attribute):
        out.append(n.attr)
        n = n.value
    if isinstance(n, ast.Name):
        out.append(n.id)
    return out[::-1]


def part_users(path: Path = SIM_DATA_PY) -> dict:
    """Which of the cell's process configurations read each part of sim_data, and which of its
    fields: ``{part: {process: [field, ...]}}``, from the ``get_<process>_config`` methods that
    build them (``self.sim_data.process.transcription.rna_data``, or a local alias of a part)."""
    use: dict = {}
    for cls in (n for n in ast.parse(path.read_text(encoding="utf-8")).body if isinstance(n, ast.ClassDef)):
        for m in cls.body:
            if not (isinstance(m, ast.FunctionDef) and m.name.startswith("get_") and m.name.endswith("_config")):
                continue
            proc, alias = m.name[4:-7], {}
            for n in ast.walk(m):
                if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                    c = _chain(n.value)
                    if c[:2] == ["self", "sim_data"]:
                        alias[n.targets[0].id] = c[2:]
            for n in ast.walk(m):
                if not isinstance(n, ast.Attribute):
                    continue
                c = _chain(n)
                if c[:2] == ["self", "sim_data"]:
                    rest = c[2:]
                elif c and c[0] in alias:
                    rest = alias[c[0]] + c[1:]
                else:
                    continue
                if rest and rest[0] == "process":
                    rest = rest[1:]
                if not rest:
                    continue
                fields = use.setdefault(rest[0], {}).setdefault(proc, set())
                if len(rest) > 1 and not rest[1].startswith("_"):
                    fields.add(rest[1])
    return {part: {p: sorted(f) for p, f in procs.items()} for part, procs in use.items()}


def _dataclass_dirs() -> list:
    """Where the model checkout keeps the ParCa classes that build sim_data's parts: under its
    package (v2ecoli) or at its root (vEcoli)."""
    from viva_wholecell_explorer import checkout
    root = checkout.default()
    rel = Path("reconstruction") / "ecoli" / "dataclasses"
    return [d for d in (root / checkout.package_of(root) / "processes" / "parca" / rel, root / rel) if d.is_dir()]


def _says_something(doc: str, cls_name: str) -> bool:
    """A docstring that describes its part: not empty, not just a name, not "SimulationData for X"."""
    first = (doc or "").strip().split("\n\n")[0].strip()
    words = first.split()
    return (len(words) >= 4 and not first.lower().startswith("simulationdata for")
            and first.rstrip(".").replace(" ", "").lower() != cls_name.lower())


def part_doc(name: str, dirs=None) -> str:
    """What part ``name`` of sim_data is, in the words of the ParCa class that builds it (the first
    class in ``<dataclasses>/**/<name>.py``, read without importing it); "" when it does not say."""
    for d in (dirs if dirs is not None else _dataclass_dirs()):
        for f in sorted(Path(d).rglob(f"{name}.py")):
            try:
                tree = ast.parse(f.read_text(encoding="utf-8"))
            except (OSError, SyntaxError, UnicodeDecodeError):
                continue
            cls = next((n for n in tree.body if isinstance(n, ast.ClassDef)), None)
            doc = ast.get_docstring(cls) if cls is not None else None
            if doc and _says_something(doc, cls.name):
                return " ".join(doc.strip().split("\n\n")[0].split())
    return ""


def parts(steps: list) -> dict:
    """Each part of sim_data the steps write: what it is, which steps write and read it, and which
    of the cell's processes use it."""
    users = part_users()
    names = []
    for st in steps:
        for x in st["writes"]["sim_data"]:
            if x not in names:
                names.append(x)
    return {x: {"desc": part_doc(x) or PART_DESC.get(x, ""),
                "written_by": [st["n"] for st in steps if x in st["writes"]["sim_data"]],
                "read_by": [st["n"] for st in steps if x in st["reads"]["sim_data"]],
                "used_by": users.get(x, {})} for x in names}


# Where four kinds of value go, from the data file to a running cell -- for "Follow this value".
# Keyed by the provenance record's ``what`` (provenance.py). Each hop names a step, a part of the
# model and a field, or a process: the tests check every one against the code (the steps' ports,
# the configuration code that hands the field to the process), so the outline can't drift from it.
FOLLOW = {
    "protein half-life": {
        "steps": [[1, "Selection order: manual override, measured, pulsed SILAC, then the N-end rule (N-terminal residue)."],
                  [2, "Applies a literature correction (protein_deg_rates_adjustments), if this protein is listed."]],
        "part": "translation", "field": "monomer_data[\"deg_rate\"]",
        "as": "first-order rate constant k = ln 2 / t½ (1/s)",
        "process": "protein_degradation", "config": "raw_degradation_rate",
        "run": "Each time step, protein degradation removes copies of the protein at that rate.",
    },
    "mRNA half-life": {
        "steps": [[1, "Takes the measured half-life, else the average over mRNAs."],
                  [2, "Applies a literature correction (rna_deg_rates_adjustments), if this RNA is listed."],
                  [3, "Fits RNA decay (endoRNase kinetics) so RNAs decay at these rates."]],
        "part": "transcription", "field": "cistron_data[\"deg_rate\"]",
        "as": "a first-order degradation rate constant (1/s), used to derive that of each transcription unit holding the gene (rna_data[\"deg_rate\"])",
        "process": "rna_degradation", "config": "rna_deg_rates",
        "run": "Each time step, RNA degradation breaks down copies of the RNA at that rate.",
    },
    "translation efficiency": {
        "steps": [[1, "Takes the measured efficiency, else the mean of the measured ones."],
                  [2, "Applies a literature correction (balanced_translation_efficiencies), if listed."],
                  [3, "Uses it when fitting expression: how much protein each mRNA makes (steps 4 and 5 do the same for the other conditions)."]],
        "part": "translation", "field": "translation_efficiencies_by_monomer",
        "as": "relative translation efficiency per protein (dimensionless; normalized when the process is configured)",
        "process": "polypeptide_initiation", "config": "translation_efficiencies",
        "run": "Polypeptide initiation: the probability of ribosome initiation on each protein's mRNA is proportional to mRNA count × translation efficiency (normalized over all proteins); polypeptide elongation then synthesizes the protein.",
    },
    "TF effect": {
        "steps": [[1, "Reads the measured fold changes (fold_changes.tsv, then fold_changes_nca.tsv)."],
                  [4, "Fits expression with the transcription factor active and inactive."],
                  [6, "Fits the factor's effect on each transcription unit (Δ) so expression matches the measurements."],
                  [7, "Adjusts promoter recruitment and ligand levels to the fitted effects."]],
        "part": "transcription_regulation", "field": "delta_prob",
        "as": "a change in synthesis probability (Δ) while the factor is bound; shown here as the fold change it makes, 1 + Δ ÷ the unit's basal probability (off = clipped at zero)",
        "process": "transcript_initiation", "config": "delta_prob",
        "run": "While the factor is bound (set each time step by the TF binding step), transcript initiation raises or lowers the unit's synthesis probability by Δ.",
    },
    "RNA expression": {
        "steps": [[1, "Takes the gene's TPM from the RNA-seq table, in the tier and condition the build records, and divides by the sum over all genes (zero-TPM short operon mRNAs are first assigned a value from their operon); then distributes each gene's share over the transcription units that carry it."],
                  [2, "Multiplies a unit's expression by rna_expression_adjustments, if one of its genes is listed, and renormalizes."],
                  [3, "Refits basal expression: rRNA and tRNA are set to their shares, and each mRNA's expression is rescaled to meet the demand for its protein; the units' synthesis probabilities follow from expression and degradation."],
                  [6, "Fits each unit's basal promoter probability together with the transcription factors' effects."],
                  [7, "Adjusts promoter probabilities to the fitted TF binding."]],
        "part": "transcription", "field": "cistron_expression[\"basal\"]",
        "as": "fraction of total basal expression (RNA-seq, before the step 3 fit)",
        "process": "transcript_initiation", "config": "basal_prob", "config_part": "transcription_regulation",
        "run": "Each time step, transcript initiation starts RNA polymerases on each transcription unit in proportion to its promoter probability: basal_prob, changed by any bound transcription factor (delta_prob).",
    },
    "complex stoichiometry": {
        "steps": [[1, "Merges the reaction's rows (removed, added, modified); maps a miscRNA subunit with its own transcription unit to that unit; assigns compartments; builds the complexation matrix (missing subunit counts set to 1 and flagged unknown)."],
                  [3, "Sets how many ribosomal and RNA polymerase subunits the cell needs from the ribosome's and RNA polymerase's stoichiometry, while fitting basal expression."],
                  [4, "Does the same in each transcription-factor condition."],
                  [5, "Samples cells and runs complexation to steady state with this matrix, to get each condition's average counts."]],
        "part": "complexation", "field": "stoich_matrix()",
        "as": "a column of the complexation matrix: subunits negative, the complex positive",
        "process": "complexation", "config": "stoichiometry",
        "run": "Each time step, complexation forms complexes stochastically (Gillespie), every reaction at the same rate (complexation_rate), using up its subunits in these numbers.",
    },
    "binding rates": {
        "steps": [[1, "Takes each binding reaction's forward and reverse rates from equilibrium_reaction_rates.tsv (else the file's medians); a two-component reaction takes its template's rates."],
                  [5, "Runs the binding reactions to steady state in sampled cells, to get each condition's average counts."],
                  [7, "Refits the reverse rate of each one-component TF's ligand binding, to match the TF occupancy required by the promoter fit."]],
        "part": "equilibrium", "field": "rates_rev",
        "as": "mass-action rate constants on concentrations in mol/L (k_fwd, k_rev; K = k_rev / k_fwd)",
        "process": "equilibrium", "config": "rates_rev",
        "run": "Each time step, the equilibrium process solves the binding reactions to steady state with these rates (or integrates the slow ones over the time step); two-component systems are integrated by their own process with theirs.",
    },
    "kinetics": {
        "steps": [[1, "Matches metabolism_kinetics.tsv rows to the reaction by enzyme and reactants, adjusts each kcat to 37 °C (×2^((37 − T)/10); 25 °C when not given), and keeps their min, mean and max."]],
        "part": "metabolism", "field": "_kcats",
        "as": "the reaction's kcat target: min, mean and max over the matched rows, in 1/s",
        "process": "metabolism", "config": "kcats",
        "run": "Each time step, FBA aims each constrained reaction's flux at kcat × enzyme count × saturation; the objective penalises fluxes outside the min–max range.",
    },
    "ppGpp response": {
        "steps": [[1, "Gives each ppGpp-regulated gene a log2 fold change: the direction from ppgpp_regulation.tsv (with its added and removed rows), the size from ppgpp_fc.tsv when its category is A–D and agrees, else a default."],
                  [3, "Splits each unit's basal expression into expression with ppGpp-bound and with free RNA polymerase, from the genes' fold changes."],
                  [9, "Refits both to meet RNA polymerase and ribosome requirements across growth rates."]],
        "part": "transcription", "field": "ppgpp_fold_changes",
        "as": "a log2 fold change per gene; per unit, expression with ppGpp-bound and free RNA polymerase (exp_ppgpp, exp_free)",
        "process": "transcript_initiation", "config": "exp_ppgpp", "config_part": "transcription",
        "run": "Each time step, transcript initiation mixes each unit's two expressions by the fraction of RNA polymerase bound to ppGpp at the cell's ppGpp level (synth_prob_from_ppgpp).",
    },
    "mass fraction": {
        "steps": [[1, "Fits a cubic spline to dry_mass_composition.tsv against doubling time for each component, evaluates it at the model's doubling time and normalizes; DNA comes from the genome's mass and the C and D periods."],
                  [3, "Uses the RNA and protein mass to set how much RNA and protein the basal cell makes."],
                  [4, "Does the same in each transcription-factor condition."],
                  [8, "Sets each condition's dry mass and the share of small molecules."]],
        "part": "mass", "field": "mass_fractions",
        "as": "a fraction of dry mass at the model's doubling time",
        "process": "metabolism", "config": "get_biomass_as_concentrations", "config_part": "mass",
        "run": "Each time step, metabolism recomputes its biomass targets (lipid, LPS, murein, glycogen, ions, soluble pool) from these fractions at the cell's RNA-to-protein ratio, and FBA makes them.",
    },
    # the route into conc_dict differs per metabolite (measured, rule, biomass, medium, linked); the
    # source record carries it (provenance.metabolite_targets), these are the hops every target takes
    "metabolite target": {
        "steps": [[1, "Builds the target: from the measurements, a rule or the biomass composition, then the medium (Metabolism, ConcentrationUpdates)."],
                  [3, "Puts each target's molecules into the basal cell at that concentration and rescales the cell's dry mass to hold them."],
                  [4, "Does the same in each transcription-factor condition, with that condition's medium."],
                  [8, "Does the same again when it sets each condition's mass."]],
        "part": "metabolism", "field": "concentration_updates.default_concentrations_dict",
        "as": "a concentration (the targets before the medium; the cell applies its medium the same way, which for minimal medium gives conc_dict)",
        "process": "metabolism", "config": "concentration_updates",
        "run": "Each time step, metabolism's FBA holds the molecule at its target: the homeostatic term in its objective is zero when the concentration is on target (fba_results.target_concentrations).",
    },
}


def model_build(meta: dict) -> dict:
    """The build the Explorer shows: which ParCa made it and the files it holds."""
    cache = Path(meta.get("cache_dir") or "")
    files = [{"name": n, "role": role, "bytes": (cache / n).stat().st_size}
             for n, role in CACHE_FILES if (cache / n).is_file()]
    return {"cache_dir": str(cache), "folder": cache.name, "source": meta.get("model_source") or {},
            "condition": meta.get("condition"), "media_id": meta.get("media_id"), "files": files,
            "n_species": meta.get("n_species"), "n_reactions": meta.get("n_reactions")}


def cell(catalog: "dict | None") -> dict:
    """The cell built from the model: its processes and steps, and the listener fields it records."""
    procs = (catalog or {}).get("processes") or {}
    kinds: dict = {}
    for p in procs.values():
        k = p.get("kind") or "process"
        kinds[k] = kinds.get(k, 0) + 1
    return {"composite": "ecoli_baseline", "n_processes": len(procs), "kinds": kinds,
            "n_listener_fields": len((catalog or {}).get("listener_fields") or [])}


_STATIC: dict = {}


def model_flow(meta: dict, catalog: "dict | None" = None, n_runs: "int | None" = None) -> dict:
    """The whole flow for the Explorer's page. The sources and ParCa's steps are read once."""
    if "sources" not in _STATIC:
        try:
            _STATIC["sources"] = sources()
        except Exception as e:                    # noqa: BLE001 -- said on the page, not hidden
            _STATIC["sources"] = {"error": f"{type(e).__name__}: {e}"}
    if "steps" not in _STATIC:
        _STATIC["steps"] = parca_steps()
        _STATIC["parts"] = parts(_STATIC["steps"])
    if "files" not in _STATIC:
        try:
            from viva_wholecell_explorer.data_routes import file_routes
            _STATIC["files"] = file_routes(_STATIC["sources"], _STATIC["steps"], part_users())
        except Exception as e:                    # noqa: BLE001 -- said on the page, not hidden
            _STATIC["files"] = {"error": f"{type(e).__name__}: {e}"}
    return {"sources": _STATIC["sources"], "parca": _STATIC["steps"], "parts": _STATIC["parts"], "follow": FOLLOW,
            "files": _STATIC["files"],
            "build": model_build(meta),
            "config_file": "/".join(SIM_DATA_PY._parts),
            "cell": cell(catalog), "n_runs": n_runs}
