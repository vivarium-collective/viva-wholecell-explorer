"""The process catalog of a viva-mgen model: every process in the whole cell, what it reads and writes.

Read from the composite viva-mgen builds for its cell (``viva_mgen.composites.mgen.build_mgen``): each
process node's class, the stores its ports are wired to, its configuration, and the class's docstring
and source line.
"""
from __future__ import annotations

import importlib
import inspect
from pathlib import Path

VERSION = 9


#: which of the general measurement areas (the Explorer's, shared by every model: Mass & growth, Replication,
#: Transcription, Translation, Metabolism) each of the cell's store groups belongs to; a group not listed is
#: among the other measurements (division, proteome, envelope)
AREAS = {
    "physiology": "Mass & growth",      # mass, volume, growth rate
    "genome": "Replication",            # chromosome copies, replicated fraction, DnaA, supercoiling
    "transcriptome": "Transcription",   # RNA polymerase, RNA modification enzymes, regulators
    "ribosome": "Translation",          # 30S and 50S subunits, assembly factor
    "metabolism": "Metabolism",         # ATP, GTP, NTP and amino-acid pools and supply
    "budget": "Metabolism",             # each process's ATP / GTP / NTP / amino-acid demand
}


#: what each process is for, in the Explorer's role vocabulary (matching.ROLES), with the reason: its own
#: docstring. A process the table does not know gets no role.
ROLES = {
    "replication": (["replication"], 'its description: "dNTP-buffered three-phase replication"'),
    "replication_initiation": (["replication_initiation"], 'its description: "DnaA-ATP monomers bind the oriC boxes ... when it reaches threshold, replication initiation fires"'),
    "chromosome": (["chromosome"], 'its description: "Coordinate-resolved chromosome occupancy, polymerase motion, and collisions"'),
    "supercoiling": (["chromosome"], 'its description: "Gyrase (and topoisomerases) set the superhelical density"'),
    "condensation": (["chromosome"], 'its description: "SMC complexes bind DNA and compact it"'),
    "segregation": (["chromosome"], 'its description: "Decatenation/segregation of the daughter chromosomes"'),
    "dna_damage": (["chromosome"], 'its description: "Stochastic introduction of DNA lesions"'),
    "dna_repair": (["chromosome"], 'its description: "excision and recombination repair of lesions"'),
    "transcription": (["transcription"], 'its description: "Stochastic mRNA synthesis over the full M. genitalium gene set"'),
    "transcriptional_regulation": (["transcriptional_regulation"], 'its description: "TF binding → per-gene RNA-pol binding-probability fold change"'),
    "rna_processing": (["rna_processing"], 'its description: "RNase cleavage of nascent r/t/tmRNA transcripts into mature species"'),
    "rna_modification": (["rna_processing"], 'its description: "Enzymatic modification of unmodified rRNA/tRNA"'),
    "rna_decay": (["rna_decay"], 'its description: "Poisson decay of mRNA species"'),
    "translation": (["translation"], 'its description: "Stochastic protein synthesis proportional to mRNA copy number"'),
    "trna_aminoacylation": (["trna_charging"], 'its description: "Synthetases charge free tRNAs with amino acids"'),
    "protein_processing_i": (["protein_maturation"], 'its description: "N-terminal maturation of nascent peptides"'),
    "protein_translocation": (["protein_maturation"], 'its description: "Translocation of membrane/secreted proteins across the membrane"'),
    "protein_processing_ii": (["protein_maturation"], 'its description: "Signal-peptide cleavage / lipoprotein anchoring of translocated proteins"'),
    "protein_folding": (["protein_maturation"], 'its description: "Chaperone-assisted + spontaneous folding of monomers"'),
    "protein_modification": (["protein_maturation"], 'its description: "Covalent modification of folded monomers"'),
    "protein_activation": (["protein_maturation"], 'its description: "Allosteric activation of regulatable proteins"'),
    "complexation": (["complexation"], 'its description: "Stoichiometric assembly of monomers into complexes"'),
    "ribosome_assembly": (["complexation"], 'its description: "Assembly of 30S and 50S ribosomal subunits" (from ribosomal proteins and rRNAs)'),
    "protein_decay": (["protein_decay"], 'its description: "Poisson decay of protein species"'),
    "metabolism": (["metabolism"], 'its description: "FBA metabolism over iPS189"'),
    "mass": (["growth_division"], 'its description: "Integrate calibrated growth into cell mass, fractions, volume, division"'),
    "ftsz": (["growth_division"], 'its description: "GTP-driven assembly of FtsZ monomers into the contractile Z-ring"'),
    "cytokinesis": (["growth_division"], 'its description: "Z-ring contraction pinches the septum to zero → cell divides"'),
    "terminal_organelle_assembly": (["envelope_host"], 'its description: "Ordered localization of adhesins to the terminal organelle"'),
    "host_interaction": (["envelope_host"], 'its description: "Terminal-organelle-mediated adhesion of M. genitalium to host epithelium"'),
    "allocator": (["allocation"], 'its description: "Central resource allocator ... partitions it among the consumers\' demands"'),
}


def _source(cls, repo_root, ref) -> "dict | None":
    try:
        file = Path(inspect.getsourcefile(cls)).resolve()
        line = inspect.getsourcelines(cls)[1]
        rel = file.relative_to(Path(repo_root).resolve())
    except (TypeError, OSError, ValueError):
        return None
    url = f"https://github.com/vivarium-collective/viva-mgen/blob/{ref}/{rel}#L{line}" if ref else None
    return {"file": str(rel), "line": line, "url": url}


def _path(p) -> str:
    return "/".join(str(x) for x in p) if isinstance(p, (list, tuple)) else str(p)


def _plain(v):
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v][:50]
    return v if isinstance(v, (int, float, str, bool)) or v is None else repr(v)


def build(cache_dir, repo_root=None, ref=None, **_opts) -> dict:
    from viva_mgen.composites.mgen import build_mgen

    from viva_wholecell_explorer_builders.mgen import initial_cell, measurement_columns

    doc = build_mgen()
    # the cell's measurements, as the recorder records them: declared here, so they are listed before any run
    fields = []
    for col, v in sorted(measurement_columns(initial_cell()).items()):
        group = col.split("__")[1]
        fields.append({"listener": group, "column": col, "array": False, **({"area": AREAS[group]} if group in AREAS else {})})
    groups = {f["listener"] for f in fields}
    processes = {}
    for name, node in doc.items():
        if not (isinstance(node, dict) and node.get("_type") == "process"):
            continue
        address = node.get("address", "")
        dotted = address.split(":", 1)[-1]
        module, _, cls_name = dotted.rpartition(".")
        try:
            cls = getattr(importlib.import_module(module), cls_name)
        except (ImportError, AttributeError):
            cls = None
        doc_text = inspect.getdoc(cls) or "" if cls is not None else ""
        label = name.replace("_", " ")
        processes[name] = {
            "path": name, "name": name, "label": label, "kind": "process",
            "class": dotted, "process_class": dotted, "partitioned_as": None, "base": None,
            "source": _source(cls, repo_root, ref) if cls is not None and repo_root else None,
            "contract": None, "doc": doc_text,
            "inputs": {p: _path(v) for p, v in (node.get("inputs") or {}).items()},
            "outputs": {p: _path(v) for p, v in (node.get("outputs") or {}).items()},
            "writes_listeners": sorted({_path(v).split("/")[1] for v in (node.get("outputs") or {}).values()
                                        if _path(v).startswith("cell/") and _path(v).count("/") >= 2}
                                       & groups),
            "writes_fields": {},
            "settings": _plain(node.get("config") or {}),
            "roles": ROLES.get(name, ([], None))[0], "role_basis": ROLES.get(name, ([], None))[1],
        }
    return {"version": VERSION, "agent_id": "cell", "processes": processes, "flags": {},
            "zero_reasons": {"reasons": [], "not_given": {}}, "listener_fields": fields}
