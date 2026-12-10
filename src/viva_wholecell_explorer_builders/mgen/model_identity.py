"""What viva-mgen is, for the Explorer's page: the organism, its logo, and a few things to try first.

The organism is the model's own word for it: ``ORGANISM`` / ``STRAIN`` in the ``viva_mgen`` package if
it declares them, else the organism its metabolic network names in its title ("... of Mycoplasma
genitalium (iPS189)"). If neither says, no organism is given and the page names none. The strain, if the
package declares none, is the one the model's genome length comes from (``parameters.csv``, the
``genome_length_bp`` row's source: "M. genitalium G37"); no strain if that names another organism or none.

No database is linked: viva-mgen's ids are Karr's knowledge-base ids, which no public database page uses
as they are. The examples are looked up in the model's own data by name, so each one exists.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

# a flask-shaped cell (M. genitalium has a tip, its terminal organelle, at one end), with a small network
LOGO = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" width="24" height="24" fill="none">'
        '<path d="M14.2 6.1C9.6 4.6 3.2 7.2 3.2 12.9c0 3.9 3.1 6.9 7.6 6.9 4.9 0 8-3.6 7.6-7.9-.2-1.9-1-3.3-1.9-4.3'
        'L20.8 4" stroke="#fff" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>'
        '<path d="M6.6 14.6 10.8 10.6l4 3.6" stroke="#fff" stroke-width="1.2" stroke-linecap="round" '
        'stroke-linejoin="round" opacity=".85"/><circle cx="6.6" cy="14.6" r="1.6" fill="#fff"/>'
        '<circle cx="10.8" cy="10.6" r="1.6" fill="#fff"/><circle cx="14.8" cy="14.2" r="1.6" fill="#fff"/></svg>')

# the "whole cell" card's icon (24x24 strokes): the flask-shaped cell, its tip, and its chromosome
CELL_ICON = ('<path d="M14.2 6.1C9.6 4.6 3.2 7.2 3.2 12.9c0 3.9 3.1 6.9 7.6 6.9 4.9 0 8-3.6 7.6-7.9-.2-1.9-1-3.3'
             '-1.9-4.3L20.8 4"/><path d="M6.5 13c1-2 2-2 3 0s2 2 3 0"/>')


def _examples(data: Path) -> list:
    from viva_mgen import kb
    from viva_mgen.composites.mgen import build_mgen

    out = []
    model = kb.load_metabolic_model(str(data / "ips189.sbml.xml"))
    met = next((m for m in model.metabolites if (m.name or "").lower() == "pyruvate"), None)
    if met is not None:
        out.append(["pyruvate", met.id.rpartition("_")[0] or met.id])
    dnaa = next((g["gene_id"] for g in kb.load_genes() if g.get("symbol") == "dnaA"), None)
    if dnaa:
        out.append(["DnaA", f"{dnaa}_MONOMER"])
    rxn = next((r for r in model.reactions if (r.name or "").lower() == "pyruvate kinase"), None)
    if rxn is not None:
        out.append(["pyruvate kinase", f"reaction:{rxn.id}"])
    # the assembled ribosome: the one made of other ribosome subunits
    ribo = kb.load_karr_complexes().get("ribosome") or {}
    whole = next((cid for cid, parts in ribo.items() if (parts.get("complexs") or {})), None)
    if whole:
        out.append(["ribosome", whole])
    if "metabolism" in build_mgen():
        out.append(["metabolism", "process:metabolism"])
    return out


def _organism(data: Path) -> "dict | None":
    import viva_mgen
    from viva_mgen import kb

    name, strain, source = getattr(viva_mgen, "ORGANISM", None), getattr(viva_mgen, "STRAIN", None), "viva_mgen"
    if not name:
        title = kb.load_metabolic_model(str(data / "ips189.sbml.xml")).name or ""
        m = re.search(r"\bof ([A-Z][a-z]+ [a-z]+)\b", title)
        name, source = (m.group(1), "the metabolic network's title") if m else (None, None)
    if not name:
        return None
    genus, species = name.split(" ", 1)
    short = f"{genus[0]}. {species}"
    strain_source = source if strain else None
    if not strain:
        strain = _genome_strain(data, name, short)
        strain_source = "the model's genome length (parameters.csv)" if strain else None
    return {"name": name, "short": short, "strain": strain, "source": source, "strain_source": strain_source}


def _genome_strain(data: Path, name: str, short: str) -> "str | None":
    """The strain the model's genome length comes from: its ``parameters.csv`` row ``genome_length_bp``
    gives its source as "<organism> <strain>" ("M. genitalium G37"). None unless that source names this
    organism, by its full or short name, followed by a strain."""
    try:
        with open(Path(data) / "parameters.csv", newline="", encoding="utf-8") as f:
            row = next((r for r in csv.DictReader(f) if r.get("parameter") == "genome_length_bp"), None)
    except OSError:
        return None
    src = ((row or {}).get("source") or "").strip()
    for org in (name, short):
        if src.startswith(org + " "):
            rest = src[len(org):].strip()
            return rest if re.fullmatch(r"[A-Za-z0-9][\w.\-]*", rest) else None
    return None


def build(cache_dir=None, repo_root=None, ref=None, **_opts) -> dict:
    from viva_mgen import kb

    data = Path(cache_dir) if cache_dir else kb.dataset_dir()
    return {
        "organism": _organism(data),
        "logo_svg": LOGO,
        "cell_icon": CELL_ICON,
        "database": None,
        "examples": _examples(data),
    }
