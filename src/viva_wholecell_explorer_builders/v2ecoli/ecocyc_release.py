"""Which ids the Explorer names are not in an EcoCyc release, kept as a small versioned list.

The model's data comes from an older EcoCyc than the current one, and EcoCyc has since retired some
of its ids. The builder cannot tell which without EcoCyc's own data, which is not shipped, so this
list (``ecocyc_missing.json``, beside this file) is made from a release's data files, once per
release:

    python -m viva_wholecell_explorer_builders.v2ecoli.ecocyc_release \\
        --ecocyc-dir <EcoCyc release>/data --name-index <index folder>/views/name_index_<...>.json \\
        --genome <index folder>/views/regulation_<...>.json <index folder>/views/model_facts_<...>.json

The EcoCyc data files (``*.dat``) come with Pathway Tools: in its Lisp listener,
``(so 'ECOLI) (create-flat-files-for-current-kb :biopax? nil :dump-fasta? nil)`` writes them to
``.../pgdbs/biocyc/ecocyc/<version>/data/``. Every id the name index names is checked: each
molecule's EcoCyc id (linked or not), the unphosphorylated form it also names, each gene, and each
metabolic reaction; and, from the ``--genome`` views, each gene the Genome page draws, simulated or not. Standard library only.
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
from pathlib import Path

LIST = Path(__file__).with_name("ecocyc_missing.json")
_SKIP = {"pubs.dat", "species.dat"}          # not objects the Explorer links


def ecocyc_ids(data_dir) -> "tuple[set, str | None]":
    """Every object id in a release's data files, and the release's version (from their headers)."""
    ids, version = set(), None
    for f in sorted(Path(data_dir).glob("*.dat")):
        if f.name in _SKIP:
            continue
        with open(f, encoding="latin-1") as fh:
            for line in fh:
                if line.startswith("UNIQUE-ID - "):
                    ids.add(line[len("UNIQUE-ID - "):].strip())
                elif version is None and line.startswith("# Version:"):
                    version = line.split(":", 1)[1].strip()
    return ids, version


def genome_genes(view: dict) -> set:
    """The genes a built regulation or model_facts view places on the genome."""
    return ({c["gene_id"] for c in view.get("cistrons") or []}
            | {g["id"] for g in (view.get("genome") or {}).get("other_genes") or []})


def named_ids(index: dict, genes=()) -> dict:
    """The EcoCyc ids a built name index names, by what names them, and those of ``genes`` with its genes."""
    out = {"molecules": set(), "genes": set(genes), "reactions": set()}
    for e in (index.get("entries") or {}).values():
        if e.get("kind") == "unique molecule":
            continue
        ref = e.get("ecocyc") or {}
        for x in (ref.get("id"), (ref.get("also") or {}).get("id")):
            if x:
                out["molecules"].add(x)
        gene = e.get("gene") or {}
        if gene.get("id"):
            out["genes"].add(gene["id"])
    for r in (index.get("reactions") or {}).values():
        ref = r.get("ecocyc") or {}
        if ref.get("id"):
            out["reactions"].add(ref["id"])
    return out


def missing(index: dict, release_ids: set, genes=()) -> dict:
    return {k: sorted(v - release_ids) for k, v in named_ids(index, genes).items()}


def load() -> dict:
    """The list as shipped: {"ecocyc_version", "generated", "ids": {kind: [...]}}; empty without one."""
    try:
        return json.loads(LIST.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"ecocyc_version": None, "ids": {}}


def missing_set(data: "dict | None" = None) -> "tuple[set, str | None]":
    data = load() if data is None else data
    return {x for v in (data.get("ids") or {}).values() for x in v}, data.get("ecocyc_version")


def latest_release(page_html: str) -> "str | None":
    """The BioCyc collection's current version, from its public database list
    (https://biocyc.org/biocyc-pgdb-list.shtml): "BioCyc collection as of <date> (version 30.0"."""
    m = re.search(r"collection as of [^(]*\(version\s+([0-9]+(?:\.[0-9]+)?)", page_html)
    return m.group(1) if m else None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ecocyc-dir", required=True, help="an EcoCyc release's data folder (*.dat)")
    ap.add_argument("--name-index", required=True, help="a built name_index view (JSON)")
    ap.add_argument("--genome", nargs="*", default=[], help="built regulation and model_facts views (JSON): the genes on the genome")
    ap.add_argument("--out", default=str(LIST))
    a = ap.parse_args(argv)
    release_ids, version = ecocyc_ids(a.ecocyc_dir)
    if not release_ids:
        ap.error(f"no EcoCyc objects in {a.ecocyc_dir}")
    index = json.loads(Path(a.name_index).read_text(encoding="utf-8"))
    genes = {g for f in a.genome for g in genome_genes(json.loads(Path(f).read_text(encoding="utf-8")))}
    found = missing(index, release_ids, genes)
    data = {"ecocyc_version": version, "generated": datetime.date.today().isoformat(),
            "how": "python -m viva_wholecell_explorer_builders.v2ecoli.ecocyc_release (see its docstring)",
            "checked": {k: len(v) for k, v in named_ids(index, genes).items()}, "ids": found}
    Path(a.out).write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    print(f"EcoCyc {version}: " + ", ".join(f"{len(v)} of {data['checked'][k]} {k} missing" for k, v in found.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
