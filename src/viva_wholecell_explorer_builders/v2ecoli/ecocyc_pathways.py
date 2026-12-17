"""The Metabolic network page's pathways, made on this machine from an EcoCyc release and never shipped.

EcoCyc's data are free to use but come under BioCyc's licence, whose conditions on redistribution the Explorer does
not take on: so the Explorer does not carry EcoCyc's pathways. Anyone with an EcoCyc release makes them here, once per
release, into the Explorer's own index folder:

    python -m viva_wholecell_explorer_builders.v2ecoli.ecocyc_pathways \\
        --ecocyc-dir <EcoCyc release>/data --index-dir <the Explorer's index folder>

The EcoCyc data files (``*.dat``) come with Pathway Tools (see ``ecocyc_release``). Written: each pathway that lists
reactions (a super-pathway, which lists pathways, is left out: its parts are there), with its name, its classes
(named), its reactions (EcoCyc reaction ids, which the model's own reactions are entries of) and, for each reaction,
its main substrates and products in the pathway (EcoCyc's PRIMARIES), which the page draws its lines between.
A super-pathway (one that lists pathways) keeps only the reactions it lists itself: its pathways' are theirs. A
pathway that lists a composite reaction (one EcoCyc also gives as its steps, reactions.dat: each step IN-PATHWAY the
composite) gets the steps too, since a model may have the steps rather than the composite.
Standard library only.
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
from pathlib import Path

FILE = "network_groups_v2ecoli.json"         # in <index dir>/local/
#: the categories the Metabolic network page colours and places its sections by (whole_cell.METABOLIC_NETWORK
#: "categories", after KEGG's global map), each EcoCyc section's; a section not named here is "Other metabolism"
CATEGORY = {
    **{s: "Carbohydrates and energy" for s in (
        "Generation of Precursor Metabolites and Energy", "Carbohydrate Degradation", "Carbohydrate Biosynthesis",
        "Carboxylic Acid Degradation", "Carboxylic Acid Biosynthesis", "C1 Compound Utilization and Assimilation",
        "Alcohol Degradation", "Aldehyde Degradation", "Polymeric Compound Degradation")},
    **{s: "Amino acids" for s in (
        "Amino Acid Biosynthesis", "Amino Acid Degradation", "Amide, Amidine, Amine, and Polyamine Biosynthesis",
        "Amide, Amidine, Amine, and Polyamine Degradation")},
    **{s: "Nucleotides" for s in ("Nucleoside and Nucleotide Biosynthesis", "Nucleoside and Nucleotide Degradation")},
    **{s: "Cofactors and vitamins" for s in ("Cofactor, Carrier, and Vitamin Biosynthesis", "Tetrapyrrole Biosynthesis")},
    **{s: "Lipids" for s in ("Fatty Acid and Lipid Biosynthesis", "Fatty Acid and Lipid Degradation")},
    **{s: "Cell envelope and glycans" for s in ("Cell Structure Biosynthesis", "Glycan Pathways", "Macromolecule Modification")},
    **{s: "Terpenoids, aromatics and secondary metabolites" for s in (
        "Secondary Metabolite Biosynthesis", "Secondary Metabolite Degradation", "Aromatic Compound Biosynthesis",
        "Aromatic Compound Degradation", "Polyprenyl Biosynthesis",
        "Hormone, Neurotransmitter, and Signaling Molecule Biosynthesis")},
}


def _records(path: Path):
    """Each record of a .dat file: {attribute: [values]} (continuation lines joined)."""
    rec: dict = {}
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if line.startswith("//"):
                if rec:
                    yield rec
                rec = {}
                continue
            if line.startswith("/") and rec:            # a continuation of the last value
                continue
            m = re.match(r"^([A-Z0-9-]+) - (.*)$", line.rstrip("\n"))
            if m:
                rec.setdefault(m.group(1), []).append(m.group(2))
    if rec:
        yield rec


def _plain(name: str) -> str:
    """A name without EcoCyc's markup (<i>, &alpha;)."""
    return re.sub(r"<[^>]+>|&([a-zA-Z]+);", lambda m: m.group(1) or "", name)


def _ids(text: str) -> list:
    """The ids of a Lisp list such as ("A" "B") or (A B), or a bare id."""
    return [a or b for a, b in re.findall(r'"([^"]+)"|([^\s()"]+)', text) if (a or b) != "NIL"]


def _primaries(values) -> dict:
    """PRIMARIES lines -> {reaction: [[main substrates], [main products]]}."""
    out = {}
    for v in values:
        m = re.match(r'^\("?([^"\s()]+)"?\s+\((.*?)\)\s+\((.*?)\)\)$', v)
        if m:
            out[m.group(1)] = [_ids(m.group(2)), _ids(m.group(3))]
    return out


def build(ecocyc_dir) -> dict:
    d = Path(ecocyc_dir)
    version = None
    with open(d / "pathways.dat", encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("# Version:"):
                version = line.split(":", 1)[1].strip()
                break
    crec = [r for r in _records(d / "classes.dat") if "UNIQUE-ID" in r]
    classes = {r["UNIQUE-ID"][0]: _plain(r.get("COMMON-NAME", [r["UNIQUE-ID"][0]])[0]) for r in crec}
    parent = {r["UNIQUE-ID"][0]: r["TYPES"][0] for r in crec if r.get("TYPES")}

    def section(types) -> "str | None":
        """Where a pathway sits on the page: its class just under EcoCyc's "Pathways" (energy, cofactors ...), or
        under Biosynthesis and Degradation, which hold most pathways, the class one further down (amino acid
        biosynthesis ...)."""
        for t in types:
            chain, c = [], t
            while c in parent and c != "Pathways" and len(chain) < 20:
                chain.append(c)
                c = parent[c]
            if c != "Pathways" or not chain:
                continue
            top = chain[-1]
            pick = chain[-2] if top in ("Biosynthesis", "Degradation") and len(chain) > 1 else top
            return classes.get(pick, pick)
        return None
    recs = [r for r in _records(d / "pathways.dat") if "UNIQUE-ID" in r]
    pathway_ids = {r["UNIQUE-ID"][0] for r in recs}
    # a composite reaction's steps: the reactions that name it, a reaction, as what they are in
    steps: dict = {}
    if (d / "reactions.dat").exists():
        rrec = [r for r in _records(d / "reactions.dat") if "UNIQUE-ID" in r]
        rids = {r["UNIQUE-ID"][0] for r in rrec}
        for r in rrec:
            for c in r.get("IN-PATHWAY", []):
                if c in rids:
                    steps.setdefault(c, []).append(r["UNIQUE-ID"][0])
    groups = []
    for r in recs:
        # a super-pathway lists pathways (drawn as themselves) and may list reactions of its own: it keeps those
        rx = [x for x in r.get("REACTION-LIST", []) if x not in pathway_ids]
        if not rx:
            continue
        rx = rx + [st for x in rx for st in steps.get(x, [])]          # a composite reaction listed: its steps too
        groups.append({"id": r["UNIQUE-ID"][0], "name": _plain(r.get("COMMON-NAME", r["UNIQUE-ID"])[0]),
                       "classes": [classes.get(t, t) for t in r.get("TYPES", [])],
                       "section": section(r.get("TYPES", [])) or "Other pathways",
                       "category": CATEGORY.get(section(r.get("TYPES", [])) or "", "Other metabolism"),
                       "reactions": sorted(set(rx)), "primaries": _primaries(r.get("PRIMARIES", []))})
    groups.sort(key=lambda g: (g["section"].lower(), g["name"].lower()))
    return {"made": datetime.date.today().isoformat(), "source": f"EcoCyc {version or '(version not stated)'}",
            "built_here": True, "groups": groups}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ecocyc-dir", required=True, help="an EcoCyc release's data folder (pathways.dat, classes.dat)")
    ap.add_argument("--index-dir", required=True, help="the Explorer's index folder (it reads <index dir>/local/)")
    a = ap.parse_args(argv)
    out = build(a.ecocyc_dir)
    dest = Path(a.index_dir).resolve() / "local" / FILE
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=0), encoding="utf-8")
    print(f"{len(out['groups'])} pathways from {out['source']} -> {dest} (this machine's only: not to be shipped)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
