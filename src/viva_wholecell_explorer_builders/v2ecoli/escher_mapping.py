"""Which of the model's metabolic reactions are drawn on Escher's E. coli maps, kept as a small versioned file.

The Explorer's Metabolism page plays a run's reaction fluxes on Escher's hand-drawn maps of E. coli metabolism
(escher.github.io, MIT licence; drawn for the BiGG models). The maps name reactions and metabolites by BiGG
id, the model by EcoCyc id, so this mapping (``escher_mapping.json``, beside this file) says which of the
model's reactions each drawn reaction is. It is made once per model data change, from:

    python -m viva_wholecell_explorer_builders.v2ecoli.escher_mapping \\
        --cache <model build folder> --bigg-model <iML1515.json> --ecocyc-dir <EcoCyc release>/data

- metabolites: each of the model's (EcoCyc) compounds to a BiGG metabolite: BiGG's own link to the MetaCyc
  id first, then EcoCyc's link to BiGG, then a cross-reference both name (MetaNetX, KEGG, ChEBI, HMDB, SEED),
  then the hand-checked ``ALIASES`` below (one form of a compound the model names where BiGG names another);
- reactions: the same metabolites in the same compartments, each on the same side (protons and water left
  out: the two count them differently); a reaction run backwards is the same reaction in reverse.

A reaction whose metabolites do not all link, or that no BiGG reaction matches, is not drawn: the page lists
it beside the map as not on it. The BiGG model and the EcoCyc data files are not shipped (EcoCyc's come with
Pathway Tools, see ``ecocyc_release``). Standard library and numpy only.
"""
from __future__ import annotations

import argparse
import collections
import datetime
import json
import re
from pathlib import Path

OUT = Path(__file__).with_name("escher_mapping.json")
MAPS = Path(__file__).with_name("escher_maps")
#: metabolites both models leave out of a reaction's match: each counts protons and water its own way
IGNORE = {"h", "h2o"}
#: the model's compound -> BiGG's, where the model names a particular form (an anomer, the generic sugar) and
#: BiGG another, or no link says; each checked by its EcoCyc name against BiGG's
ALIASES = {
    # BiGG's model has one glucose 6-phosphate, D-glucose 6-phosphate (g6p; no separate anomers)
    "ALPHA-GLC-6-P": "g6p",            # EcoCyc: alpha-D-glucose 6-phosphate
    "GLC-6-P": "g6p",                  # EcoCyc: beta-D-glucose 6-phosphate
    # ... one D-glucose (glc__D; its MetaCyc link: Glucopyranose)
    "GLC": "glc__D",                   # EcoCyc: beta-D-glucopyranose
    "ALPHA-GLUCOSE": "glc__D",         # EcoCyc: alpha-D-glucopyranose
    # ... one ribose 5-phosphate (r5p; its MetaCyc link: CPD-15318, the alpha form)
    "RIBOSE-5P": "r5p",                # EcoCyc: D-ribose 5-phosphate
    "CPD-16551": "r5p",                # EcoCyc: beta-D-ribose 5-phosphate
    "CPD-15895": "r5p",                # EcoCyc: aldehydo-D-ribose 5-phosphate
    "CPD-15317": "r5p",                # EcoCyc: D-ribofuranose 5-phosphate
    # ... one glucosamine 6-phosphate (gam6p; its MetaCyc link: D-GLUCOSAMINE-6-P)
    "CPD-13469": "gam6p",              # EcoCyc: alpha-D-glucosamine 6-phosphate
}
_COMP = re.compile(r"^(.+)\[(\w+)\]$")


def _compounds(ecocyc_dir) -> "tuple[dict, dict]":
    """EcoCyc's compounds: id -> name, and id -> [(cross-reference database, id)] (BIGG included)."""
    names, refs, cur = {}, collections.defaultdict(list), None
    with open(Path(ecocyc_dir) / "compounds.dat", encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("UNIQUE-ID - "):
                cur = line[12:].strip()
            elif cur and line.startswith("COMMON-NAME - "):
                names[cur] = re.sub(r"<[^>]+>|&([a-z]+);", lambda m: m.group(1) or "", line[14:].strip())
            elif cur and line.startswith("DBLINKS - "):
                m = re.match(r'DBLINKS - \(("?)([A-Z-]+)\1 "([^"]+)"', line)
                if m:
                    refs[cur].append((m.group(2), m.group(3)))
    return names, refs


_DB = {"METANETX": "metanetx.chemical", "LIGAND-CPD": "kegg.compound", "CHEBI": "chebi", "HMDB": "hmdb",
       "SEED": "seed.compound"}


def link_metabolites(species, bigg_model: dict, names: dict, refs: dict) -> "tuple[dict, dict]":
    """Each of the model's compounds (no compartment) to one BiGG metabolite (no compartment), and how."""
    by_ref, by_metacyc = collections.defaultdict(set), collections.defaultdict(set)
    for mt in bigg_model["metabolites"]:
        base = mt["id"].rsplit("_", 1)[0]
        for ns, vals in (mt.get("annotation") or {}).items():
            for v in (vals if isinstance(vals, list) else [vals]):
                v = str(v).replace("CHEBI:", "")
                if ns == "biocyc" and v.startswith("META:"):
                    by_metacyc[v[5:]].add(base)
                by_ref[(ns, v)].add(base)
    link, how = {}, {}
    for c in sorted({_COMP.match(s).group(1) if _COMP.match(s) else s for s in species}):
        cand, route = set(), None
        if c in ALIASES:
            cand, route = {ALIASES[c]}, "checked by hand"
        elif by_metacyc.get(c):
            cand, route = by_metacyc[c], "BiGG's MetaCyc link"
        else:
            bl = {v for db, v in refs.get(c, []) if db == "BIGG"}
            if bl:
                cand, route = bl, "EcoCyc's BiGG link"
            else:
                for db, v in refs.get(c, []):
                    if db in _DB and by_ref.get((_DB[db], v)):
                        cand, route = by_ref[(_DB[db], v)], f"shared {db} id"
                        break
        if cand:
            link[c], how[c] = sorted(cand)[0], route
    return link, how


def _key(stoich: dict, met_link: dict):
    """A reaction's metabolites as (BiGG metabolite in its compartment, side), protons and water left out; None
    when one does not link."""
    out = set()
    for sp, coeff in stoich.items():
        m = _COMP.match(sp)
        base, comp = (m.group(1), m.group(2)) if m else (sp, "c")
        b = met_link.get(base)
        if b is None:
            return None
        if b in IGNORE or coeff == 0:
            continue
        out.add((f"{b}_{comp}", 1 if coeff > 0 else -1))
    return frozenset(out) or None


def match_reactions(reaction_stoich: dict, bigg_model: dict, met_link: dict) -> dict:
    """The model's reaction id -> [BiGG reaction id, direction]: +1 as BiGG writes it, -1 in reverse."""
    fwd = collections.defaultdict(list)
    for r in bigg_model["reactions"]:
        k = frozenset((m, 1 if c > 0 else -1) for m, c in r["metabolites"].items()
                      if m.rsplit("_", 1)[0] not in IGNORE and c != 0)
        if k:
            fwd[k].append(r["id"])
    out = {}
    for rid, st in reaction_stoich.items():
        k = _key(st, met_link)
        if k is None:
            continue
        rev = frozenset((m, -s) for m, s in k)
        hits = [[b, 1] for b in fwd.get(k, [])] + [[b, -1] for b in fwd.get(rev, [])]
        if hits:
            out[rid] = sorted(hits)
    return out


def build(reaction_stoich: dict, bigg_model: dict, ecocyc_dir) -> dict:
    names, refs = _compounds(ecocyc_dir)
    species = {sp for st in reaction_stoich.values() for sp in st}
    met_link, how = link_metabolites(species, bigg_model, names, refs)
    rx = match_reactions(reaction_stoich, bigg_model, met_link)
    return {"made": datetime.date.today().isoformat(), "bigg_model": bigg_model.get("id"),
            "metabolites": met_link, "reactions": rx,
            "routes": dict(collections.Counter(how.values())),
            "n_reactions": len(reaction_stoich), "n_matched": len(rx)}


def load() -> "dict | None":
    return json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", required=True, help="the model build folder (simData.cPickle)")
    ap.add_argument("--bigg-model", required=True, help="a BiGG model's JSON (iML1515.json)")
    ap.add_argument("--ecocyc-dir", required=True, help="an EcoCyc release's data folder (compounds.dat)")
    a = ap.parse_args(argv)
    from viva_wholecell_explorer_builders.v2ecoli.simdata import load_sim_data
    sd = load_sim_data(Path(a.cache) / "simData.cPickle")
    rs = sd.process.metabolism.reaction_stoich
    rs = {rid: {str(sp): float(c) for sp, c in rs[rid].items()} for rid in rs}
    out = build(rs, json.loads(Path(a.bigg_model).read_text(encoding="utf-8")), a.ecocyc_dir)
    OUT.write_text(json.dumps(out, indent=0, sort_keys=True) + "\n", encoding="utf-8")
    print(f"{out['n_matched']} of {out['n_reactions']} reactions matched to {out['bigg_model']}; "
          f"metabolites linked by: {out['routes']} -> {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
