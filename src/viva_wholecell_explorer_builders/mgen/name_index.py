"""The name index of a viva-mgen model: every molecule, its names, kinds and reactions.

Sources, all read through viva-mgen's own loaders (``viva_mgen.kb``) from the datasets folder the
Explorer is given as the model build:

* ``ips189.sbml.xml`` -- the iPS189 metabolic network: metabolites (names, compartments) and reactions
  (stoichiometry, reversibility, the genes whose proteins catalyse them);
* ``genes.csv`` / ``karr_gene_expression.csv`` -- every gene: symbol, name, its RNA's type, and so the
  RNA and (for an mRNA) the protein it makes;
* ``karr_complexes.json`` -- the complexes and the subunits each is made of;
* the cell at birth (``viva_mgen.expression_defaults.birth_proteome``) -- protein counts.

Ids follow Karr's knowledge base: an RNA carries its gene's id (``MG_001``, ``MGrrnA16S``), a protein
``<gene>_MONOMER``. viva-mgen keeps metabolites as a few pooled stores, not per-molecule counts, so a
metabolite's count is not given.
"""
from __future__ import annotations

import csv
from pathlib import Path

INDEX_VERSION = 3
COMPARTMENTS = {"c": "cytoplasm", "e": "extracellular"}
RNA_KIND = {"mRNA": "mRNA", "rRNA": "rRNA", "tRNA": "tRNA"}       # any other RNA type is "RNA"


def _ref(id_: str) -> dict:
    """No database link yet: viva-mgen's ids are Karr's, which no public database page uses as is."""
    return {"id": id_, "url": None, "note": None}


def _species(met_id: str) -> tuple[str, str]:
    """(base id, compartment tag) of an iPS189 metabolite id (``ac_e`` -> ``ac``, ``e``)."""
    base, _, comp = met_id.rpartition("_")
    return (base, comp) if base and comp in COMPARTMENTS else (met_id, "c")


def _gene_key(gid: str) -> str:
    """A locus tag as the SBML writes it (``MG005``) or the gene list does (``MG_005``), compared."""
    return gid.replace("_", "").upper()


def _expression(path: Path) -> dict:
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["gene_id"]: r for r in csv.DictReader(fh)}


def build(cache_dir, repo_root=None, ref=None, **_opts) -> dict:
    from viva_mgen import kb
    from viva_mgen.expression_defaults import birth_proteome

    data = Path(cache_dir)
    model = kb.load_metabolic_model(str(data / "ips189.sbml.xml"))
    genes = list(kb.load_genes())
    expr = _expression(data / "karr_gene_expression.csv")
    cplx = kb.load_karr_complexes()
    birth = birth_proteome()

    entries: dict = {}
    reactions: dict = {}

    def add(eid, name, kind, *, short=None, gene=None, comps=("c",), counts=None, texts=()):
        entries[eid] = {
            "name": name or eid, "short": short or name or eid, "kind": kind, "ecocyc": _ref(eid),
            "gene": gene, "in_model": True, "in_medium": False, "medium_mM": None,
            "medium_unlimited": False, "exchangeable": False, "exchange_species": [],
            "n_reactions": 0, "n_catalyzed": 0,
            "total_count": None if counts is None else round(sum(counts.values())),
            "compartments": [{"tag": c, "label": COMPARTMENTS.get(c, c), "species": f"{eid}[{c}]",
                              "count": None if counts is None else round(counts.get(c, 0))} for c in comps],
            "texts": [["id", eid]] + ([["name", name]] if name else []) + [list(t) for t in texts if t[1]],
        }

    # genes -> their RNA and, for an mRNA, the protein it makes
    by_key = {}
    for g in genes:
        gid, sym, name = g["gene_id"], g.get("symbol") or "", g.get("name") or ""
        by_key[_gene_key(gid)] = gid
        rtype = (expr.get(gid) or {}).get("rna_type") or "mRNA"
        gene = {"id": gid, "symbol": sym or None, "url": None}
        label = sym or gid
        add(gid, f"{label} {rtype}" if rtype in ("mRNA", "tRNA", "rRNA") else (name or gid),
            RNA_KIND.get(rtype, "RNA"), short=label, gene=gene,
            texts=[("gene", sym), ("synonym", name)])
        if rtype == "mRNA":
            n = birth.get(sym) if sym else None
            n = birth.get(gid) if n is None else n
            add(f"{gid}_MONOMER", name or label, "protein", short=(sym[:1].upper() + sym[1:]) if sym else gid, gene=gene,
                counts=None if n is None else {"c": n}, texts=[("gene", sym), ("synonym", gid)])

    _kept_under_other_names(genes, expr, birth, add, entries)

    # complexes, and the reaction that forms each
    flat = dict(cplx.get("monomer_only_complexes") or {})
    flat.update(cplx.get("rna_or_subcomplex_complexes") or {})
    flat.update(cplx.get("ribosome") or {})
    for cid, parts in flat.items():
        if set(parts) <= {"monomers", "complexs", "rnas"}:
            subunits = {**parts.get("monomers", {}), **parts.get("complexs", {}), **parts.get("rnas", {})}
        else:
            subunits = dict(parts)
        add(cid, cid.replace("_", " ").lower(), "complex", short=cid)
        stoich = {f"{s}[c]": -float(n) for s, n in subunits.items()}
        stoich[f"{cid}[c]"] = 1.0
        reactions[f"{cid}_RXN"] = {"type": "complexation", "stoich": stoich, "reversible": False,
                                   "catalysts": [], "base": f"{cid}_RXN", "transport": False,
                                   "ecocyc": _ref(f"{cid}_RXN")}

    # the metabolic network
    for m in model.metabolites:
        base, comp = _species(m.id)
        if base in entries:
            if comp not in [c["tag"] for c in entries[base]["compartments"]]:
                entries[base]["compartments"].append(
                    {"tag": comp, "label": COMPARTMENTS.get(comp, comp), "species": f"{base}[{comp}]", "count": None})
            continue
        add(base, m.name, "metabolite", comps=(comp,), texts=[("synonym", m.formula and f"formula {m.formula}")])
        if m.formula:
            entries[base]["formula"] = m.formula           # the network's drawing pairs metabolites by it
    for r in model.reactions:
        stoich = {}
        for m, coeff in r.metabolites.items():
            base, comp = _species(m.id)
            stoich[f"{base}[{comp}]"] = float(coeff)
        catalysts = [f"{by_key[_gene_key(g.id)]}_MONOMER[c]" for g in r.genes
                     if _gene_key(g.id) in by_key and f"{by_key[_gene_key(g.id)]}_MONOMER" in entries]
        comps = {s.rsplit("[", 1)[1] for s in stoich}
        reactions[r.id] = {"type": "metabolic", "stoich": stoich, "reversible": bool(r.reversibility),
                           "catalysts": catalysts, "base": r.id, "transport": len(comps) > 1,
                           "ecocyc": _ref(r.id), "name": r.name}

    # how many reactions each molecule takes part in / catalyses
    for r in reactions.values():
        for b in {s.rsplit("[", 1)[0] for s in r["stoich"]}:
            if b in entries:
                entries[b]["n_reactions"] += 1
        for b in {c.rsplit("[", 1)[0] for c in r["catalysts"]}:
            if b in entries:
                entries[b]["n_catalyzed"] += 1

    # what each complex is made of besides proteins and RNAs: the small molecules Karr's reconstruction lists
    # for it (viva-mgen's structural/data/mgen_proteins.csv, "biosynthesis": DnaA-ATP is "ATP + MG_469_MONOMER"),
    # mapped onto the model's own metabolites. Reactants and products are listed together there, unsigned, so
    # they are kept as the complex's components (what tells DnaA-ATP from DnaA-ADP), not written into its
    # formation reaction; one the model has no metabolite for is left out.
    for cid, comps in _complex_components(entries).items():
        entries[cid]["components"] = comps

    from viva_wholecell_explorer_builders.mgen import build_sha256
    return {
        "version": INDEX_VERSION,
        "entries": entries,
        "reactions": reactions,
        "meta": {"index_version": INDEX_VERSION, "cache_dir": str(data), "sim_data_sha256": build_sha256(data),
                 "flat_dir": str(data), "n_species": sum(len(e["compartments"]) for e in entries.values()),
                 "n_entries": len(entries), "condition": None, "media_id": None,
                 "compartments": COMPARTMENTS, "n_reactions": len(reactions),
                 "two_component_systems": [], "ligand_rule_ref": None},
    }


def _kept_under_other_names(genes, expr, birth, add, entries) -> None:
    """A page for each protein amount viva-mgen keeps that is no single gene's own: ``kept_as`` says why, and names
    the genes concerned. Its cell holds one amount per key of its panel (``expression_defaults``), a gene's symbol or
    its id: a symbol several genes have is one amount for all of them; a key it adds to the panel by hand that no
    gene's symbol is written as is an amount beside the gene's own; and genes whose RNA is not an mRNA get a protein
    at birth too (``birth_proteome``). Nothing is divided among the genes, or added to them."""
    by_symbol: dict = {}
    for g in genes:
        by_symbol.setdefault((g.get("symbol") or "").strip(), []).append(g["gene_id"])
    ids = {g["gene_id"] for g in genes}
    alike: dict = {}                             # a key written otherwise in the gene list ("hmw2", "groEL, groL")
    for sym, gids in by_symbol.items():
        for name in sym.split(","):
            alike.setdefault(name.strip().lower(), []).extend(gids)

    def page(name, n, why, about):
        add(f"{name}_MONOMER", f"{name} (amount the model keeps under this name)", "protein", short=name,
            counts={"c": n}, texts=[("synonym", name)])
        entries[f"{name}_MONOMER"]["kept_as"] = {"why": why, "genes": about}
        for gid in about:
            own = entries.get(f"{gid}_MONOMER") if f"{gid}_MONOMER" != f"{name}_MONOMER" else None
            for e in (own, entries.get(gid)):
                if e is not None:
                    e.setdefault("see_kept", []).append(f"{name}_MONOMER")

    for key, n in birth.items():
        mine = by_symbol.get(key) or []
        if key in ids or len(mine) == 1:
            gid = key if key in ids else mine[0]
            rtype = (expr.get(gid) or {}).get("rna_type") or "mRNA"
            if rtype != "mRNA" and n:
                page(gid, n, f"The gene list has {gid} as {rtype}, which makes no protein, but the model keeps a protein amount for it.", [gid])
        elif mine:
            page(key, n, f"{len(mine)} genes have the symbol {key}, and the model keeps one amount for all of them.", mine)
        else:
            near = alike.get(key.lower()) or []
            listed = "; ".join(f"{g}'s as \"{(next(x for x in genes if x['gene_id'] == g)).get('symbol')}\"" for g in near)
            page(key, n, f"The model keeps this amount under the name {key}, which is no gene's symbol in its gene list"
                 + (f" (the list writes {listed}). That gene has an amount of its own, kept apart from this one." if near else "."), near)


def _complex_components(entries: dict) -> dict:
    """complex -> [[metabolite entry, count], ...] from Karr's biosynthesis column (see build)."""
    import re
    try:
        import viva_mgen
        path = Path(viva_mgen.__file__).resolve().parent / "structural" / "data" / "mgen_proteins.csv"
        rows = list(csv.DictReader(open(path, encoding="utf-8")))
    except (ImportError, OSError):
        return {}
    mets = {k.lower(): k for k, e in entries.items() if e.get("kind") == "metabolite"}
    out = {}
    for r in rows:
        cid = r.get("prot_id")
        if r.get("kind") != "complex" or entries.get(cid, {}).get("kind") != "complex":
            continue
        comps = []
        for n, comp in re.findall(r"\(([\d.]+)\)([A-Za-z0-9_\-]+)", r.get("biosynthesis") or ""):
            m = mets.get(comp.lower())
            if m and entries.get(comp, {}).get("kind") not in ("protein", "complex", "mRNA", "RNA", "tRNA", "rRNA"):
                comps.append([m, float(n)])
        if comps:
            out[cid] = comps
    return out
