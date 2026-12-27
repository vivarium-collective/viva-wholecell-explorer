"""The name index of a v2ecoli model: every molecule, its names, kinds and reactions.

Sources, all read inside the model's checkout:

* ``simData.cPickle`` -- the bulk id list, common names and synonyms, molecule kinds, reaction
  participation and the medium exchange map;
* ``initial_state.json`` -- initial counts, and the unique-molecule types;
* the flat files ``genes.tsv`` / ``rnas.tsv`` / ``metabolites.tsv`` / ``proteins.tsv`` -- gene
  symbols and ids, and names that exist in EcoCyc but not in the model.

The viewer searches the result (viva_wholecell_explorer.name_index.NameIndex).
"""
from __future__ import annotations

import collections
import json
import math
from pathlib import Path

import numpy as np

from viva_wholecell_explorer_builders.v2ecoli.names import (  # noqa: F401
    COMPARTMENTS, ECOCYC_URL, INDEX_VERSION, UNIQUE_MOLECULES, base_of, clean, compartment_of,
    ecocyc_ref, not_in_ecocyc, short_label)
from viva_wholecell_explorer_builders.v2ecoli.simdata import default_flat_dir, file_sha256, load_sim_data

def _read_tsv(path: Path) -> list[dict]:
    rows = [line.rstrip("\n").split("\t") for line in open(path, encoding="utf-8") if not line.startswith("#")]
    header = [h.strip('"') for h in rows[0]]
    return [dict(zip(header, r)) for r in rows[1:]]


def _json_list(s) -> list:
    try:
        v = json.loads(s)
    except (TypeError, ValueError):
        return []
    return v if isinstance(v, list) else []


def _unstring(s) -> str:
    """A table cell's text; "" for an empty one, which the tables also write ``null``."""
    s = (s or "").strip().strip('"')
    return "" if s == "null" else s




def _decode_structured(blob) -> list:
    """Rows of a ``{"__numpy_structured__": ...}`` blob from initial_state.json."""
    return blob.get("data", []) if isinstance(blob, dict) else []


def _unique_counts(unique_state: dict) -> dict[str, int]:
    counts = {}
    for name, blob in unique_state.items():
        arr = blob.get("array", blob) if isinstance(blob, dict) else blob
        if not isinstance(arr, dict):
            continue
        fields = [f[0] for f in arr.get("dtype", [])]
        rows = arr.get("data", [])
        if "_entryState" in fields:
            i = fields.index("_entryState")
            counts[name] = int(sum(1 for r in rows if r[i]))
        else:
            counts[name] = len(rows)
    return counts


def build_name_index(cache_dir, flat_dir=None) -> dict:
    """Build the index from a ParCa cache directory (``simData.cPickle`` +
    ``initial_state.json``) and the vEcoli flat files."""
    cache_dir = Path(cache_dir)
    flat_dir = Path(flat_dir) if flat_dir else default_flat_dir()
    sim_data_path = cache_dir / "simData.cPickle"
    sd = load_sim_data(sim_data_path)
    # the cell's starting state, where the model build keeps one (v2ecoli's caches do; vEcoli makes it
    # when a run starts): starting counts are then unknown, and the unique types come from sim_data
    init_path = cache_dir / "initial_state.json"
    init = json.loads(init_path.read_text(encoding="utf-8")) if init_path.exists() else None

    bulk_ids = [str(i) for i in sd.internal_state.bulk_molecules.bulk_data["id"]]
    counts0 = {str(r[0]): int(r[1]) for r in _decode_structured(init.get("bulk", {}))} if init else {}

    names = dict(sd.common_names._common_names)
    # some "names" are curation notes copied from an input file ("Reaction
    # required to produce 1CS TF ..."); they are not names, so fall back to the id
    for k, v in list(names.items()):
        if str(v).lower().startswith(("reaction required", "removed ", "added to ")):
            names[k] = None
    syns = sd.common_names._synonyms

    # ---- kinds -------------------------------------------------------------
    def bases(seq):
        return {base_of(str(x)) for x in seq}

    proc = sd.process
    monomers = bases(proc.translation.monomer_data["id"])
    tus = bases(proc.transcription.rna_data["id"])
    cistrons = bases(proc.transcription.cistron_data["id"])
    # Equilibrium "complexes" are the products of its reactions -- but a reaction
    # with several products is not complex formation (DNAA-INTRINSIC-HYDROLYSIS-
    # RXN makes DnaA-ADP + Pi + H+), so only single-product reactions count;
    # otherwise phosphate and H+ would be labelled complexes.
    eq_S = proc.equilibrium.stoich_matrix()
    eq_S = eq_S.toarray() if hasattr(eq_S, "toarray") else np.asarray(eq_S)
    eq_names = [str(x) for x in proc.equilibrium.molecule_names]
    eq_complexes = {base_of(eq_names[int(np.flatnonzero(col > 0)[0])])
                    for col in eq_S.T if int((col > 0).sum()) == 1}
    complexes = (bases(proc.complexation.ids_complexes)
                 | eq_complexes
                 | bases(proc.two_component_system.complex_to_monomer.keys()))
    flat_metabolites = {_unstring(r["id"]): r for r in _read_tsv(flat_dir / "metabolites.tsv")}
    if (flat_dir / "metabolites_added.tsv").exists():
        for r in _read_tsv(flat_dir / "metabolites_added.tsv"):
            flat_metabolites.setdefault(_unstring(r["id"]), r)
    modified = {_unstring(r["id"]) for r in _read_tsv(flat_dir / "modified_proteins.tsv")}
    rna_rows = {_unstring(r["id"]): r for r in _read_tsv(flat_dir / "rnas.tsv")}

    def kind_of(b):
        if b in monomers:
            return "protein"
        if b in modified:
            return "modified protein"
        if b in complexes or "CPLX" in b:
            return "complex"
        if b in tus or b in cistrons:
            rtype = _unstring(rna_rows.get(b, {}).get("type", ""))
            if b in tus and b not in cistrons:
                return "transcription unit"
            return {"mRNA": "mRNA", "tRNA": "tRNA", "rRNA": "rRNA"}.get(rtype, "RNA")
        if b in flat_metabolites:
            return "metabolite"
        if b.startswith("charged-") and b.endswith("-tRNA"):
            return "charged tRNA"
        return "other"

    # ---- reactions ---------------------------------------------------------
    # Metabolic reaction ids come in forward / "<id> (reverse)" pairs; merge each
    # pair into one reversible reaction. Ids that instantiate a generic EcoCyc
    # reaction for particular substrates stay separate, with the generic id kept
    # as ``base``.
    met = proc.metabolism
    to_base = met.reaction_id_to_base_reaction_id
    reactions: dict[str, dict] = {}
    for rid, stoich in met.reaction_stoich.items():
        is_rev = rid.endswith(" (reverse)")
        fid = rid[: -len(" (reverse)")] if is_rev else rid
        r = reactions.setdefault(fid, {
            "type": "metabolic", "stoich": None, "reversible": False,
            "catalysts": [], "base": to_base.get(fid, to_base.get(rid)),
        })
        if is_rev:
            r["reversible"] = True
            if r["stoich"] is None:
                # Provisional: if no forward id ever appears, the model runs this
                # reaction ONLY in its "(reverse)" direction (e.g. pyruvate kinase,
                # PEP + ADP -> pyruvate + ATP), so keep that stoichiometry as is.
                r["stoich"] = {k: float(v) for k, v in stoich.items()}
                r["_from_reverse"] = True
        else:
            if r.get("_from_reverse"):
                r["reversible"] = True
            r["stoich"] = {k: float(v) for k, v in stoich.items()}
            r.pop("_from_reverse", None)
        for c in met.reaction_catalysts.get(rid, []):
            if c not in r["catalysts"]:
                r["catalysts"].append(c)
    for r in reactions.values():
        if r.pop("_from_reverse", None):
            r["reversible"] = False     # only the reverse direction exists in the model
    # the model's own transport list (ParCa _build_transport_reactions: the same
    # metabolite as a substrate and a product, in different compartments)
    tr = getattr(met, "transport_reactions", None)
    if tr is not None:
        tr = {str(x)[: -len(" (reverse)")] if str(x).endswith(" (reverse)") else str(x) for x in tr}
        for fid, r in reactions.items():
            r["transport"] = fid in tr

    def add_matrix(kind, rxn_ids, mol_names, S, reversible):
        S = np.asarray(S)
        for j, rid in enumerate(rxn_ids):
            col = S[:, j]
            reactions[str(rid)] = {
                "type": kind, "base": None, "reversible": reversible, "catalysts": [],
                "stoich": {str(mol_names[i]): float(col[i]) for i in np.nonzero(col)[0]},
            }

    add_matrix("complexation", proc.complexation.ids_reactions,
               proc.complexation.molecule_names, proc.complexation.stoich_matrix(), False)
    add_matrix("equilibrium", proc.equilibrium.rxn_ids,
               proc.equilibrium.molecule_names, proc.equilibrium.stoich_matrix(), True)
    add_matrix("two_component", proc.two_component_system.rxn_ids,
               proc.two_component_system.molecule_names,
               proc.two_component_system.stoich_matrix(), False)

    n_rxn = collections.Counter()
    n_cat = collections.Counter()
    for r in reactions.values():
        for b in {base_of(sp) for sp in r["stoich"]}:
            n_rxn[b] += 1
        for b in {base_of(c) for c in r["catalysts"]}:
            n_cat[b] += 1

    # The medium of the cache's condition (basal -> "minimal"): which molecules
    # are actually present in it, and at what concentration (mM).
    ext = sd.external_state
    media_id = sd.conditions.get(sd.condition, {}).get("nutrients", "minimal")
    media = ext.saved_media.get(media_id, {})
    medium_conc = {}
    for env_id, conc in media.items():
        species = ext.env_to_exchange_map.get(env_id)
        if species and float(conc) > 0:
            medium_conc[base_of(species)] = float(conc)
    exchangeable = {base_of(v) for v in ext.env_to_exchange_map.values()}
    # the species metabolism trades with the medium (mostly [p]; ammonium is [c])
    exchange_species = collections.defaultdict(list)
    for v in sorted(set(ext.env_to_exchange_map.values())):
        exchange_species[base_of(v)].append(v)

    # ---- gene symbols -> RNA and protein ids -------------------------------
    rna_to_monomers = {k: _json_list(r.get("monomer_ids")) for k, r in rna_rows.items()}
    gene_texts = collections.defaultdict(list)
    gene_symbol = {}
    gene_frame = {}
    for g in _read_tsv(flat_dir / "genes.tsv"):
        aliases = [_unstring(g.get("symbol"))] + _json_list(g.get("synonyms"))
        aliases = [a for a in aliases if a]
        for rna in _json_list(g.get("rna_ids")):
            for target in [rna] + rna_to_monomers.get(rna, []):
                gene_texts[target].extend(aliases)
                if aliases:
                    gene_symbol.setdefault(target, aliases[0])
                gene_frame.setdefault(target, _unstring(g.get("id")))

    # ---- ids vEcoli added on top of EcoCyc ------------------------------------
    added_ids: set = set()
    added_rxns: set = set()
    for fname in ("metabolites_added.tsv", "transcription_units_added.tsv"):
        if (flat_dir / fname).exists():
            added_ids |= {_unstring(r["id"]) for r in _read_tsv(flat_dir / fname)}
    for fname in ("complexation_reactions_added.tsv", "equilibrium_reactions_added.tsv"):
        if (flat_dir / fname).exists():
            for r in _read_tsv(flat_dir / fname):
                try:
                    st = json.loads(r.get("stoichiometry") or "{}")
                except ValueError:
                    st = {}
                added_ids |= {base_of(k) for k, v in st.items() if v > 0}
    if (flat_dir / "metabolic_reactions_added.tsv").exists():
        added_rxns = {_unstring(r["id"]) for r in _read_tsv(flat_dir / "metabolic_reactions_added.tsv")}
    # ids not in the current EcoCyc release (ecocyc_release.py's list): named, not linked
    from viva_wholecell_explorer_builders.v2ecoli.ecocyc_release import missing_set
    missing, release = missing_set()
    # the model's own bookkeeping pools: no EcoCyc object to link
    constructs: set = set()
    for group in ("polymerized_ntps", "polymerized_dntps", "polymerized_amino_acids", "polymerized_subunits"):
        constructs |= {base_of(str(x)) for x in (getattr(sd.molecule_groups, group, None) or [])}
    full_chromosome = getattr(sd.molecule_ids, "full_chromosome", None)
    if full_chromosome:
        constructs.add(base_of(str(full_chromosome)))
    # phosphorylated two-component forms the model makes -> the form each starts from
    unphosphorylated: dict = {}
    if (flat_dir / "two_component_systems.tsv").exists():
        for r in _read_tsv(flat_dir / "two_component_systems.tsv"):
            try:
                m = json.loads(r.get("molecules") or "{}")
            except ValueError:
                continue
            for key, val in m.items():
                if key.startswith("PHOSPHO-") and m.get(key[len("PHOSPHO-"):]):
                    unphosphorylated[val] = m[key[len("PHOSPHO-"):]]
    for r in reactions.values():
        if r["type"] == "metabolic":
            base = r.get("base")
            if base in added_rxns:
                r["ecocyc"] = {"id": None, "url": None, "note": "Added by vEcoli; may not exist in EcoCyc."}
            elif base in missing:
                r["ecocyc"] = {"id": base, "url": None, "note": not_in_ecocyc(release)}
            elif base:
                r["ecocyc"] = {"id": base, "url": ECOCYC_URL.format(base), "note": None}
        else:
            r["ecocyc"] = {"id": None, "url": None,
                           "note": "A model reaction id; see the complex it forms."}

    # ---- transcription units: the genes (cistrons) each one carries ---------
    tu_carries: dict = collections.defaultdict(list)
    try:
        tr = sd.process.transcription
        rna = tr.rna_data.fullArray() if hasattr(tr.rna_data, "fullArray") else tr.rna_data
        cis = tr.cistron_data.fullArray() if hasattr(tr.cistron_data, "fullArray") else tr.cistron_data
        M = tr.cistron_tu_mapping_matrix.tocsc()
        for u, tu_id in enumerate(rna["id"]):
            for c in M[:, u].nonzero()[0]:
                cid = str(cis["id"][c])
                tu_carries[base_of(str(tu_id))].append(("cistron", cid))
                for a in gene_texts.get(cid, [])[:1]:
                    tu_carries[base_of(str(tu_id))].append(("carries", a))
    except Exception:            # an old sim_data without the mapping: no extra texts
        tu_carries = {}

    # ---- model species ----------------------------------------------------
    by_base = collections.defaultdict(list)
    for sid in bulk_ids:
        by_base[base_of(sid)].append(sid)

    entries: dict[str, dict] = {}
    for b, sids in by_base.items():
        name = clean(names.get(b) or b)
        texts = [("id", b), ("name", names.get(b) or b)]
        short = clean(short_label(name, gene_symbol.get(b), syns.get(b, [])))   # synonyms carry EcoCyc markup
        texts += [("synonym", s) for s in syns.get(b, []) if s and s != b]
        texts += [("gene", a) for a in dict.fromkeys(gene_texts.get(b, []))]
        texts += [t for t in dict.fromkeys(tu_carries.get(b, ())) if t[1] != b]
        comps = [{
            "tag": compartment_of(s),
            "label": COMPARTMENTS.get(compartment_of(s), compartment_of(s)),
            "species": s,
            "count": counts0.get(s, 0) if init else None,       # unknown without a starting state
        } for s in sids]
        kind = kind_of(b)
        gid = gene_frame.get(b)
        entries[b] = {
            "name": name,
            "short": short,
            "kind": kind,
            "ecocyc": ecocyc_ref(b, kind, added_ids, constructs=constructs, unphosphorylated=unphosphorylated,
                                 missing=missing, release=release),
            "gene": ({"id": gid, "symbol": gene_symbol.get(b), "url": None if gid in missing else ECOCYC_URL.format(gid)}
                     if gid else None),
            "in_model": True,
            "in_medium": b in medium_conc,
            # an unlimited medium component is stored as inf; JSON has no infinity,
            # so it is said explicitly (an inf here blanked the molecule's page)
            "medium_mM": (medium_conc.get(b) if b in medium_conc and math.isfinite(medium_conc[b]) else None),
            "medium_unlimited": bool(b in medium_conc and not math.isfinite(medium_conc[b])),
            "exchangeable": b in exchangeable,
            "exchange_species": exchange_species.get(b, []),
            "n_reactions": int(n_rxn[b]),
            "n_catalyzed": int(n_cat[b]),
            "total_count": int(sum(c["count"] for c in comps)) if init else None,
            "compartments": comps,
            "texts": texts,
        }

    # ---- unique molecules -------------------------------------------------
    if init:
        ucounts = _unique_counts(init.get("unique", {}))
    else:                               # no starting state: the types the model defines, counts unknown
        defs = getattr(getattr(sd.internal_state, "unique_molecule", None), "unique_molecule_definitions", None) or {}
        ucounts = {str(k): None for k in defs}
    for utype, n in ucounts.items():
        label, extra = UNIQUE_MOLECULES.get(utype, (utype.replace("_", " "), []))
        entries[f"unique:{utype}"] = {
            "name": label,
            "kind": "unique molecule",
            "ecocyc": ecocyc_ref(utype, "unique molecule", set()),
            "gene": None,
            "in_model": True,
            "in_medium": False,
            "medium_mM": None,
            "exchangeable": False,
            "n_reactions": 0,
            "n_catalyzed": 0,
            "total_count": int(n) if n is not None else None,
            "compartments": [],
            "texts": [("id", utype), ("name", label)] + [("synonym", s) for s in extra],
        }

    # ---- known to EcoCyc, absent from the model ---------------------------
    def add_absent(eid, name, synonyms, kind):
        if eid in entries or not eid:
            return
        entries[eid] = {
            "name": clean(name or eid),
            "kind": kind,
            "ecocyc": ecocyc_ref(eid, kind, set(), missing=missing, release=release),
            "gene": None,
            "in_model": False,
            "in_medium": False,
            "medium_mM": None,
            "exchangeable": False,
            "n_reactions": 0,
            "n_catalyzed": 0,
            "total_count": 0,
            "compartments": [],
            "texts": [("id", eid), ("name", name or eid)]
                     + [("synonym", s) for s in synonyms if s],
        }

    for mid, r in flat_metabolites.items():
        add_absent(mid, _unstring(r.get("common_name")), _json_list(r.get("synonyms")), "metabolite")
    for r in _read_tsv(flat_dir / "proteins.tsv"):
        add_absent(_unstring(r["id"]), _unstring(r.get("common_name")),
                   _json_list(r.get("synonyms")), "protein")

    # each metabolite's chemical formula, as the model's metabolite table gives it (what the metabolic network's
    # drawing pairs a reaction's substrates and products by)
    for b, e in entries.items():
        if e.get("kind") == "metabolite" and b in flat_metabolites:
            f = _unstring(flat_metabolites[b].get("chemical_formula"))
            if f:
                e["formula"] = f

    meta = {
        "index_version": INDEX_VERSION,
        "cache_dir": str(cache_dir.resolve()),
        "sim_data_sha256": file_sha256(sim_data_path),
        "flat_dir": str(flat_dir),
        "n_species": len(bulk_ids),
        "n_entries": len(entries),
        "condition": sd.condition,
        "media_id": media_id,
        "compartments": COMPARTMENTS,
    }
    meta["n_reactions"] = len(reactions)
    return {"entries": entries, "meta": meta, "reactions": reactions}


def build(cache_dir, repo_root=None, ref="main", flat_dir=None) -> dict:
    view = build_name_index(Path(cache_dir), flat_dir=flat_dir)
    # what a reaction page checks compartments against: ParCa's two-component systems (every
    # LIGAND goes to the periplasm) and the line of ParCa that does it
    from viva_wholecell_explorer_builders.v2ecoli import provenance
    try:
        src = provenance.Sources()
        view["meta"]["two_component_systems"] = [
            {"hk": (r.get("molecules") or {}).get("HK"), "ligand": (r.get("molecules") or {}).get("LIGAND"),
             "source": src.ref("two_component_systems", r["_line"])}
            for r in src.table("two_component_systems")]
    except Exception:                     # sources unavailable: no ligand rule, the generic checks still run
        view["meta"]["two_component_systems"] = []
    view["meta"]["ligand_rule_ref"] = provenance.code_ref(
        "v2ecoli/processes/parca/reconstruction/ecoli/dataclasses/process/equilibrium.py",
        "Assume 2CS ligands are in periplasm")
    return view
