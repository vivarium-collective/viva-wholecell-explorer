"""Facts of a v2ecoli model the viewer reads alongside a run: what the model's lists are made of.

Each list a listener writes is indexed by one of the model's lists; the viewer needs those lists
(and the model's sizes) to say what a column's entries are. Read from ``simData`` here, inside the
model's checkout, so the viewer never loads the model:

* ``replichores``: the two replichore lengths (where the terminus is);
* ``genome``: where on the genome the origin and the terminus are, the genome's length (``_genome``), and the genes
  on it that the model leaves out (``_other_genes``);
* ``ids``: the order of growth_limits', rna_maturation's, complexation's, equilibrium's and
  fba_results' lists; ``trna_aa``: which amino acid each tRNA carries;
* ``sizes``: how many of each entity the model has;
* ``equilibrium``: each reaction's product, its place in equilibrium_listener.reaction_rates, and
  the reactions sharing that product;
* ``two_component``: the two-component systems, each its response regulator and the sensor kinases
  that pass it their phosphate, with the two forms the model keeps of each protein;
* ``rna_roles``: each transcription unit's type and the mature RNAs made from it; each gene's
  place, length, direction and kind;
* ``protein_parts``: how many of each amino acid one copy of each protein is made of, and the water;
* ``metabolite_groups``: amino acids, nucleotides, polyamines, lipids, homeostatic, exchanged;
* ``unique_pools``: unique molecules a listener sorts into pools (DnaA boxes, by where they sit),
  with the pools' names, the column and what to say about them;
* ``metabolism``: the reaction stoichiometry (fba_results.reaction_fluxes is in its sorted order),
  the exchange molecules, and the homeostatic targets in each medium.
"""
from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

import numpy as np

from viva_wholecell_explorer_builders.v2ecoli.names import ECOCYC_URL
from viva_wholecell_explorer_builders.v2ecoli.simdata import default_flat_dir, load_sim_data


def _base(x) -> str:
    return str(x).rsplit("[", 1)[0]


def _genome(sd) -> dict:
    """What turns a place as the model holds it (bp from the origin, negative counter-clockwise) into the genome's own
    numbering (1 to ``length``): ``origin`` + place, and ``before`` more for a negative place. The model moves those one
    closer to the origin when it makes them (``Replication._get_relative_coordinates``)."""
    r = sd.process.replication
    return {"origin": int(r.oric_coordinate), "length": int(r.genome_length), "before": -1, "sites": _sites(sd),
            "other_genes": (others := _other_genes(sd)), "gene_pages": _gene_pages(sd, others)}


def _site_tables() -> list:
    """The model's tables of DNA sites, the one it reads first first: its own (``flat_overrides``), then vEcoli's."""
    out = []
    spec = importlib.util.find_spec("v2ecoli")
    for root in (spec.submodule_search_locations or []) if spec else []:
        out.append(Path(root) / "processes" / "parca" / "reconstruction" / "ecoli" / "flat_overrides" / "dna_sites.tsv")
    try:
        out.append(default_flat_dir() / "dna_sites.tsv")
    except FileNotFoundError:
        pass
    return [p for p in out if p.exists()]


def _sites(sd, tables=None) -> dict:
    """The origin and the terminus: ``at``, the place the built model uses (the middle of the site), and ``from`` and
    ``to``, its two ends. The built model keeps only the middle, so the ends are read from the table it was built from,
    and only where their middle is the model's (``Replication._build_sites``): else they are left out."""
    r, ids = sd.process.replication, sd.molecule_ids
    out = {"origin": {"id": str(ids.oriC_site), "at": int(r.oric_coordinate)},
           "terminus": {"id": str(ids.terC_site), "at": int(r.terc_coordinate)}}
    for path in _site_tables() if tables is None else tables:
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))
        for site in out.values():
            row = next((x for x in rows if x.get("id") == site["id"]), None)
            try:
                a, b = int(row["left_end_pos"]), int(row["right_end_pos"])
            except (TypeError, KeyError, ValueError):
                continue
            if "from" not in site and round((a + b) / 2) == site["at"]:
                site.update({"from": a, "to": b})
    return out


#: the types of gene the model leaves out (its ``EXCLUDED_RNA_TYPES``), in words
LEFT_OUT = {"pseudo": "pseudogene", "phantom": "phantom gene"}


def _gene_pages(sd, others) -> dict:
    """Where a gene's own page in the linked database is: ``url`` with ``{}`` for its id, the genes that have none there
    (``missing``: the release's list, ecocyc_release.py) and what to say of them (``note``)."""
    from viva_wholecell_explorer_builders.v2ecoli.ecocyc_release import missing_set
    gone, release = missing_set()
    mine = {str(g) for g in sd.process.transcription.cistron_data["gene_id"]} | {g["id"] for g in others or []}
    return {"url": ECOCYC_URL, "missing": sorted(gone & mine), "note": f"Not in EcoCyc {release or ''}".strip() + "."}


def _gene_tables() -> list:
    """Folders with the model's input tables of genes and RNAs: the data package it reads, then vEcoli's."""
    out = []
    spec = importlib.util.find_spec("ecoli_sources")
    for root in (spec.submodule_search_locations or []) if spec else []:
        out.append(Path(root) / "data" / "flat")
    try:
        out.append(default_flat_dir())
    except FileNotFoundError:
        pass
    return [p for p in out if (p / "genes.tsv").exists() and (p / "rnas.tsv").exists()]


def _tsv(path) -> list:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def _other_genes(sd, tables=None) -> "list | None":
    """The genes with a place on the genome that the model does not simulate: ``id``, ``symbol``, ``from`` and ``to`` (its
    two ends in the genome's own numbering), ``forward`` and ``kind``. The built model does not keep them, so they are read
    from its input table, and only from one that puts every gene the model does simulate where the model has it. None when
    no table does (not known), never an empty list."""
    c, r = sd.process.transcription.cistron_data, sd.process.replication
    origin, n = int(r.oric_coordinate), int(r.genome_length)
    first = {str(g): ((origin + int(x) - (x < 0) - 1) % n + 1, bool(f))
             for g, x, f in zip(c["gene_id"], c["replication_coordinate"], c["is_forward"])}
    for folder in _gene_tables() if tables is None else tables:
        kinds = {x["id"]: x.get("type") for x in _tsv(folder / "rnas.tsv")}
        others, same = [], set()
        for x in _tsv(folder / "genes.tsv"):
            try:
                a, b = int(float(x["left_end_pos"])), int(float(x["right_end_pos"]))
            except (TypeError, ValueError):       # no place given
                continue
            forward = "+" in x["direction"]
            if x["id"] in first:
                if first[x["id"]] == (a if forward else b, forward):
                    same.add(x["id"])
                continue
            kind = next((kinds[i] for i in json.loads(x.get("rna_ids") or "[]") if kinds.get(i)), None)
            others.append({"id": x["id"], "symbol": x["symbol"] if x.get("symbol") not in (None, "", "null") else x["id"], "from": a, "to": b, "forward": forward,
                           "kind": LEFT_OUT.get(kind, kind)})
        if same == set(first):
            return others
    return None


def _ids_and_sizes(sd) -> dict:
    tx_ = sd.process.transcription
    S_eq = np.asarray(sd.process.equilibrium.stoich_matrix())
    made = np.any(S_eq > 0, axis=1)
    ids = {"amino acid": [str(x) for x in sd.molecule_groups.amino_acids],
           "tRNA": [str(x) for x in tx_.uncharged_trna_names],
           "NTP": ["ATP[c]", "CTP[c]", "GTP[c]", "UTP[c]"],
           "ppGpp": str(sd.molecule_ids.ppGpp),
           "amino acid importer": [str(x) for x in sd.process.metabolism.aa_importer_names],
           "amino acid exporter": [str(x) for x in sd.process.metabolism.aa_exporter_names],
           "unprocessed RNA": [str(x) for x in tx_.rna_data["id"][tx_.rna_data["is_unprocessed"]]],
           "mature RNA": [str(x) for x in tx_.mature_rna_data["id"]],
           "RNA maturation enzyme": [str(x) for x in tx_.rna_maturation_enzymes],
           "complexation reaction": [str(x) for x in sd.process.complexation.ids_reactions],
           "equilibrium product molecule": [str(x) for x in np.asarray(sd.process.equilibrium.molecule_names)[made]],
           "exchange (native)": [str(x) for x in sd.external_state.all_external_exchange_molecules]}
    tx, tl, met = sd.process.transcription, sd.process.translation, sd.process.metabolism
    rna, cis = tx.rna_data, tx.cistron_data
    sz = {"transcription unit": len(rna["id"]), "mRNA transcription unit": int(rna["is_mRNA"].sum()),
          "rRNA transcription unit": int(rna["is_rRNA"].sum()), "gene": len(cis["id"]),
          "mRNA gene": int(cis["is_mRNA"].sum()), "rRNA gene": int(cis["is_rRNA"].sum()),
          "protein": len(tl.monomer_data["id"]), "metabolic reaction": len(met.reaction_stoich),
          "exchange molecule": len(sd.external_state.all_external_exchange_molecules),
          "transcription factor": len(sd.process.transcription_regulation.tf_ids),
          "amino acid": len(sd.molecule_groups.amino_acids), "NTP": len(sd.molecule_groups.ntps),
          "tRNA": len(getattr(tx, "charged_trna_names", []) or []),
          "bulk molecule": len(sd.internal_state.bulk_molecules.bulk_data["id"]),
          "amino acid importer": len(met.aa_importer_names),
          "amino acid exporter": len(met.aa_exporter_names),
          "unprocessed RNA": int(rna["is_unprocessed"].sum()), "mature RNA": len(tx.mature_rna_data["id"]),
          "RNA maturation enzyme": len(tx.rna_maturation_enzymes),
          "complexation reaction": len(sd.process.complexation.ids_reactions),
          "equilibrium product molecule": int(made.sum())}
    for name, attr in (("kinetically constrained reaction", "kinetic_constraint_reactions"),
                       ("enzyme with kinetics", "kinetic_constraint_enzymes"),
                       ("homeostatic metabolite", "conc_dict")):
        try:
            sz[name] = len(getattr(met, attr))
        except Exception:                    # noqa: BLE001 -- that count is not known: left out
            pass
    return {"replichores": [int(x) for x in sd.process.replication.replichore_lengths],
            "ids": ids,
            "trna_aa": [int(i) for i in np.argmax(np.asarray(tx_.aa_from_trna), axis=0)],
            "sizes": {k: v for k, v in sz.items() if v}}


def _equilibrium(sd) -> dict:
    eq = sd.process.equilibrium
    S = np.asarray(eq.stoich_matrix())
    names = [str(x) for x in eq.molecule_names]
    rxns = [str(x) for x in eq.rxn_ids]
    rows = np.flatnonzero(np.any(S > 0, axis=1))          # the listener's order
    out = {}
    for j, rid in enumerate(rxns):
        p = int(np.flatnonzero(S[:, j] > 0)[0])
        out[rid] = {"product": names[p], "listener_index": int(np.flatnonzero(rows == p)[0]),
                    "shared_with": [rxns[i] for i in np.flatnonzero(S[p]) if i != j]}
    return {"n_listener": int(len(rows)), "reactions": out}


def _two_component(sd) -> dict:
    """The model's two-component systems, one per response regulator. ``proteins``, in the order the phosphate goes: each
    sensor kinase whose reactions make the regulator's phosphorylated form (with its ligand bound or not: the model keeps
    them apart), then the regulator; each with its two forms (``off``, ``on``: the model's own pairing,
    independent_to_dependent_molecules) and, for a ligand-bound sensor, the ligand (what the model's equilibrium reaction
    binds to it). ``name``: the protein's, from its gene's symbol (arcB: ArcB), None where it has not one gene.
    ``reactions``: the system's own, in the order the phosphate goes: each sensor's, then the regulator's alone. ``idle``: a sensor's ligand-bound form
    where no two-component reaction takes it (ArcB with oxygen, PhoQ with calcium, PhoR with phosphate): switched off."""
    t, eq = sd.process.two_component_system, sd.process.equilibrium
    S, names = np.asarray(t.stoich_matrix()), [str(x) for x in t.molecule_names]
    kind = dict(zip(names, (str(x) for x in t.molecule_types)))
    on_of = {str(a): str(b) for a, b in t.independent_to_dependent_molecules.items()}
    rxns = [str(x) for x in t.rxn_ids]
    has = {r: {names[i] for i in np.flatnonzero(S[:, j])} for j, r in enumerate(rxns)}
    symbol = {str(c): str(s) for c, s in zip(sd.process.replication.gene_data["cistron_id"],
                                             sd.process.replication.gene_data["symbol"])}
    mono = sd.process.translation.monomer_data
    gene = {str(m): symbol.get(str(c)) for m, c in zip(mono["id"], mono["cistron_id"])}
    S_eq, eq_names = np.asarray(eq.stoich_matrix()), [str(x) for x in eq.molecule_names]

    def bound(form):
        """What a ligand-bound sensor is made of: (the sensor, the ligand), from the equilibrium reaction making it."""
        for j in np.flatnonzero(S_eq[eq_names.index(form)] > 0) if form in eq_names else []:
            used = [eq_names[i] for i in np.flatnonzero(S_eq[:, j] < 0)]
            hk = [m for m in used if kind.get(m) == "HK"]
            if len(hk) == 1 and len(used) == 2:
                return hk[0], next(m for m in used if m != hk[0])
        return form, None

    def called(form):
        parts = [form] if form in gene else [str(x) for x in sd.process.complexation.get_monomers(form)["subunitIds"]]
        s = {gene.get(m) for m in parts}
        s = s.pop() if len(s) == 1 else None
        return s[0].upper() + s[1:] if s else None

    out = []
    for rr in (m for m in on_of if kind[m] == "RR"):
        passes = [r for r in rxns if {rr, on_of[rr]} <= has[r] and any(kind[m] in ("HK", "HK-LIGAND") for m in has[r])]
        hks = [m for m in on_of if kind[m] in ("HK", "HK-LIGAND") and any({m, on_of[m]} <= has[r] for r in passes)]
        proteins = []
        for m in hks:
            hk, ligand = bound(m) if kind[m] == "HK-LIGAND" else (m, None)
            proteins.append({"role": "sensor", "name": called(hk), "off": m, "on": on_of[m], "ligand": ligand})
        proteins.append({"role": "regulator", "name": called(rr), "off": rr, "on": on_of[rr], "ligand": None})
        idle = []
        for p in proteins:
            if kind[p["off"]] == "HK" and p["off"] in eq_names:
                for j in np.flatnonzero(S_eq[eq_names.index(p["off"])] < 0):
                    made = [eq_names[i] for i in np.flatnonzero(S_eq[:, j] > 0)]
                    lig = [eq_names[i] for i in np.flatnonzero(S_eq[:, j] < 0) if eq_names[i] != p["off"]]
                    if len(made) == 1 and len(lig) == 1 and made[0] not in kind:
                        idle.append({"of": p["off"], "name": p["name"], "off": made[0], "ligand": lig[0]})
        steps = [r for p in proteins for r in rxns if {p["off"], p["on"]} <= has[r]]
        out.append({"id": rr, "proteins": proteins, "idle": idle, "reactions": list(dict.fromkeys(steps))})
    return {"systems": out}


def _tf_binding(sd) -> dict:
    """The model's transcription factors, in its own order (the order of its per-factor listeners): ``active``, the form
    that binds promoters, and ``inactive``, the form its chance of binding is worked out against (as tf_binding.py picks
    it: a one-component factor's other form, a response regulator without its phosphate), None for one always active."""
    r, out = sd.process.transcription_regulation, []
    for tf in (str(x) for x in r.tf_ids):
        kind, active, inactive = r.tf_to_tf_type[tf], f"{tf}[c]", None
        if kind == "1CS":
            bound = str(r.active_to_bound[tf])
            inactive = str(sd.process.equilibrium.get_unbound(active)) if bound == tf else f"{bound}[c]"
        elif kind == "2CS":
            inactive = str(sd.process.two_component_system.active_to_inactive_tf[active])
        out.append({"id": tf, "active": active, "inactive": inactive})
    return {"factors": out}


def _rna_roles(sd) -> dict:
    tx = sd.process.transcription
    r = tx.rna_data
    ids = [_base(x) for x in r["id"]]
    mids = [_base(x) for x in tx.mature_rna_data["id"]]
    M = tx.rna_maturation_stoich_matrix
    M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
    unp = [i for i in range(len(ids)) if r["is_unprocessed"][i]]
    out: dict = {"tu": {}, "made_from": {}, "cistrons": {}, "cut_by": {}}
    for i, tid in enumerate(ids):
        kind = next((k for k, f in (("rRNA", "is_rRNA"), ("tRNA", "is_tRNA"), ("mRNA", "is_mRNA"),
                                    ("miscRNA", "is_miscRNA")) if r[f][i]), None)
        out["tu"][tid] = {"type": kind, "unprocessed": bool(r["is_unprocessed"][i]), "makes": []}
    c = tx.cistron_data
    ln = lambda v: int(v.asNumber()) if hasattr(v, "asNumber") else int(v)        # noqa: E731
    for j, cid in enumerate(c["id"]):
        kind = ("16S rRNA" if c["is_16S_rRNA"][j] else "23S rRNA" if c["is_23S_rRNA"][j] else
                "5S rRNA" if c["is_5S_rRNA"][j] else "tRNA" if c["is_tRNA"][j] else
                "mRNA" if c["is_mRNA"][j] else "miscRNA" if c["is_miscRNA"][j] else "RNA")
        out["cistrons"][str(cid)] = {"start": int(c["replication_coordinate"][j]), "length": ln(c["length"][j]),
                                     "forward": bool(c["is_forward"][j]), "kind": kind,
                                     "ribosomal_protein": bool(c["is_ribosomal_protein"][j])}
    out["mature"] = sorted(set(mids))
    for k, i in enumerate(unp):
        for j in np.nonzero(M[:, k])[0]:
            out["tu"][ids[i]]["makes"].append(mids[j])
            out["made_from"].setdefault(mids[j], []).append(ids[i])
    # the enzymes each unprocessed unit needs to be cut (none: it is always cut)
    E = tx.rna_maturation_enzyme_matrix
    E = E.toarray() if hasattr(E, "toarray") else np.asarray(E)
    for k, i in enumerate(unp):
        out["cut_by"][ids[i]] = [str(tx.rna_maturation_enzymes[j]) for j in np.nonzero(E[k])[0]]
    return out


def _protein_parts(sd) -> dict:
    """What a protein is broken into (protein_degradation.py): its amino acids, one count for each of ``ids`` (``codes``:
    their one-letter codes), taking one water fewer than it has amino acids."""
    m = sd.process.translation.monomer_data
    n = m["aa_counts"]
    n = np.asarray(n.asNumber() if hasattr(n, "asNumber") else n)
    code = sd.amino_acid_code_to_id_ordered
    return {"codes": [str(k) for k in code], "ids": [str(x) for x in code.values()], "water": str(sd.molecule_ids.water),
            "of": {_base(i): [int(x) for x in row] for i, row in zip(m["id"], n)}}


def _metabolite_groups(sd) -> dict:
    mg = sd.molecule_groups
    b = lambda xs: sorted({_base(x) for x in xs})          # noqa: E731
    return {"amino_acids": b(mg.amino_acids), "nucleotides": sorted(set(b(mg.ntps)) | set(b(mg.dntps)) | set(b(mg.nmps))),
            "polyamines": b(mg.polyamines), "lipids": b(mg.lipids),
            "homeostatic": b(sd.process.metabolism.conc_dict),
            "exchanged": b(sd.external_state.all_external_exchange_molecules)}


# DnaA boxes by binding pool: initial_conditions labels a box 1, 2 or 3 when its coordinate is in
# one of these motif sets of the model build, else 0 (the chromosome pool)
_DNAA_BOX_SETS = (("DnaA_box_oric_high_aff", "oriC, high affinity"), ("DnaA_box_oric_low_aff", "oriC, low affinity"),
                  ("DnaA_box_promoter_high_aff", "promoter, high affinity"))


def _binding_steps_run() -> "bool | None":
    """Whether this model's step order has DnaA-box binding steps (None: cannot tell)."""
    try:
        from v2ecoli.composites.ecoli_baseline import FLOW_ORDER
    except Exception:                        # noqa: BLE001
        return None
    return any("dnaa" in str(x).lower() for x in FLOW_ORDER)


def _unique_pools(sd) -> dict:
    motif = getattr(sd.process.replication, "motif_coordinates", None)
    motif = motif if motif is not None else {}
    has_sets = [k for k, _ in _DNAA_BOX_SETS if motif.get(k) is not None and len(motif.get(k)) > 0]
    binding = _binding_steps_run()
    return {"DnaA_box": {
        "title": "DnaA boxes by binding pool",
        "column": "listeners__replication_data__dnaa_box_pool_label",
        "pools": ["chromosome"] + [lab for _, lab in _DNAA_BOX_SETS],
        "source": "each box's pool, from where it sits (replication_data's dnaa_box_pool_label)",
        # true of this model as it runs by default; a run with its binding steps switched on (a setting,
        # V2ECOLI_DNAA_WIRING) records binding, and the viewer then leaves this out (note_labelled_unless)
        "note_labelled": (None if binding is not False else
                          "By default this model's DnaA-box binding steps are off (not in its step order) and "
                          "this run recorded no binding, so no box binds DnaA and the pools change nothing yet."),
        "note_labelled_unless": r"^listeners__dnaA_binding__",
        "note_unlabelled": ("Every box is in the chromosome pool: this model build has no DnaA box motif sets."
                            if not has_sets else None)}}


def _metabolism(sd) -> dict:
    met = sd.process.metabolism
    rs = met.reaction_stoich
    targets = {}
    media = ["minimal"] + sorted(str(m) for m in (getattr(sd.external_state, "saved_media", None) or {}))
    for m in dict.fromkeys(media):
        try:
            targets[m] = sorted(str(x) for x in met.concentration_updates.concentrations_based_on_nutrients(media_id=m))
        except Exception:                    # noqa: BLE001 -- a medium it cannot say: left out
            pass
    base = getattr(met, "reaction_id_to_base_reaction_id", None) or {}
    return {"reaction_stoich": {rid: {str(sp): float(c) for sp, c in rs[rid].items()} for rid in sorted(rs)},
            # each reaction entry's reaction: its reverse direction, each enzyme's copy and each substrate's instance
            # are entries of one reaction (the metabolic network draws one each)
            "base_reaction": {str(r): str(b) for r, b in base.items()},
            "exchange_molecules": sorted(str(m) for m in sd.external_state.all_external_exchange_molecules),
            "homeostatic_targets": targets}


def build(cache_dir, repo_root=None, ref="main") -> dict:
    sd = load_sim_data(Path(cache_dir) / "simData.cPickle")
    out: dict = {}
    for key, part in (("facts", _ids_and_sizes), ("genome", _genome), ("equilibrium", _equilibrium),
                      ("two_component", _two_component), ("tf_binding", _tf_binding), ("rna_roles", _rna_roles), ("protein_parts", _protein_parts),
                      ("metabolite_groups", _metabolite_groups), ("metabolism", _metabolism),
                      ("unique_pools", _unique_pools)):
        try:
            got = part(sd)
        except Exception as e:               # noqa: BLE001 -- one part missing: the rest still shown
            out.setdefault("missing", {})[key] = f"{type(e).__name__}: {e}"
            continue
        if key == "facts":
            out.update(got)
        else:
            out[key] = got
    return out
