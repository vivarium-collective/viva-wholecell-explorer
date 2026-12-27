"""Expression and assembly of a viva-mgen model: genes, their RNAs and proteins, transcription factors,
complexes.

Sources, read through viva-mgen's own loaders from the datasets folder:

* ``karr_gene_expression.csv`` -- each gene's RNA: type, coordinates, strand, length, half-life and
  synthesis rate (Karr's fitted values);
* the protein decay rates the cell runs with (``viva_mgen.expression_defaults``);
* ``karr_tf_regulation.json`` -- the transcription factors and the fold change each makes on the genes
  it regulates;
* ``karr_complexes.json`` -- what each complex is made of.

The datasets give no operons, so each gene is its own transcription unit here; nothing is said about
promoters or ppGpp, which viva-mgen does not model.

Places are replication coordinates, as viva-mgen's chromosome has them (``processes/chromosome.py``:
oriC at genome position 0, the terminus at ±half the genome, ``constants.GENOME_LENGTH_BP``): a position
past the half-way point is on the left replichore, negative. A unit's coordinate is where transcription
starts (its start on the forward strand, its end on the reverse one); each gene (``cistrons[].geometry``)
spans its own unit.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

VERSION = 9          # 9: a gene on the reverse strand is (the table writes it 0, not -1)


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def _replication_coordinate(pos: float, genome: int) -> int:
    """A genome position as an offset from oriC (position 0): negative past the half-way point."""
    p = int(pos) % genome
    return p if p <= genome // 2 else p - genome


def build(cache_dir, repo_root=None, ref=None, **_opts) -> dict:
    import math

    from viva_mgen import kb
    from viva_mgen.constants import GENOME_LENGTH_BP
    from viva_mgen.expression_defaults import protein_decay_rates

    genome = int(GENOME_LENGTH_BP)

    data = Path(cache_dir)
    with open(data / "karr_gene_expression.csv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    symbols = {g["gene_id"]: g.get("symbol") or "" for g in kb.load_genes()}
    reg = (json.loads((data / "karr_tf_regulation.json").read_text(encoding="utf-8")).get("regulation") or {})
    cplx = kb.load_karr_complexes()
    decay = protein_decay_rates()              # per second, keyed as the cell's counts are (symbol, else id)

    tus, cistrons, monomers, tu_index, cistron_index = [], [], {}, {}, {}
    pos = {"mRNA": 0, "rRNA": 0}
    for i, r in enumerate(rows):
        gid, rtype = r["gene_id"], r.get("rna_type") or "mRNA"
        start, end = _num(r.get("start_coordinate")), _num(r.get("end_coordinate"))
        # the table's transcription direction: 1 forward, 0 reverse (viva-mgen's own strand table has the same genes on each)
        strand = (r.get("direction") or "").strip()
        forward = strand == "1"
        is_m, is_r = rtype == "mRNA", rtype == "rRNA"
        hl = _num(r.get("half_life_min"))
        tss = (start if forward else end) if start is not None and end is not None and strand in ("0", "1") else None
        tu = {"id": f"{gid}[c]", "cistrons": [i], "is_mRNA": is_m, "is_rRNA": is_r, "is_tRNA": rtype == "tRNA",
              "coordinate": _replication_coordinate(tss, genome) if tss is not None else None,
              "forward": forward, "length": int(_num(r.get("length_nt")) or 0), "half_life_min": hl,
              "basal_prob": None, "ppgpp_fold": None, "tfs": [],
              "attenuation_adj": None, "attenuation_pos": None, "autoreg": None,
              "mrna_pos": pos["mRNA"] if is_m else -1, "rrna_pos": pos["rRNA"] if is_r else -1, "unproc_pos": -1}
        cis = {"id": gid, "gene_id": gid, "tus": [i], "is_mRNA": is_m, "is_rRNA": is_r, "half_life_min": hl,
               "mrna_pos": pos["mRNA"] if is_m else -1, "rrna_pos": pos["rRNA"] if is_r else -1,
               "mature_pos": -1, "folded_into": None,
               "geometry": ({"start": tu["coordinate"], "length": tu["length"], "forward": forward,
                             "kind": rtype, "ribosomal_protein": False}
                            if tu["coordinate"] is not None else None)}
        pos["mRNA"] += is_m
        pos["rRNA"] += is_r
        tus.append(tu)
        cistrons.append(cis)
        tu_index[gid] = i
        cistron_index[gid] = i
        if is_m:
            mid = f"{gid}_MONOMER"
            k = decay.get(symbols.get(gid) or gid, decay.get(gid))
            monomers[mid] = {"index": len(monomers), "id": f"{mid}[c]", "cistron": i,
                             "half_life_min": math.log(2) / k / 60 if k else None,
                             "length": int((_num(r.get("length_nt")) or 0) // 3), "translation_efficiency": None,
                             "te_percentile": None}

    tf_index, tfs = {}, []
    for gid, by_tf in reg.items():
        if gid not in tu_index:
            continue
        for tf, fold in by_tf.items():
            if tf not in tf_index:
                tf_gene = tf.removesuffix("_MONOMER")
                tf_index[tf] = len(tfs)
                tfs.append({"index": len(tfs), "id": tf, "bound_id": tf, "gene": symbols.get(tf_gene) or tf_gene,
                            "type": "0CS", "type_label": "always active", "targets": [], "listed_unfitted": [],
                            "species": f"{tf}[c]"})
            k = tf_index[tf]
            tfs[k]["targets"].append({"tu": tu_index[gid], "delta": None, "fold_bound": float(fold)})
            tus[tu_index[gid]]["tfs"].append({"tf": k, "delta": None, "fold_bound": float(fold)})

    # where each protein's copies are: free (every protein), then in each complex it is part of
    complexes, membership = {}, {m: [[f"{m}[c]", 1.0]] for m in monomers}
    flat = dict(cplx.get("monomer_only_complexes") or {})
    flat.update(cplx.get("rna_or_subcomplex_complexes") or {})
    flat.update(cplx.get("ribosome") or {})
    for cid, parts in flat.items():
        mons = parts.get("monomers", {}) if set(parts) <= {"monomers", "complexs", "rnas"} else parts
        complexes[cid] = [{"monomer": m, "n": float(n)} for m, n in mons.items()]
        for m, n in mons.items():
            membership.setdefault(m, [[f"{m}[c]", 1.0]]).append([f"{cid}[c]", float(n)])

    # where each complex's copies are: its own, then inside each larger complex (sub-complexes, at any depth)
    inside = {cid: dict((parts.get("complexs") or {}) if set(parts) <= {"monomers", "complexs", "rnas"} else {})
              for cid, parts in flat.items()}

    def held(big, seen=()):
        """big's sub-complexes at any depth, with how many of each it holds."""
        out: dict = {}
        for sub, n in inside.get(big, {}).items():
            if sub in seen:
                continue
            out[sub] = out.get(sub, 0.0) + float(n)
            for deeper, k in held(sub, seen + (sub,)).items():
                out[deeper] = out.get(deeper, 0.0) + float(n) * k
        return out
    complex_membership = {cid: [[f"{cid}[c]", 1.0]] for cid in complexes}
    for big in flat:
        for sub, k in held(big).items():
            if sub in complex_membership:
                complex_membership[sub].append([f"{big}[c]", k])

    n_m = sum(t["is_mRNA"] for t in tus)
    n_r = sum(t["is_rRNA"] for t in tus)
    return {
        "version": VERSION, "n_tu": len(tus), "n_cistron": len(cistrons), "n_monomer": len(monomers),
        "n_mrna_tu": n_m, "n_mrna_cistron": n_m, "n_rrna_tu": n_r, "n_rrna_cistron": n_r,
        "replichores": [genome // 2, genome - genome // 2],
        "n_unprocessed": 0, "n_mature": 0, "tus": tus, "cistrons": cistrons, "monomers": monomers,
        "tfs": tfs, "complexes": complexes, "membership": membership, "machinery": {}, "tf_parts": {},
        "complex_membership": complex_membership, "complex_machinery": {},
        "not_unpacked": [], "tu_index": tu_index, "cistron_index": cistron_index, "attenuated": [],
        "dnaa_tu": next((tu_index[g] for g, sym in symbols.items() if sym == "dnaA" and g in tu_index), None), "media": {"condition": None, "conditions": {}, "tf_conditions": {},
                                                    "media": {}, "exchange_ids": [], "secretion_ids": []},
        "sources": {},
    }
