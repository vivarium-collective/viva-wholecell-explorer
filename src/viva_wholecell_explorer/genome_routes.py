"""The Genome page: every gene where the model puts it on its chromosome.

GET /api/genome-values?run=   each gene's mRNA in a run, its mean over the run; by gene, so that two runs of different
                         builds can be set side by side
GET /api/genome?run=     the genome's length, its origin and terminus, the genes (those the model simulates, and those it
                         says it leaves out), the transcription units and the transcription factors acting on them

All of it is the model's own: the places from its regulation view and gene list, turned into the genome's own numbering by
its ``genome`` fact, the origin's and terminus's names from its whole-cell declaration. A gene or unit the model gives no
place is counted (``no_place``), not drawn. A factor is given with what it does to the unit (``fold``, bound against not);
where on the DNA it binds is not part of any view, so nothing is said about it.
"""
from __future__ import annotations

import collections


def _ends(genome: dict, start: int, length: int, forward: bool) -> "tuple[int, int]":
    """The two ends, in the genome's own numbering, of a stretch from its first base transcribed. The lower end is on the
    genome (1 to its length); the upper one runs past its length for a stretch across base 1."""
    n = genome["length"]
    first = (genome["origin"] + start + (genome.get("before", 0) if start < 0 else 0) - 1) % n + 1
    low = first if forward else first - length + 1
    low = (low - 1) % n + 1
    return low, low + length - 1


def _factor(tf: dict, entries: dict) -> str:
    """A factor's short name, as the list of transcription factors has it: its gene's, as a protein, else its own."""
    gene = tf.get("gene") or ""
    return gene[:1].upper() + gene[1:] if gene else (entries.get(tf["id"]) or {}).get("short") or tf["id"]


def get(h, qs):
    from viva_wholecell_explorer_builders import whole_cell
    genome = h.model.facts().get("genome")
    reg = h.regulation() if h.regulation else None
    if not genome or reg is None:
        return h._json({"error": f"{h._model_name()} does not say where its genes are on the genome"}, 404)
    base = lambda x: x.rsplit("[", 1)[0]                                                    # noqa: E731
    entries, symbols = h.index.entries, h._genes()
    places = (h._rna_roles() or {}).get("cistrons") or {}
    made: dict = {}                                                 # gene -> the proteins made from it
    for mid, m in reg["monomers"].items():
        made.setdefault(m["cistron"], []).append(mid)

    genes, no_place, at = [], {"genes": 0, "units": 0}, {}
    for i, c in enumerate(reg["cistrons"]):
        g = places.get(c["id"]) or c.get("geometry")
        if not g or g.get("start") is None:
            no_place["genes"] += 1
            continue
        known = symbols.get(c["gene_id"]) or {}
        page = next((x for x in [*made.get(i, []), known.get("entity"), c["id"]] if x in entries), None)
        follow, symbol = page, known.get("symbol")
        if page is None:                                            # nothing of its own to open: a unit it is on
            on = [(base(reg["tus"][u]["id"]), len(reg["tus"][u]["cistrons"])) for u in c["tus"]]
            alone = next((u for u, n in on if n == 1 and u in entries), None)
            page = alone or next((u for u, _ in on if u in entries), None)
            symbol = symbol or (entries.get(alone) or {}).get("short")
        low, high = _ends(genome, g["start"], g["length"], g["forward"])
        at[i] = len(genes)
        genes.append({"id": c["gene_id"], "symbol": symbol or c["gene_id"], "from": low, "to": high,
                      "forward": bool(g["forward"]), "kind": g["kind"], "simulated": True, "page": page, "follow": follow,
                      "name": (entries.get(page) or {}).get("name"), "start": g["start"]})
    others = genome.get("other_genes")
    others = None if others is None else [g for k, g in enumerate(others) if g not in others[:k]]       # the very same row once
    genes += [{**g, "simulated": False, "page": None, "follow": None, "name": None, "start": None} for g in others or []]

    pages = genome.get("gene_pages") or {}                             # each gene's page in the linked database, where the model gives one
    for g in genes:
        g["link"] = pages["url"].format(g["id"]) if pages and g["id"] not in pages["missing"] else None

    # a gene given at two places is one gene: both are drawn, and it is said
    places_of = collections.Counter(g["id"] for g in genes)
    twice = [{"id": g["id"], "symbol": g["symbol"], "places": places_of[g["id"]]}
             for g in {g["id"]: g for g in genes}.values() if places_of[g["id"]] > 1]

    units = []
    for t in reg["tus"]:
        if t.get("coordinate") is None:
            no_place["units"] += 1
            continue
        low, high = _ends(genome, t["coordinate"], t["length"], t["forward"])
        uid = base(t["id"])
        units.append({"id": uid, "name": (entries.get(uid) or {}).get("name"), "page": uid if uid in entries else None,
                      "start": t["coordinate"], "from": low, "to": high, "forward": bool(t["forward"]),
                      "genes": [at[c] for c in t["cistrons"] if c in at],
                      "tfs": [[x["tf"], x.get("fold_bound")] for x in t["tfs"]]})
    chrom = (whole_cell(h._family()) or {}).get("chromosome") or {}
    sites = {k: {**v, "name": chrom.get(k) or v["id"]} for k, v in (genome.get("sites") or {}).items()}
    return h._json({"length": genome["length"], "sites": sites, "genes": genes, "units": units,
                    "tfs": [{"id": t["id"], "name": _factor(t, entries), "title": (entries.get(t["id"]) or {}).get("name")} for t in reg["tfs"]],
                    "others_known": others is not None, "repeated": twice, "no_place": no_place, "no_link": pages.get("note")})


def values(h, qs):
    run = h._run(qs)
    if run is None:
        return h._json(*h._no_run(qs))
    series, failed = h._any_series(run)
    means = series.mrna_means() if series is not None else None
    if means is None:
        return h._json({"error": failed or f"no mRNA counts per gene were recorded in {run.name}, or they cannot be read with this model build"}, 200)
    at = {c["gene_id"]: means[c["mrna_pos"]] for c in h.regulation()["cistrons"] if c.get("mrna_pos", -1) in means}
    return h._json({"run": run.name, "mrna": at})
