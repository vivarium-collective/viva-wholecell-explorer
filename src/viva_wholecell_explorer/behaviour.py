"""Which molecules came out differently in two runs: recorded counts, compared.

A setup difference (differences.py) says how a run was configured; this says
what happened. For each bulk species both runs recorded, the average count over
the run is compared; a molecule is marked when the two differ at least
``FOLD``-fold and by at least ``MIN_DIFF`` molecules (so 1 -> 2 is not a
difference). One generation of one cell against another is one sample each:
what is marked may be seed noise, and the page says so.
"""
from __future__ import annotations

import numpy as np

FOLD = 2.0
MIN_DIFF = 10.0


def species_means(run) -> dict:
    """bulk species id -> its average count over the run, for every species the
    run recorded (a full history: all; a distilled run: the counts its manifest
    names; a recording or replay: all, from its ledger)."""
    bulk = getattr(run, "_bulk", None)
    if bulk is not None and getattr(run, "bulk_ids", None):             # a full history: one matrix
        m = np.asarray(bulk, dtype=float).mean(axis=1)
        return {s: float(m[i]) for i, s in enumerate(run.bulk_ids)}
    out = {}
    ids = list(getattr(run, "column_of", {}) or {}) or list(getattr(run, "bulk_ids", []) or [])
    for s in ids:
        c = run.bulk_counts(s)
        if c is not None and len(c):
            out[s] = float(np.asarray(c, dtype=float).mean())
    return out


def compare(mine: dict, ref: dict) -> tuple:
    """(species id -> {mine, ref, ratio}, number compared) for the species both
    runs recorded that differ by FOLD and MIN_DIFF."""
    both = set(mine) & set(ref)
    out = {}
    for s in both:
        a, b = mine[s], ref[s]
        hi, lo = max(a, b), min(a, b)
        if hi - lo >= MIN_DIFF and (lo <= 0 or hi / lo >= FOLD):
            out[s] = {"mine": a, "ref": b, "ratio": (a / b) if b > 0 else None}
    return out, len(both)


def _n(x: float) -> str:
    """A molecule count as people read it: 16,200 / 32 / 9.1 / 0.38."""
    return f"{x:,.0f}" if abs(x) >= 100 else f"{x:.2g}" if abs(x) < 10 else f"{x:.0f}"


def entity_of_species(species: str) -> str:
    return species.split("[")[0]


def by_entity(diff: dict, index=None) -> dict:
    """entity id -> one line per differing species (its compartments), and the
    gene symbol's key (a TF row finds its protein by gene)."""
    out: dict = {}
    for s, d in sorted(diff.items()):
        r = f"×{d['ratio']:.2g}" if d["ratio"] else "none in the compared run"
        out.setdefault(entity_of_species(s), []).append(
            f"{s}: mean {_n(d['mine'])} here vs {_n(d['ref'])} ({r})")
    if index is not None:
        for eid in list(out):
            sym = ((index.entries.get(eid) or {}).get("gene") or {}).get("symbol")
            if sym:
                out.setdefault(f"gene:{sym.lower()}", out[eid])
    return out


# ---- whole lineages, and sets of seeds -------------------------------------------------------

def lineage_species_means(lineage) -> dict:
    """bulk species id -> its average count over a whole lineage: the average
    over each generation's ticks (the followed cell), then over generations,
    each generation weighing the same. A full history: every species; a
    distilled lineage: the counts its manifest names; else {}."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from pathlib import Path
    from viva_wholecell_explorer.lineages import history_files, lineage_meta
    from viva_wholecell_explorer.run_view import column_species
    meta = lineage_meta(lineage)
    if meta is None:
        return {}
    per_gen = []
    if meta["kept"] == "full history":
        ids = None
        for g in meta["gens"]:
            total, n = None, 0
            from viva_wholecell_explorer.integrity import check_parquet
            for f in check_parquet(lineage, history_files(lineage, g["gen"], g.get("agent_id"))):
                t = pq.read_table(f, columns=["bulk__count"])
                if ids is None:
                    from viva_wholecell_explorer.lineages import bulk_ids
                    ids = bulk_ids(f) or []
                c = t["bulk__count"].combine_chunks()
                if not len(c):
                    continue
                arr = c.values.to_numpy(zero_copy_only=False).reshape(len(c), -1).astype(float)
                total = arr.sum(axis=0) if total is None else total + arr.sum(axis=0)
                n += len(c)
            if n:
                per_gen.append(total / n)
        if ids is None or not per_gen:
            return {}
        m = np.mean(per_gen, axis=0)
        return {s: float(m[i]) for i, s in enumerate(ids)}
    if meta["kept"] == "distilled":
        sp = column_species(lineage)
        from viva_wholecell_explorer.integrity import check_parquet
        path = Path(lineage) / "distilled.pq"
        if not sp or not path.exists():
            return {}
        check_parquet(lineage, [path])
        have = set(pq.read_schema(path).names)
        cols = [c for c in sp if c in have]
        t = pq.read_table(path, columns=["generation", "agent_id"] + cols)
        agent_of = {g["gen"]: g.get("agent_id") for g in meta["gens"]}
        sums = {c: [] for c in cols}
        for g, agent in agent_of.items():
            sub = t.filter(pc.equal(t["generation"], g))
            if agent:
                mine = sub.filter(pc.equal(sub["agent_id"], agent))
                sub = mine if mine.num_rows else sub
            if not sub.num_rows:
                continue
            for c in cols:
                v = np.asarray(sub[c].to_numpy(zero_copy_only=False), dtype=float)
                v = v[np.isfinite(v)]
                if v.size:
                    sums[c].append(v.mean())
        return {sp[c]: float(np.mean(v)) for c, v in sums.items() if v}
    return {}


MEANS_VERSION = 1


def _means_file(lineage, store_dir):
    import hashlib
    from pathlib import Path
    key = hashlib.sha1(str(Path(lineage).resolve()).encode()).hexdigest()[:16]
    return Path(store_dir) / f"{key}_v{MEANS_VERSION}.json"


def lineage_species_means_saved(lineage, changed: float, store_dir) -> dict:
    """lineage_species_means, kept on disk (``store_dir``) for as long as the lineage is
    unchanged (``changed``: when it last changed), so a long lineage -- seconds to read --
    is read once, not on every start of the Explorer."""
    import json
    import os
    import tempfile
    from pathlib import Path
    f = _means_file(lineage, store_dir)
    src = str(Path(lineage).resolve())
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
        if d.get("source") == src and d.get("changed") == changed:
            return dict(zip(d["ids"], d["means"]))
    except (OSError, ValueError, KeyError, TypeError):
        pass
    m = lineage_species_means(lineage)
    if m:
        try:
            f.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp = tempfile.mkstemp(dir=f.parent, suffix=".tmp")
            with os.fdopen(fd, "w") as fh:
                json.dump({"source": src, "changed": changed, "ids": list(m), "means": list(m.values())}, fh)
            os.replace(tmp, f)                     # never a half-written file in place
        except OSError:
            pass                                   # an unwritable index dir: just not kept
    return m


def compare_sets(mine: list, ref: list) -> tuple:
    """Two sets of per-lineage averages (one dict per seed). A species is marked
    when the means differ by FOLD and MIN_DIFF and -- with at least two seeds on
    each side -- by more than twice the standard error of their difference
    (seed-to-seed spread). Returns (species -> stats, number compared)."""
    both = set.intersection(*(set(d) for d in mine + ref)) if mine and ref else set()
    out = {}
    for s in both:
        a = np.array([d[s] for d in mine]); b = np.array([d[s] for d in ref])
        ma, mb = float(a.mean()), float(b.mean())
        hi, lo = max(ma, mb), min(ma, mb)
        if hi - lo < MIN_DIFF or (lo > 0 and hi / lo < FOLD):
            continue
        sa = float(a.std(ddof=1)) if len(a) > 1 else None
        sb = float(b.std(ddof=1)) if len(b) > 1 else None
        if sa is not None and sb is not None:
            se = (sa ** 2 / len(a) + sb ** 2 / len(b)) ** 0.5
            if abs(ma - mb) <= 2 * se:
                continue                      # within the seeds' own spread
        out[s] = {"mine": ma, "ref": mb, "ratio": (ma / mb) if mb > 0 else None,
                  "sd_mine": sa, "sd_ref": sb, "n_mine": len(a), "n_ref": len(b)}
    return out, len(both)


def by_entity_sets(diff: dict, index=None) -> dict:
    """Like by_entity, with each side's spread across seeds and its n."""
    def side(m, sd, n):
        return f"{_n(m)}{f' ± {_n(sd)}' if sd is not None else ''} ({n} {'seed' if n == 1 else 'seeds'})"
    out: dict = {}
    for s, d in sorted(diff.items()):
        r = f"×{d['ratio']:.2g}" if d["ratio"] else "none in the compared variant"
        out.setdefault(entity_of_species(s), []).append(
            f"{s}: average {side(d['mine'], d['sd_mine'], d['n_mine'])} here vs "
            f"{side(d['ref'], d['sd_ref'], d['n_ref'])} ({r})")
    if index is not None:
        for eid in list(out):
            sym = ((index.entries.get(eid) or {}).get("gene") or {}).get("symbol")
            if sym:
                out.setdefault(f"gene:{sym.lower()}", out[eid])
    return out
