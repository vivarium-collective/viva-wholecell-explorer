"""Which molecules came out differently in two runs, or two sets of seeds: recorded counts, compared.

A setup difference (differences.py) says how a run was configured; this says what happened. Each side is a
list of samples -- one run, or one lineage per seed -- each giving its average count of every bulk species it
recorded. The two sides are compared with ``stats.compare`` (limma's moderated t, Benjamini-Hochberg q):

* with two or more samples on a side, a molecule is marked when its q is below ``stats``' alpha;
* with one sample on each side there is no seed-to-seed spread to test against: a molecule is shown, as
  "not tested", when the two differ at least ``FOLD``-fold and by at least ``MIN_DIFF`` molecules (so 1 -> 2
  is not a difference), and the page says it may be seed noise;
* a molecule present on one side and absent (0) from the other is on/off, shown when the side that has it
  averages at least ``MIN_DIFF``.

Every comparison carries a methods line saying which of these applied.
"""
from __future__ import annotations

import warnings

import numpy as np

FOLD = 2.0
MIN_DIFF = 10.0
#: what one sample's value is, for the methods line (species_means; lineage_species_means)
RUN_VALUE = "time-averaged count per cell"
LINEAGE_VALUE = ("mean count over each complete generation (division recorded) of the followed cell, then over the "
                 "lineage's generations")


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


def compare_samples(mine: list, ref: list, value: str = RUN_VALUE) -> dict:
    """Two sides, each a list of samples (species id -> average count). Returns {"species": {id: how it
    differs}, for the molecules marked; "compared": how many both sides recorded; "tested": whether a test
    was possible; "methods": one line saying what was done}."""
    from viva_wholecell_explorer import stats
    mine, ref = [d for d in mine if d], [d for d in ref if d]
    if not mine or not ref:
        return {"species": {}, "compared": 0, "tested": False, "methods": ""}
    ids = sorted(set().union(*mine, *ref))
    x = np.array([[d.get(s, np.nan) for s in ids] for d in mine + ref], dtype=float)
    groups = ["here"] * len(mine) + ["compared"] * len(ref)
    r = stats.compare(x, groups, {"here vs compared": {"here": 1.0, "compared": -1.0}}, ids)
    st, called = r.status[:, 0], r.called()[:, 0]
    tested = bool(np.any(st == stats.TESTED))
    sd = {}
    for j, g in enumerate(r.groups):                     # seed-to-seed spread, where a side has two or more
        with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            sd[g] = np.where(r.n[:, j] > 1, np.nanstd(x[[k == g for k in groups]], axis=0, ddof=1), np.nan)
    out = {}
    for i, s in enumerate(ids):
        a, b = float(r.means[i, 0]), float(r.means[i, 1])
        hi, lo = max(a, b), min(a, b)
        if st[i] == stats.TESTED:
            keep, how = called[i] != 0, "tested"
        elif st[i] == stats.ON_OFF:
            keep, how = hi >= MIN_DIFF, "on/off"
        elif st[i] == stats.NO_VARIANCE:
            keep, how = hi - lo >= MIN_DIFF and (lo <= 0 or hi / lo >= FOLD), "not tested"
        else:
            keep = False
        if keep:
            out[s] = {"mine": a, "ref": b, "ratio": (a / b) if b > 0 else None, "how": how,
                      "fold": float(2 ** r.lfc[i, 0]), "q": float(r.q[i, 0]) if how == "tested" else None,
                      "ci": (float(2 ** r.ci[0][i, 0]), float(2 ** r.ci[1][i, 0])) if how == "tested" else None,
                      "sd_mine": None if np.isnan(sd["here"][i]) else float(sd["here"][i]),
                      "sd_ref": None if np.isnan(sd["compared"][i]) else float(sd["compared"][i]),
                      "n_mine": int(r.n[i, 0]), "n_ref": int(r.n[i, 1])}
    compared = int(np.sum(st != stats.MISSING))
    if tested:
        rule = (f"marked at q < {r.settings['alpha']:g}; present on one side only (count 0 on the other): not tested, "
                f"listed if the mean is at least {MIN_DIFF:g} molecules")
    else:
        rule = (f"n = 1 per side, not tested: listed if at least {FOLD:g}-fold and {MIN_DIFF:g} molecules apart; "
                "may reflect stochastic seed-to-seed variation")
    methods = (f"Value per sample: {value}; n = {len(mine)} (this run) vs {len(ref)} (reference). "
               + (f"Test on log2(count + {r.settings['pseudo']:g}): {r.test()}; {rule}." if tested
                  else f"{rule[0].upper()}{rule[1:]}."))
    return {"species": out, "compared": compared, "tested": tested, "methods": methods}


def _n(x: float) -> str:
    """A molecule count as people read it: 16,200 / 32 / 9.1 / 0.38."""
    return f"{x:,.0f}" if abs(x) >= 100 else f"{x:.2g}" if abs(x) < 10 else f"{x:.0f}"


def entity_of_species(species: str) -> str:
    return species.split("[")[0]


def _line(s: str, d: dict) -> str:
    def side(m, sd, n):
        spread = f" ± {_n(sd)}" if sd is not None else ""
        return f"{_n(m)}{spread}" + (f" ({n} seeds)" if n > 1 else "")
    here, there = side(d["mine"], d["sd_mine"], d["n_mine"]), side(d["ref"], d["sd_ref"], d["n_ref"])
    if d["how"] == "tested":
        lo, hi = d["ci"]
        return f"{s}: mean {here} vs {there} (reference); fold change {d['fold']:.2g} (95% CI {lo:.2g}–{hi:.2g}); BH q = {d['q']:.2g}"
    if d["how"] == "on/off":
        gone = "absent in the reference" if d["ref"] == 0 else "absent in this run"
        return f"{s}: mean {here} vs {there} (reference); {gone}, not tested"
    r = f"fold change {d['ratio']:.2g}" if d["ratio"] else "absent in the reference"
    return f"{s}: mean {here} vs {there} (reference); {r}, not tested"


def by_entity(result: dict, index=None) -> dict:
    """entity id -> one line per marked species (its compartments), and the gene symbol's key (a TF row finds
    its protein by gene)."""
    out: dict = {}
    for s, d in sorted(result["species"].items()):
        out.setdefault(entity_of_species(s), []).append(_line(s, d))
    if index is not None:
        for eid in list(out):
            sym = ((index.entries.get(eid) or {}).get("gene") or {}).get("symbol")
            if sym:
                out.setdefault(f"gene:{sym.lower()}", out[eid])
    return out


# ---- whole lineages, and sets of seeds -------------------------------------------------------

def complete_gens(meta: dict) -> list:
    """The generations a lineage's average is over: those whose division is recorded. One cut off when the run
    stopped would weigh as much as a whole one. A lineage with none: every generation it has (``lineage_value``
    says so)."""
    return [g for g in meta["gens"] if g.get("divided") is True] or list(meta["gens"])


def lineage_value(lineages: list) -> str:
    """What one sample's value is, for the methods line, with the generations left out of these lineages."""
    from viva_wholecell_explorer.lineages import lineage_meta
    metas = [m for m in map(lineage_meta, lineages) if m]
    left = sum(len(m["gens"]) - len(complete_gens(m)) for m in metas)
    none = sum(bool(m["gens"]) and not any(g.get("divided") is True for g in m["gens"]) for m in metas)
    return (LINEAGE_VALUE
            + (f"; {left} incomplete generation{'s' if left != 1 else ''} excluded" if left else "")
            + (f"; {none} lineage{'s' if none != 1 else ''} with no complete generation: every recorded generation used"
               if none else ""))


def lineage_species_means(lineage) -> dict:
    """bulk species id -> its average count over a whole lineage: the average
    over each generation's ticks (the followed cell), then over its complete
    generations (``complete_gens``), each weighing the same. A full history: every species; a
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
        for g in complete_gens(meta):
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
        agent_of = {g["gen"]: g.get("agent_id") for g in complete_gens(meta)}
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


MEANS_VERSION = 2                    # 2: complete generations only


def _means_file(lineage, store_dir):
    import hashlib
    from pathlib import Path
    key = hashlib.sha1(str(Path(lineage).resolve()).encode()).hexdigest()[:16]
    return Path(store_dir) / f"{key}_v{MEANS_VERSION}.json"


def lineage_species_means_saved(lineage, changed: float, store_dir) -> dict:
    """lineage_species_means, kept on disk (``store_dir``) for as long as the lineage is
    unchanged (``changed``: when it last changed) and averages over the same generations (its last one counts
    once the run's summary says it divided, which its data files do not show), so a long lineage -- seconds to read --
    is read once, not on every start of the Explorer."""
    import json
    import os
    import tempfile
    from pathlib import Path
    f = _means_file(lineage, store_dir)
    src = str(Path(lineage).resolve())
    from viva_wholecell_explorer.lineages import lineage_meta
    gens = [g["gen"] for g in complete_gens(lineage_meta(lineage) or {"gens": []})]
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
        if d.get("source") == src and d.get("changed") == changed and d.get("gens") == gens:
            return dict(zip(d["ids"], d["means"]))
    except (OSError, ValueError, KeyError, TypeError):
        pass
    m = lineage_species_means(lineage)
    if m:
        try:
            f.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp = tempfile.mkstemp(dir=f.parent, suffix=".tmp")
            with os.fdopen(fd, "w") as fh:
                json.dump({"source": src, "changed": changed, "gens": gens, "ids": list(m), "means": list(m.values())}, fh)
            os.replace(tmp, f)                     # never a half-written file in place
        except OSError:
            pass                                   # an unwritable index dir: just not kept
    return m
