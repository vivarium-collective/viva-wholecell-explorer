"""What each process contributed to a difference between two variants, for one molecule of any kind.

A recording keeps every change each process made to every molecule, and the counts are the initial count plus those
changes, checked at every tick. The value a comparison tests (a mean over the generation, or the count at birth or at
division; per cell, or by the cell's volume at each tick) is a weighted sum of the counts, so it splits exactly into

    the initial count's share + each process's share (its net change up to each tick, weighted as the counts are),

and a difference between variants into the differences of those shares. They add up to it: nothing is fitted. A share is
an amount, not a proof of cause: what made a process do more or less is upstream of it.

A total (``totals``: every copy of a protein or complex) is the sum of its forms, so a subunit taken up into a complex
cancels out. Its copies in active machinery come from the recording's unique molecules. Copies bound to promoters are
not recorded by process: what is left is given as its own line, never spread over the others.
"""
from __future__ import annotations

import numpy as np

from viva_wholecell_explorer import samples as samples_mod
from viva_wholecell_explorer.totals import SUFFIX

INITIAL = "initial count"
REST = "not attributed to a process"
PROMOTERS = "bound to promoters"


class NoLedger(ValueError):
    """The run did not store changes by process."""


def weights(run, s: dict, volume) -> np.ndarray:
    """What a copy present at each of the run's ticks adds to the value ``samples.run_values`` gives for ``s``."""
    n = len(run.times)
    v = samples_mod._need_volume(run, s, volume)
    w = np.ones(n) if v is None else np.where(np.isfinite(v), 1.0 / np.where(np.isfinite(v), v, 1.0), 0.0)
    on = np.flatnonzero(np.ones(n, bool) if v is None else np.isfinite(v))
    if not on.size:
        raise samples_mod.NotRecorded("it recorded no counts")
    if s["at"] == "mean":
        return w / on.size
    one = np.zeros(n)
    at = on[0] if s["at"] == "birth" else on[-1]
    one[at] = w[at]
    return one


def shares(run, s: dict, volume) -> dict:
    """{"species": id -> row, "initial": each species' initial share, "by": species × processes, "unique": type ->
    (initial share, by process), "paths", "labels": the processes}. Raises NoLedger for a run without changes."""
    if not getattr(run, "writers", None) or getattr(run, "offsets", None) is None:
        raise NoLedger("did not store changes by process")
    w = weights(run, s, volume)
    later = np.cumsum(w[::-1])[::-1]                     # a change at a tick is in every count from that tick on
    n, S, W = len(w), len(run.bulk_ids), len(run.writers)
    row, on = np.repeat(np.arange(S), np.diff(run.offsets)), run.tick < n
    by = np.bincount(row[on] * W + run.writer[on], weights=run.delta[on] * later[run.tick[on]], minlength=S * W).reshape(S, W)
    unique = {}
    if getattr(run, "has_unique", False):
        # the recorder checks unique molecules after each tick, but a cell divides in its last one before that check: its
        # changes are recorded, and taken here (were they wrong, the total compared would say so: ``REST``)
        on = run.uniq_tick < (n if run.n_unique_ticks >= n - 1 else run.n_unique_ticks)
        d = (run.uniq_added[on] - run.uniq_removed[on]) * later[run.uniq_tick[on]]
        for t, name in enumerate(run.unique_types):
            m = run.uniq_type[on] == t
            unique[name] = (float(run.uniq_initial[t]) * w.sum(), np.bincount(run.uniq_writer[on][m], weights=d[m], minlength=W))
    return {"species": run.species_index, "initial": np.asarray(run.initial, float) * w.sum(), "by": by, "unique": unique,
            "paths": [x["path"].rsplit("/", 1)[-1] for x in run.writers], "labels": [x["label"] for x in run.writers]}


def forms(species: str, reg: "dict | None") -> tuple:
    """([(species, copies in it)], {machinery: copies in it}, whether it can be on promoters) of a molecule: itself, or
    for a total every form it is counted in."""
    if not species.endswith(SUFFIX):
        return [(species, 1.0)], {}, False
    e, reg = species[: -len(SUFFIX)], reg or {}
    if e in (reg.get("monomers") or {}):
        return reg["membership"].get(e, []), (reg.get("machinery") or {}).get(e) or {}, bool((reg.get("tf_parts") or {}).get(e))
    return ((reg.get("complex_membership") or {}).get(e, []), (reg.get("complex_machinery") or {}).get(e) or {},
            any(t["id"] == e for t in reg.get("tfs") or []))


def of_molecule(sh: dict, species: str, reg: "dict | None") -> dict:
    """{process: its share} of one molecule in one run, the initial count among them (``INITIAL``)."""
    mols, units, _ = forms(species, reg)
    first, by = 0.0, np.zeros(len(sh["paths"]))
    for s, k in mols:
        i = sh["species"].get(s)
        if i is not None and k:
            first, by = first + k * sh["initial"][i], by + k * sh["by"][i]
    for u, k in units.items():
        if u in sh["unique"] and k:
            first, by = first + k * sh["unique"][u][0], by + k * sh["unique"][u][1]
    out = {INITIAL: float(first)}
    for p, v in zip(sh["paths"], by):
        out[p] = out.get(p, 0.0) + float(v)
    return out


def explain(res: dict, species: str, read, value, reg: "dict | None" = None) -> dict:
    """One molecule's differences in a comparison's result (``comparisons.compute``), split. ``read(sample)`` gives a
    replicate's ``shares``, ``value(sample)`` its values as compared (the result keeps them rounded). Per contrast: the two variants' means, their difference and its parts, largest first; or
    ``missing``, the replicates that did not store changes by process."""
    i = res["molecules"].index(species) if species in res["molecules"] else None
    if i is None:
        raise KeyError(species)
    ok = {g["name"]: [x["ok"] for x in g["samples"]] for g in res["groups"]}
    labels, means, missing, at = {INITIAL: INITIAL}, {}, {}, {}
    for g in res["spec"]["groups"]:
        got, vals = [], []
        for x, good in zip(g["samples"], ok[g["name"]]):
            if not good:
                continue                                 # left out of the comparison too
            try:
                sh = read(x)
                vals.append(value(x).get(species))
            except (NoLedger, samples_mod.NotRecorded) as e:
                missing.setdefault(g["name"], []).append(
                    {"label": x.get("label") or x.get("run") or x.get("lineage"), "lineage": x.get("lineage"), "why": str(e)})
                continue
            labels.update(zip(sh["paths"], sh["labels"]))
            got.append(of_molecule(sh, species, reg))
        if got and g["name"] not in missing:
            at[g["name"]] = None if None in vals else float(np.mean(vals))
            means[g["name"]] = {k: float(np.mean([y.get(k, 0.0) for y in got])) for k in set().union(*got)}
    on_promoters = forms(species, reg)[2]
    out = []
    for k, c in enumerate(res["contrasts"]):
        w = {g: v for g, v in c["weights"].items() if v}
        lack = [m for g in w for m in missing.get(g, [])]
        row = {"name": c["name"], "differs": bool(res["differs"][k][i])}
        if lack or any(g not in means or at.get(g) is None for g in w):
            out.append(dict(row, missing=lack))
            continue
        diff = sum(v * at[g] for g, v in w.items())
        parts = {p: sum(v * means[g].get(p, 0.0) for g, v in w.items()) for p in set().union(*(means[g] for g in w))}
        rest = diff - sum(parts.values())
        big = max([abs(v) for v in parts.values()] + [abs(diff)])
        if abs(rest) > max(1e-6, 1e-5 * max([big] + [abs(at[g]) for g in w])):  # more than the sums' own rounding
            parts[PROMOTERS if on_promoters else REST] = rest
        terms = [{"key": p, "label": labels.get(p, p), "value": v, "process": p in labels and p != INITIAL}
                 for p, v in parts.items() if abs(v) > max(1e-9, 1e-9 * big)]
        terms.sort(key=lambda t: -abs(t["value"]))
        pair = sorted(w, key=w.get) if len(w) == 2 and sorted(w.values()) == [-1, 1] else None
        out.append(dict(row, difference=diff, terms=terms, **({"from": {"name": pair[0], "value": at[pair[0]]},
                                                               "to": {"name": pair[1], "value": at[pair[1]]}} if pair else {})))
    return {"species": species, "total": species.endswith(SUFFIX), "contrasts": out,
            "per": res["spec"]["value"]["per"], "at": res["spec"]["value"]["at"]}
