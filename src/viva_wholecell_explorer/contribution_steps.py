"""One level below a process's contribution to a difference (contributions.py): the steps that led to it.

* ``expression``: what made a protein or an RNA gene's RNA, as steps that multiply to the process's share, so their
  changes multiply to its change: gene copies x initiations per copy and minute x the generation time (the initiations)
  x, for a protein, the mRNA's mean lifetime x proteins made per mRNA and minute (for an RNA, RNAs made per initiation)
  x dilution (what one made is worth in the value compared: how long it was there, by the cell's volume).
  Each comes with what the run records upstream of it.
* ``subunits``: a complex's protein subunits, each with how many complexes its copies are enough for, and which of them is used up.
* ``reactions``: a metabolite's change by metabolism, split by reaction; what the listed reactions do not account for
  (the other terms of the flux-balance problem) is its own line. And its target concentration, where the model holds it at one.

Which of them a process has comes from the roles its model declares for it (``matching.ROLES``), never from its name.
"""
from __future__ import annotations

import numpy as np

from viva_wholecell_explorer import contributions as contrib_mod
from viva_wholecell_explorer.totals import SUFFIX

#: fewer initiations than this in a variant: its steps are mostly chance, and said to be
FEW = 20
#: a subunit limits a complex when at least this share of what its copies are enough for is there as the complex
SPENT = 0.9


def entity(species: str) -> str:
    return species.split("[")[0]


def kind_below(species: str, roles, reg: "dict | None") -> "str | None":
    """Which level there is below a process with these roles, for a molecule; None for none."""
    e, reg, roles = entity(species), reg or {}, set(roles or ())
    if e in (reg.get("monomers") or {}):
        return "expression" if "translation" in roles else None
    if e in (reg.get("complexes") or {}):
        return "subunits" if "complexation" in roles else None
    if e in (reg.get("rna_membership") or {}):
        return "expression" if roles & {"rna_processing", "transcription"} else None
    return "reactions" if "metabolism" in roles else None


def _mean(series, key, i) -> "float | None":
    if series is None or key not in series.a or i is None or i < 0:
        return None
    x, ok = series._series(key, i)
    return float(x[ok].mean()) if ok.any() else None


def _total(series, key, i) -> "float | None":
    if series is None or key not in series.a or i is None or i < 0:
        return None
    x, ok = series._series(key, i)
    return float(x[ok].sum()) if ok.any() else None


def made(run, species: str, process: str) -> float:
    """Copies of a species one process made over the run."""
    i = run.species_index.get(species)
    if i is None:
        return 0.0
    a, b = int(run.offsets[i]), int(run.offsets[i + 1])
    w = [k for k, x in enumerate(run.writers) if x["path"].rsplit("/", 1)[-1] == process]
    m = np.isin(run.writer[a:b], w) & (run.tick[a:b] < len(run.times)) & (run.delta[a:b] > 0)
    return float(run.delta[a:b][m].sum())


def minutes(run) -> float:
    t = np.asarray(run.times, float)
    return float(t[-1] - t[0] + (np.median(np.diff(t)) if len(t) > 1 else 0.0)) / 60.0


def own_forms(species: str, reg: dict) -> list:
    """The species a protein or RNA is itself, in each compartment, not the complexes it is in: what its synthesis makes."""
    e = entity(species)
    return [s for s, _ in ((reg.get("membership") or {}).get(e) or (reg.get("rna_membership") or {}).get(e) or []) if entity(s) == e]


def mostly_dilution(a: list, b: list) -> "dict | None":
    """Whether a synthesis's share changed more by what each copy made is worth (its dilution) than by how many were made:
    {"ratio": the dilution's, "made": the copies'}, else None. ``a``, ``b``: each side's replicates, (share, copies made)."""
    if not a or not b:
        return None
    (s0, m0), (s1, m1) = np.mean(np.array(a, float), axis=0), np.mean(np.array(b, float), axis=0)
    if not min(s0, m0, s1, m1) > 0:
        return None
    made, ratio = m1 / m0, (s1 / m1) / (s0 / m0)
    d, m = np.log(ratio), np.log(made)
    return {"ratio": float(ratio), "made": float(made)} if abs(d) > abs(m) and abs(d) > np.log(1.05) else None


def expression(run, series, reg: dict, species: str, process: str, share: float) -> "dict | None":
    """One run's numbers behind a protein's or RNA's synthesis, or None when it did not record them."""
    e = entity(species)
    mon = (reg.get("monomers") or {}).get(e)
    c = mon["cistron"] if mon else (reg.get("cistron_index") or {}).get(e)
    if c is None:
        return None
    own = own_forms(species, reg)
    out = {"copies": _mean(series, "c_copies", c), "initiations": _total(series, "c_init", c), "minutes": minutes(run),
           "made": sum(made(run, s, process) for s in own), "share": share}
    if mon:
        out["mrna"] = _mean(series, "mrna", reg["cistrons"][c]["mrna_pos"])
    return None if any(v is None for v in out.values()) else out


#: the steps, each a ratio of two of ``expression``'s products: they telescope to the share
def chain(x: dict) -> "list | None":
    """[(key, label, unit, value)]; None when a step has nothing to divide by (no initiation, no mRNA, none made)."""
    if not (x["copies"] > 0 and x["initiations"] > 0 and x["made"] > 0 and x["share"] > 0 and x.get("mrna", 1) > 0):
        return None
    t = x["minutes"]
    out = [("copies", "gene copies", "", x["copies"]),
           ("initiation", "initiations per gene copy", "per min", x["initiations"] / x["copies"] / t),
           ("duration", "generation time", "min", t)]
    if "mrna" in x:
        out += [("mrna", "mRNA lifetime", "min", x["mrna"] * t / x["initiations"]),
                ("translation", "proteins made per mRNA", "per min", x["made"] / (x["mrna"] * t))]
    else:
        out += [("yield", "RNAs made per initiation", "", x["made"] / x["initiations"])]
    return out + [("dilution", "weight of each copy", "", x["share"] / x["made"])]       # higher: less dilution


def _avg(xs: list) -> dict:
    return {k: float(np.mean([x[k] for x in xs])) for k in xs[0]}


def counts(a: list, b: list, x: dict, y: dict) -> dict:
    """What was recorded, where a step has nothing to divide by: the counts themselves, what is missing and from which
    side, and ``most``, the initiations of the side with more when even that is few (mostly chance)."""
    rows = [("copies", "gene copies (mean)"), ("initiations", "initiations"), *([("mrna", "mRNA (mean)")] if "mrna" in x else []),
            ("made", "proteins made" if "mrna" in x else "RNAs made")]
    lacks = next(((what, [s for s, v in (("from", x), ("to", y)) if not v[k] > 0])
                  for k, what in (("copies", "gene copy"), ("initiations", "initiation"), ("mrna", "mRNA"), ("made", "copy made"))
                  if k in x and not (x[k] > 0 and y[k] > 0)), None)
    most = max(sum(r["initiations"] for r in a), sum(r["initiations"] for r in b))
    return {"counts": [{"key": k, "label": lab, "from": x[k], "to": y[k]} for k, lab in rows],
            "lacks": {"what": lacks[0], "in": lacks[1]} if lacks else None, "most": round(most) if most < FEW else None}


def compare_chain(a: list, b: list) -> "dict | None":
    """The steps of two variants (each a list of its replicates' ``expression``): a reference's, then the other's."""
    if not a or not b or None in a or None in b:
        return None
    x, y = _avg(a), _avg(b)
    p, q = chain(x), chain(y)
    if p is None or q is None:
        return counts(a, b, x, y)
    steps = [{"key": k, "label": lab, "unit": u, "from": v, "to": w, "ratio": w / v} for (k, lab, u, v), (_, _, _, w) in zip(p, q)]
    least = min(sum(r["initiations"] for r in a), sum(r["initiations"] for r in b))
    return {"steps": steps, "ratio": y["share"] / x["share"], "few": round(least) if least < FEW else None}


def upstream(run, series, reg: dict, species: str, ppgpp: "tuple | None" = None) -> dict:
    """What one run recorded upstream of a gene's steps: {step: [(key, label, unit, value, the page it has or None)]}.
    For its initiations, the factors with an effect on its units (bound copies per promoter), ppGpp where a unit responds
    to it, and all the cell's initiations, which it competes for; for a protein's translation, the ribosomes on its mRNA
    and all that translate."""
    e, out = entity(species), {"initiation": [], "translation": []}
    mon = (reg.get("monomers") or {}).get(e)
    c = mon["cistron"] if mon else (reg.get("cistron_index") or {}).get(e)
    if c is None or series is None:
        return out
    tus, bound, of = reg["cistrons"][c]["tus"], {}, {}
    for u in tus:
        got = series.tu_bound(u)
        for x in reg["tus"][u]["tfs"]:
            if not x.get("delta") or got is None:                 # no effect on this unit, or binding not recorded
                continue
            b = got.get(x["tf"]) or {}
            bound[x["tf"]] = bound.get(x["tf"], 0.0) + float(b.get("copies", 0.0))
            of[x["tf"]] = of.get(x["tf"], 0.0) + (_mean(series, "copies", u) or 0.0)
    for j, v in bound.items():
        tf = reg["tfs"][j]
        name = tf.get("gene") or tf["id"]
        sign = sum(x["delta"] for u in tus for x in reg["tus"][u]["tfs"] if x["tf"] == j)
        if of[j]:
            out["initiation"].append((f"tf:{j}", f"{name[:1].upper() + name[1:]} bound per promoter ({'activates' if sign > 0 else 'represses'})",
                                      "", v / of[j], tf["id"]))
    if ppgpp is not None and any(reg["tus"][u].get("ppgpp_fold") for u in tus):
        out["initiation"].append(("ppgpp", "ppGpp", ppgpp[1], ppgpp[0], None))
    if "init" in series.a:
        ok = series.valid["init"][series.rows] & (series.rows >= 0)
        out["initiation"].append(("all_starts", "all the cell's initiations", "per min",
                                  float(np.asarray(series.a["init"][:, series.rows[ok]]).sum()) / minutes(run), None))
    if mon and "p_ribo" in series.a:
        r, m = _mean(series, "p_ribo", mon["index"]), _mean(series, "mrna", reg["cistrons"][c]["mrna_pos"])
        if r is not None and m:
            out["translation"].append(("ribosomes", "ribosomes on each mRNA", "", r / m, None))
        ok = series.valid["p_ribo"][series.rows] & (series.rows >= 0)
        out["translation"].append(("all_ribosomes", "all translating ribosomes", "per cell",
                                   float(np.asarray(series.a["p_ribo"][:, series.rows[ok]]).sum()) / max(1, int(ok.sum())), None))
    return out


def pair_upstream(a: list, b: list) -> dict:
    """``upstream`` of two variants' replicates, averaged and side by side: {step: [{key, label, unit, from, to, id}]}."""
    out = {}
    for step in a[0] if a else ():
        rows, sides = {}, (a, b)
        for s, side in enumerate(sides):
            for r in side:
                for key, label, unit, v, page in r[step]:
                    rows.setdefault(key, {"key": key, "label": label, "unit": unit, "id": page, "v": ([], [])})["v"][s].append(v)
        out[step] = [dict({k: x[k] for k in ("key", "label", "unit", "id")}, **{"from": float(np.mean(x["v"][0])), "to": float(np.mean(x["v"][1]))})
                     for x in rows.values() if len(x["v"][0]) == len(a) and len(x["v"][1]) == len(b)]
    return out


def subunits(values_a: list, values_b: list, reg: dict, species: str) -> dict:
    """A complex's protein subunits: how many complexes each one's copies are enough for, in the two variants (their
    replicates' values, as compared), beside the complexes there are. ``limits_from``, ``limits_to``: the scarcest, when
    it is used up (``SPENT``); when none is, something not listed limits the complex. ``rna``: whether it has RNA parts."""
    def mean(vs, key):
        got = [v.get(key) for v in vs]
        return None if not got or None in got else float(np.mean(got))
    e = entity(species)
    rows = [{"id": x["monomer"], "n": float(x["n"]), **{side: None if v is None else v / float(x["n"]) for side, v in
             (("from", mean(values_a, x["monomer"] + SUFFIX)), ("to", mean(values_b, x["monomer"] + SUFFIX)))}}
            for x in reg["complexes"][e]]
    itself = {}
    for side, vs in (("from", values_a), ("to", values_b)):
        itself[side] = mean(vs, e + SUFFIX) if mean(vs, e + SUFFIX) is not None else mean(vs, species)
        if itself[side] is not None and all(r[side] is not None for r in rows):
            low = min(r[side] for r in rows)
            for r in rows:
                if r[side] <= low * (1 + 1e-9) and itself[side] >= SPENT * low > 0:
                    r[f"limits_{side}"] = True
    rows.sort(key=lambda r: min(v for v in (r["from"], r["to"], np.inf) if v is not None))
    return {"rows": rows, "itself": itself,
            "rna": any(entity(s) == e and k for m in (reg.get("rna_membership") or {}).values() for s, k in m)}


def reactions(fluxes, species: str, weight: np.ndarray) -> "dict | None":
    """{reaction: its part of metabolism's share of a species} in one run: each reaction's change at each tick, weighted
    as the counts are (``contributions.weights``); ``contributions.REST`` for what they do not account for."""
    got = fluxes.per_tick(species)
    if got is None:
        return None
    if not all(np.isfinite(v).all() for v in (*got["reactions"].values(), got["exchange"])):
        return None                                          # a step not recorded: its parts would not be the whole
    later = np.cumsum(weight[::-1])[::-1]
    out = {k: float((v * later).sum()) for k, v in got["reactions"].items()}
    if got["exchange"].any():
        out["exchange"] = float((got["exchange"] * later).sum())
    if got["recorded"] is not None:
        out[contrib_mod.REST] = float((got["recorded"] * later).sum()) - sum(out.values())
    return out
