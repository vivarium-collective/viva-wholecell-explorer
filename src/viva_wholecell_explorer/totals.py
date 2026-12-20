"""Every copy of each protein -- free, in complexes, in active machinery, bound to promoters -- for a comparison.

A bulk count is the free copies only: a protein taken up into a complex would look decreased. The model's own
listener gives the totals (its column is declared in the model's ``whole_cell`` module, ``TOTALS``), and each one is
cross-checked every time against the sum of the protein's forms, which the same output records on its own: exactly,
for a protein found only free and in complexes; to within 1%, for one also in machinery or on promoters. A protein
whose total fails (v2ecoli's listener unpacks DnaA-ATP hydrolysis as if phosphate held DnaA) takes the sum of its
forms instead. One that cannot be checked or summed has no total, and is named.

Everything is linear in the counts, so it holds alike for a mean, a value at birth or a concentration.
"""
from __future__ import annotations

import numpy as np

SUFFIX = "[total]"
#: what a run must show for its listener's order to be the model's: this share of the plain proteins exactly right
AGREE = 0.95


def wanted(decl: "dict | None", reg: dict) -> list:
    """[(recorded column, the name of each of its numbers, how to read it)] beside the molecule counts."""
    if not decl or not reg.get("membership"):
        return []
    units = sorted({u for m in (reg.get("machinery") or {}).values() for u in m})
    return ([(decl["column"], [f"total:{m}" for m in reg["monomers"]], None)]
            + [(c, [f"bound{k}:{t['id']}" for t in reg["tfs"]], how) for k, (c, how) in enumerate(decl.get("bound") or []) if reg.get("tfs")]
            + ([(decl["machinery"].format(u), [f"unit:{u}"], None) for u in units] if decl.get("machinery") else []))


def split(values: dict) -> tuple:
    """(molecule counts, the rest) of values read with ``wanted``."""
    extra = {k: v for k, v in values.items() if k.startswith(("total:", "bound", "unit:"))}
    return {k: v for k, v in values.items() if k not in extra}, extra


def protein_totals(values: dict, extra: dict, reg: dict) -> tuple:
    """(protein id + SUFFIX -> total, {"listener": how many are the listener's, "summed": ids summed from their forms,
    "none": ids with no total}); ({}, None) when this sample does not record what it takes."""
    mem, mach, parts, tfs = (reg.get(k) or {} for k in ("membership", "machinery", "tf_parts", "tfs"))
    get = lambda k: (lambda v: v if v is not None and np.isfinite(v) else None)(extra.get(k))      # noqa: E731
    forms = {}
    for m in reg.get("monomers") or {}:
        f = [(s, k) for s, k in mem.get(m, []) if k]
        if f and all(s in values for s, _ in f):
            forms[m] = float(sum(k * values[s] for s, k in f))
    if not forms:
        return {}, None
    same = lambda a, b, loose: abs(a - b) <= (max(0.5, 0.01 * b) if loose else 1e-6 * max(1.0, b))      # noqa: E731
    plain = [m for m in forms if not mach.get(m) and not parts.get(m)]
    right = [same(get(f"total:{m}"), forms[m], False) for m in plain if get(f"total:{m}") is not None]
    trusted = bool(right) and np.mean(right) >= AGREE          # else its numbers are in another model's order
    # active machinery a run did not count: what its proteins' totals agree it must be
    units = {}
    for u in {u for x in mach.values() for u in x}:
        units[u] = get(f"unit:{u}")
        if units[u] is None and trusted:
            left = [(get(f"total:{m}") - forms[m]) / mach[m][u] for m in forms
                    if list(mach.get(m) or {}) == [u] and not parts.get(m) and get(f"total:{m}") is not None]
            if len(left) >= 3 and np.median(left) >= 0:
                units[u] = float(np.median(left))
    # copies bound to promoters: the first record that agrees with the totals of the proteins found nowhere else
    # beyond their counted forms. Without such a record, none of these proteins has a total
    bound: dict = {}
    for n in sorted({k.split(":", 1)[0] for k in extra if k.startswith("bound")}):
        of = {j: get(f"{n}:{t['id']}") for j, t in enumerate(tfs or [])}
        seen = [same(get(f"total:{m}"), forms[m] + sum(k * of[j] for j, k in parts[m]), True) for m in parts
                if m in forms and not mach.get(m) and get(f"total:{m}") is not None and all(of[j] is not None for j, _ in parts[m])
                and get(f"total:{m}") > forms[m] + 0.5]                 # with copies on promoters to check it by
        if trusted and len(seen) >= 3 and np.mean(seen) >= 0.8:
            bound = of
            break
    out, how = {}, {"listener": 0, "summed": [], "none": []}
    for m in reg.get("monomers") or {}:
        own = forms.get(m)
        more = ([units.get(u) if k else 0.0 for u, k in (mach.get(m) or {}).items()]
                + [bound.get(j) for j, _ in parts.get(m, [])])
        if own is None or any(x is None for x in more):
            how["none"].append(m)
            continue
        own += sum(x * k for x, k in zip(more, [*(mach.get(m) or {}).values(), *(k for _, k in parts.get(m, []))]))
        said = get(f"total:{m}") if trusted else None
        ok = said is not None and same(said, own, bool(more))
        out[m + SUFFIX] = said if ok else own
        if ok:
            how["listener"] += 1
        else:
            how["summed"].append(m)
    return out, how
