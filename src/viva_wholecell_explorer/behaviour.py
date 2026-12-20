"""Which molecules Compare with and Multiseed mark on the pages and lists.

The two sides are compared as Compare variants compares two variants -- the same values, test and criteria
(comparison_routes.side_marks, comparisons.compute) -- and the molecules it shows as different
(comparisons.differing) are the ones marked here. Nothing is decided in this module: it words the results.
"""
from __future__ import annotations

from viva_wholecell_explorer.totals import SUFFIX


def _n(x: float) -> str:
    """A value as people read it: 16,200 / 32 / 9.1 / 0.38."""
    return f"{x:,.0f}" if abs(x) >= 100 else f"{x:.2g}" if abs(x) < 10 else f"{x:.0f}"


def entity_of_species(species: str) -> str:
    return species.split("[")[0]


def _line(res: dict, i: int, gone: set) -> str:
    """One molecule's comparison in words: this side against the compared one (the reference)."""
    here, there = (res["means"][j][i] for j in (0, 1))
    unit = "molecules/µm³" if res["spec"]["value"]["per"] == "um3" else "molecules per cell"
    side = lambda v: "not recorded" if v is None else _n(v)                      # noqa: E731
    lfc, status, q = res["lfc"][0][i], res["status"][0][i], res["q"][0][i]
    lo, hi = res["ci"][0][i]
    s = res["molecules"][i]
    out = [f"{'total copies' if s.endswith(SUFFIX) else s}: mean {side(here)} vs {side(there)} {unit} (reference)"]
    if status == "too rare":
        return "; ".join(out + [f"not tested: below the minimum abundance ({res['min_mean']:g})"])
    if lfc is not None:
        out.append(f"log2 fold change {lfc:+.2f}" + (f" (95% CI {lo:+.2f} to {hi:+.2f})" if lo is not None else "")
                   + (f", q = {q:.2g}" if q is not None else ""))
    if i in gone:
        out.append(f"{'◆' if status == 'tested' else '◇'} absent {'here' if here == 0 else 'in the reference'}")
    if status == "not tested":
        out.append("not tested (one replicate)")
    elif status == "missing":
        out.append("not recorded on one side")
    return "; ".join(out)


def how(res: dict) -> str:
    """How the two sides were compared, in one line for the pages that carry the marks (the opened comparison has
    the whole methods)."""
    from viva_wholecell_explorer.samples import describe_brief
    sides = res["groups"]
    value = describe_brief(res["spec"]["value"], not any(s["key"].startswith("lineage:") for g in sides for s in g["samples"] if s["ok"]))
    n = f"n = {sides[0]['n']} vs {sides[1]['n']}"
    differ = (res.get("versions") or {}).get("brief")
    more = f" {differ}" if differ else ""
    if res["contrasts"][0]["tested"]:
        return f"{value}; {n}; moderated t-test, q < {res['alpha']:g}.{more}"
    return f"{value}; {n}, not tested: at least 2-fold apart, which may reflect seed-to-seed variation.{more}"


def key_rows(value: str, n: tuple, tested: bool, test: str, alpha: float) -> list:
    """The same as ``how``, as [label, text, hover or None] for the key beside a marked list."""
    return [["Value", value, None], ["Replicates", f"{n[0]} vs {n[1]}", "this side vs the compared side"],
            ["Criterion", f"{test}, q < {alpha:g}", None] if tested else
            ["Criterion", "at least 2-fold apart; not tested", "One replicate a side: the differences may reflect seed-to-seed variation"]]


def key(res: dict) -> list:
    from viva_wholecell_explorer.samples import describe_brief
    sides = res["groups"]
    runs = not any(s["key"].startswith("lineage:") for g in sides for s in g["samples"] if s["ok"])
    return key_rows(describe_brief(res["spec"]["value"], runs).replace(" (equal weight)", ""), (sides[0]["n"], sides[1]["n"]),
                    bool(res["contrasts"][0]["tested"]), "moderated t-test", res["alpha"])


def marks(res: dict, index=None) -> dict:
    """entity id -> {"differs": whether any of its species does, "tested": whether a test says so, "up" and "one": whether
    the one that changes most increased, and is on one side only, "lines": one line per species compared, those
    that differ only when some do}, and the gene symbol's key (a TF row finds its protein by gene)."""
    gone = set((res.get("on_off") or [[]])[0])
    by: dict = {}
    for i, s in enumerate(res["molecules"]):
        by.setdefault(entity_of_species(s), []).append(i)
    out: dict = {}
    for e, rows in by.items():
        hit = [i for i in rows if res["differs"][0][i]]
        top = max(hit, key=lambda i: abs(res["lfc"][0][i]), default=None)
        out[e] = {"differs": bool(hit), "tested": any(res["call"][0][i] for i in hit),
                  "up": bool(hit) and res["differs"][0][top] > 0, "one": bool(hit) and top in gone, "lines": [_line(res, i, gone) for i in (hit or rows)]}
    if index is not None:
        for e in list(out):
            sym = ((index.entries.get(e) or {}).get("gene") or {}).get("symbol")
            if sym and (out[e]["differs"] or f"gene:{sym.lower()}" not in out):
                out[f"gene:{sym.lower()}"] = out[e]
    return out
