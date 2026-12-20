"""Which version of the model each replicate of a comparison ran, and whether that differs between its variants.

A run records the commit of the code it ran. Two commits are the same model when none of the model's own code (``CODE``
in its ``whole_cell`` module; everything in the checkout when it declares none) changed between them, so a change of
documentation is no difference. Differences of parameters, medium or ParCa build are not looked at: they are usually
what a comparison is about.
"""
from __future__ import annotations

import json
from datetime import datetime
from functools import lru_cache
from pathlib import Path

from viva_wholecell_explorer import replays
from viva_wholecell_explorer.checkout import NoCheckout


def _identity(folder: Path) -> dict:
    """What a runner wrote in ``folder`` about the run: run_identity.json, or the same in its summary."""
    try:
        rid = json.loads((folder / "run_identity.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        rid = replays.run_config_of(folder).get("run_identity")
    return rid if isinstance(rid, dict) else {}


def of_lineage(lineage) -> "dict | None":
    """{"commit", "dirty", "diff", "saved"} of a lineage ("diff": the fingerprint of its uncommitted changes; "saved":
    that of the copy its runner saved of them, made another way, so the two are never compared): its folder's record or, for one seed's folder in a full history, the
    nearest above it up to the runner's own folder; None when none is recorded."""
    d = Path(lineage)
    up = [d]
    if "history" in d.parts:                     # .../<runner's folder>/[<id>/]history/experiment_id=E/variant=V/lineage_seed=S
        at = next(p for p in d.parents if p.name == "history")
        up = [d, *[p for p in d.parents if at in p.parents or p == at], *list(at.parents)[:2]]
    exp = next((p.split("=", 1)[1] for p in d.parts if p.startswith("experiment_id=")), None)
    for folder in up:
        rid = _identity(folder)
        said = (rid.get("design") or {}).get("experiment_id")
        code = rid.get("code") or {}
        if code.get("commit") and not (exp and said and said != exp):           # another experiment's record
            return {"commit": code["commit"], "dirty": code.get("dirty"), "diff": code.get("diff_sha256"),
                    "saved": (replays.run_config_of(folder).get("code_snapshot") or {}).get("diff_sha256")}
    return None


def of(h, x: dict) -> "dict | None":
    """A replicate's version: a lineage's or a recorded run's. A recording does not say whether there were uncommitted
    changes ("dirty" None); a replay does, and its code's folder is named by the saved copy (replays.prepare_code)."""
    if x.get("lineage"):
        return of_lineage(x["lineage"])
    run = h._run({"run": x["run"]})
    meta = getattr(run, "meta", None) or {}
    code = (meta.get("replay") or {}).get("code") or {}
    if code.get("commit"):
        return {"commit": code["commit"], "dirty": code.get("dirty"), "diff": None,
                "saved": (Path(code.get("root") or "").name.split("_", 1)[1:] or [None])[0]}
    commit = meta.get("git_commit")
    return {"commit": commit, "dirty": None, "diff": None, "saved": None} if commit else None


def _git(*args) -> "str | None":
    """git in the model's checkout; None without one: the commits are then said, and what changed is not known."""
    try:
        return replays._git(*args)
    except NoCheckout:
        return None


def _known(commit: str) -> bool:
    return _git("cat-file", "-e", f"{commit}^{{commit}}") is not None


@lru_cache(maxsize=256)
def between(a: str, b: str, paths: tuple) -> "int | None":
    """How many commits changed the model's code between two commits: 0 when it is the same code, None when the model's
    checkout does not have both. ``paths`` that either commit lacks are another model's: then everything counts."""
    if a == b:
        return 0
    if not (_known(a) and _known(b)):
        return None
    plain = [p for p in paths if not p.startswith(":")]
    if not plain or any(not (_git("ls-tree", c, "--", *plain) or "").strip() for c in (a, b)):
        paths = ()
    names = _git("diff", "--name-only", a, b, "--", *paths)
    if names is None:
        return None
    if not names.strip():
        return 0
    n = _git("rev-list", "--count", "--no-merges", f"{a}...{b}", "--", *paths)
    return max(1, int(n)) if n and n.strip().isdigit() else None


def same(a: dict, b: dict, paths: tuple) -> bool:
    """Whether two versions are the same model, as far as they say: uncommitted changes count when one of them says
    it had some and the other says it had none, or others."""
    if between(a["commit"], b["commit"], paths) != 0:
        return False
    if a["dirty"] is None or b["dirty"] is None:             # one did not record it: nothing says they differ
        return True
    if not (a["dirty"] and b["dirty"]):
        return bool(a["dirty"]) == bool(b["dirty"])
    both = [(a[k], b[k]) for k in ("diff", "saved") if a.get(k) and b.get(k)]
    return not both or any(x[:8] == y[:8] for x, y in both)


@lru_cache(maxsize=256)
def _day(commit: str) -> str:
    try:
        return datetime.strptime((_git("show", "-s", "--format=%cs", commit) or "").strip(), "%Y-%m-%d").strftime("%-d %b %Y")
    except ValueError:
        return ""


def word(v: "dict | None") -> str:
    if v is None:
        return "not recorded"
    more = [x for x in (_day(v["commit"]), "with uncommitted changes" if v["dirty"] else "") if x]
    return v["commit"][:9] + (f" ({', '.join(more)})" if more else "")


def check(groups: list, contrasts: list, paths=()) -> dict:
    """``groups``: [(variant, its replicates' versions)]; ``contrasts``: [(name, the variants it compares)].
    {"row": the methods' line, None when no replicate recorded a version; "warning": what differs and in which
    contrasts, None when nothing does; "brief": the same in a few words; "affected": those contrasts' names}."""
    paths = tuple(paths)
    if not any(v for _, vs in groups for v in vs):
        return {"row": None, "warning": None, "brief": None, "affected": []}
    said: dict = {}                              # version in words -> the variants with it
    for g, vs in groups:
        for w in dict.fromkeys(map(word, vs)):
            said.setdefault(w, []).append(g)
    row = (next(iter(said)) + " in every replicate" if len(said) == 1
           else "; ".join(f"{', '.join(gs)}: {w}" for w, gs in said.items()))
    of_group = {g: [v for v in vs if v] for g, vs in groups}
    pairs, affected = [], []
    for name, used in contrasts:
        vs = [v for g in used for v in of_group.get(g, [])]
        apart = [(a, b) for i, a in enumerate(vs) for b in vs[i + 1:] if not same(a, b, paths)]
        if apart:
            affected.append(name)
            pairs += apart
    if not pairs:
        return {"row": row, "warning": None, "brief": None, "affected": []}
    gaps = [between(a["commit"], b["commit"], paths) for a, b in pairs]
    if any(gaps):
        n = max(x for x in gaps if x)
        what = f"the model's code changed between them ({n:,} commit{'s' if n != 1 else ''})"
    elif None in gaps:
        what = "they ran different commits, which the model's checkout does not have, so what changed is not known"
    else:
        what = "they ran the same commit, with different uncommitted changes"
    where = "" if len(affected) == len(contrasts) else f" Affected: {', '.join(affected)}."
    return {"row": row, "affected": affected, "brief": "Model versions differ: part of the difference may come from the model.",
            "warning": f"Model versions differ between replicates: {what}. Part of the differences below may come from the "
                       f"model rather than the variants.{where}"}
