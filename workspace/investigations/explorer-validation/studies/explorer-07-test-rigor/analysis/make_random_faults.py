"""Draw the study's random faults: small changes at random places in the numerical modules, from a fixed seed.

    python make_random_faults.py <folder holding the frozen Explorer>      writes random_faults.json
"""
import ast
import json
import os
import random
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent / os.environ.get("STUDY7_ROUND", "")       # as in run_faults.py
SWAP = {ast.Lt: "<=", ast.LtE: "<", ast.Gt: ">=", ast.GtE: ">", ast.Eq: "!=", ast.NotEq: "==", ast.Is: "is not", ast.IsNot: "is",
        ast.In: "not in", ast.NotIn: "in", ast.Add: "-", ast.Sub: "+", ast.Mult: "/", ast.Div: "*", ast.FloorDiv: "/",
        ast.And: "or", ast.Or: "and"}
CALL = {"min": "max", "max": "min", "any": "all", "all": "any"}


def sites(src: str) -> list[tuple[int, int, str, str]]:
    """Each place a fault can go: (start, end, new text, what it is), as character offsets."""
    tree, lines = ast.parse(src), src.splitlines(keepends=True)
    starts = [0]
    for line in lines:
        starts.append(starts[-1] + len(line))
    at = lambda ln, col: starts[ln - 1] + len(lines[ln - 1].encode()[:col].decode())
    span = lambda n: (at(n.lineno, n.col_offset), at(n.end_lineno, n.end_col_offset))
    skip = set()
    for n in ast.walk(tree):                       # not in text, type hints or the command line's own code
        if isinstance(n, ast.JoinedStr) or (isinstance(n, ast.If) and "__name__" in ast.unparse(n.test)) \
                or (isinstance(n, ast.FunctionDef) and n.name == "main"):
            skip |= {id(x) for x in ast.walk(n)}
        for hint in (getattr(n, "annotation", None), getattr(n, "returns", None)):
            if hint is not None:
                skip |= {id(x) for x in ast.walk(hint)}
    out = []

    def between(a, b, op):                          # the operator between two operands: only blanks and brackets beside it
        lo, hi = span(a)[1], span(b)[0]
        gap = src[lo:hi]
        text = gap.strip(" ()\n\\\t")
        if text and "#" not in gap and "\n" not in text:
            i = lo + gap.index(text)
            out.append((i, i + len(text), SWAP[type(op)], f"{type(op).__name__}: {text} -> {SWAP[type(op)]}"))

    for n in ast.walk(tree):
        if id(n) in skip:
            continue
        if isinstance(n, ast.Compare):
            for a, op, b in zip([n.left, *n.comparators], n.ops, n.comparators):
                between(a, b, op)
        elif isinstance(n, ast.BinOp) and type(n.op) in SWAP:
            text = any(isinstance(x, ast.JoinedStr) or (isinstance(x, ast.Constant) and isinstance(x.value, str)) for x in (n.left, n.right))
            if not text:
                between(n.left, n.right, n.op)
        elif isinstance(n, ast.BoolOp):
            for a, b in zip(n.values, n.values[1:]):
                between(a, b, n.op)
        elif isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.Not):
            i = span(n)[0]
            out.append((i, i + 4, "", "Not: removed")) if src[i:i + 4] == "not " else None
        elif isinstance(n, ast.Constant) and type(n.value) in (int, float):
            i, j = span(n)
            new = repr(n.value + 1)
            out.append((i, j, new, f"Number: {src[i:j]} -> {new}"))
        elif isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in CALL:
            i, j = span(n.func)
            out.append((i, j, CALL[n.func.id], f"Call: {n.func.id} -> {CALL[n.func.id]}"))
    return sorted(set(out))


def known(plan: dict, file: str, src: str) -> list[tuple[int, int]]:
    """Where the faults of earlier rounds are in this file: no new one goes there."""
    out = []
    for n in plan.get("not_the_places_of", []):
        for f in json.loads((HERE / n).read_text()):
            if f["file"] == file:
                i = f["start"] if "start" in f else src.index(f["old"])
                if src[i:i + len(f["old"])] != f["old"]:
                    raise ValueError(f"{f['id']}: the code at its place has changed")
                out.append((i, i + len(f["old"])))
    return out


def main() -> None:
    root, plan = Path(sys.argv[1]), yaml.safe_load((HERE / "plan.yaml").read_text())["random_faults"]
    rng, every = random.Random(plan["seed"]), {}
    for m in plan["modules"]:
        f = f"src/viva_wholecell_explorer/{m}.py"
        src = (root / f).read_text()
        every[f] = (src, [s for s in sites(src) if not any(s[0] < j and i < s[1] for i, j in known(plan, f, src))])

    def parses(f, s):
        try:
            compile(every[f][0][:s[0]] + s[2] + every[f][0][s[1]:], f, "exec")
            return True
        except (SyntaxError, ValueError):
            return False

    def draw(places, k):                            # k of them in random order, passing over any that would not parse
        rng.shuffle(places)
        out = []
        for f, s in places:
            if len(out) == k:
                break
            if parses(f, s):
                out.append((f, s))
        return out

    # a few from every module, then the rest from all places alike
    picked = [x for f, (_, g) in every.items() for x in draw([(f, s) for s in g], plan["at_least_per_module"])]
    taken = set(picked)
    picked += draw([(f, s) for f, (_, g) in every.items() for s in g if (f, s) not in taken], plan["number"] - len(picked))
    faults = []
    for k, (f, (i, j, new, what)) in enumerate(sorted(picked), 1):
        src = every[f][0]
        faults.append({"id": f"{plan.get('id_starts_with', 'R')}{k:03}", "class": "random", "file": f, "start": i, "end": j, "old": src[i:j], "new": new, "what": what,
                       "line": src.count("\n", 0, i) + 1, "text": src.splitlines()[src.count("\n", 0, i)].strip()})
    (HERE / "random_faults.json").write_text(json.dumps(faults, indent=1, ensure_ascii=False) + "\n")
    print(f"{len(faults)} faults from {sum(len(g) for _, g in every.values())} places in {len(every)} modules")


if __name__ == "__main__":
    main()
