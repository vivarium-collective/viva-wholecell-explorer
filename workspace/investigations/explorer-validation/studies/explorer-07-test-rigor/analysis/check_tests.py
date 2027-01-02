"""Find tests that could not fail whatever the Explorer did. Reads the test files; runs nothing.

    python check_tests.py <folder holding the frozen Explorer>      writes suspect_tests.json

A test is suspect if nothing in it, or in a helper of the test files it calls, can fail it: no assert, pytest.raises,
pytest.fail, raise, or wait in the browser that gives up; if an assert is always true; if a failed assert is swallowed; or
if every assert is inside a loop or an `if` that may never be entered. Each suspect is then read by a person, who writes
in tests_read.yaml whether it can fail, and why.
"""
import ast
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
WAITS = ("wait_for", "expect", "raises", "fail", "check_call", "assert_")


def always_true(t) -> bool:
    if isinstance(t, ast.Constant):
        return bool(t.value)
    if isinstance(t, ast.Tuple):
        return bool(t.elts)
    if isinstance(t, ast.BoolOp) and isinstance(t.op, ast.Or):
        return any(always_true(v) for v in t.values)
    return isinstance(t, ast.Compare) and len(t.ops) == 1 and isinstance(t.ops[0], (ast.Eq, ast.Is, ast.LtE, ast.GtE)) \
        and ast.dump(t.left) == ast.dump(t.comparators[0]) and not any(isinstance(x, ast.Call) for x in ast.walk(t))


def main() -> None:
    root, helpers, tests = Path(sys.argv[1]), {}, []
    for f in sorted((root / "tests").glob("*.py")):
        for n in ast.walk(ast.parse(f.read_text())):
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
                (tests if n.name.startswith("test_") and f.name.startswith("test_") else helpers.setdefault(n.name, [])).append((f.name, n))

    def can_fail(n, seen=()) -> bool:
        for x in ast.walk(n):
            if isinstance(x, ast.Raise) or (isinstance(x, ast.Assert) and not always_true(x.test)):
                return True
            if isinstance(x, ast.Call):
                name = x.func.attr if isinstance(x.func, ast.Attribute) else getattr(x.func, "id", "")
                if name.startswith(WAITS) or (name in helpers and name not in seen
                                              and any(can_fail(h, (*seen, name)) for _, h in helpers[name])):
                    return True
        return False

    suspects = []
    for f, n in tests:
        why = [] if can_fail(n) else ["nothing in it can fail"]
        if any(isinstance(x, ast.Assert) and always_true(x.test) for x in ast.walk(n)):
            why.append("an assert that is always true")
        for x in ast.walk(n):
            if isinstance(x, ast.Try) and any(isinstance(y, ast.Assert) for b in x.body for y in ast.walk(b)) and any(
                    h.type is None or "Exception" in ast.unparse(h.type) or "AssertionError" in ast.unparse(h.type) for h in x.handlers):
                why.append("a failed assert may be swallowed")
        bodies = [s for s in n.body if not isinstance(s, (ast.For, ast.If, ast.While, ast.FunctionDef))]
        if not why and not any(can_fail(s) for s in bodies):
            why.append("every check is inside a loop or an if that may never be entered")
        if why:
            suspects.append({"test": f"tests/{f}::{n.name}", "line": n.lineno, "why": sorted(set(why))})
    (HERE / "suspect_tests.json").write_text(json.dumps({"tests": len(tests), "suspects": suspects}, indent=1) + "\n")
    print(f"{len(tests)} tests read, {len(suspects)} to be read by a person")


if __name__ == "__main__":
    main()
