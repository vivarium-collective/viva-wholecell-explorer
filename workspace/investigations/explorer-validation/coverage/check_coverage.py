"""Is everything in the Explorer checked by at least one study?

Reads the pages, server requests, chat tools, options, commands and README features out of the Explorer's own code
at a commit, and compares them with coverage.yaml. Fails if anything in the code is not on the list, if the list names
something the code no longer has, or if an entry lacks the studies its kind needs. It says what is planned to be
checked, not that it was: the results are in the studies.

    python check_coverage.py [--ref <commit or branch>]
"""
import argparse
import ast
import fnmatch
import re
import subprocess
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
PKG = "src/viva_wholecell_explorer"
# the studies every entry of a kind needs: 4 non-interference, 5 every item used on each model, 9 legibility
NEEDS = {"pages": {5, 9}, "page_functions": {5}, "requests": {4, 5}, "chat_tools": {3, 5}, "options": {5},
         "commands": {5}, "readme_features": {5}, "functions": {5}}


def from_code(ref: str) -> dict:
    root = subprocess.run(["git", "-C", str(HERE), "rev-parse", "--show-toplevel"], capture_output=True, text=True,
                          check=True).stdout.strip()

    def git(*a):
        return subprocess.run(["git", "-C", root, *a], capture_output=True, text=True, check=True).stdout

    html = git("show", f"{ref}:{PKG}/static/index.html")
    py = {p: git("show", f"{ref}:{p}") for p in git("ls-tree", "-r", "--name-only", ref, PKG).split() if p.endswith(".py")}
    start = html.index("\nfunction fromHash()")
    router = html[start:html.index("\n}\n", start)]
    pages = set(re.findall(r'hash === "#([a-z]+)"', router)) | set(re.findall(r"if \(/\^#([a-z]+)\\b", router)) \
        | set(re.findall(r'p\.(?:has|get)\("([a-z]+)"\)\)(?: return)? (?:return )?(?:show|\{)', router)) | {"start"}
    routes = {r for p, s in py.items() if p.endswith(("server.py", "comparison_routes.py"))
              for r in re.findall(r'"(/api/[a-zA-Z_./-]+|/mcp)"', s)}
    tools = next(ast.literal_eval(ast.Expression(ast.List([k for k in n.value.keys], ast.Load())))
                 for n in ast.parse(py[f"{PKG}/ask.py"]).body if isinstance(n, (ast.Assign, ast.AnnAssign))
                 and "TOOLS" in ast.unparse(n.targets[0] if isinstance(n, ast.Assign) else n.target))
    server = "\n".join(line.split("#")[0] for line in py[f"{PKG}/server.py"].splitlines())
    readme = git("show", f"{ref}:README.md")
    table = readme[readme.index("## Features"):readme.index("## Quick start")]
    return {"pages": pages,
            "page_functions": set(re.findall(r"^(?:async )?function (show[A-Z]\w*)\(", html, re.M)),
            "requests": routes, "chat_tools": set(tools),
            "options": set(re.findall(r'add_argument\("(--[a-z-]+)"', server)),
            "commands": {Path(p).stem for p, s in py.items() if "argparse.ArgumentParser" in s and '__name__ == "__main__"' in s},
            "readme_features": set(re.findall(r"^\| \*\*(.+?)\*\*", table, re.M))}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ref", default="HEAD")
    code, listed = from_code(ap.parse_args().ref), yaml.safe_load((HERE / "coverage.yaml").read_text())
    known = {int(p.name.split("-")[1]) for p in (HERE.parent / "studies").iterdir() if p.is_dir()}
    problems = []
    for kind, needs in NEEDS.items():
        entries, found = listed[kind], code.get(kind)
        for name, studies in entries.items():
            if set(studies) - known:
                problems.append(f"{kind}: {name} names a study that does not exist")
            if needs - set(studies):
                problems.append(f"{kind}: {name} needs study {sorted(needs - set(studies))}")
            if found is not None and not any(fnmatch.fnmatchcase(f, name) for f in found):
                problems.append(f"{kind}: {name} is on the list but not in the code")
        for f in sorted(found or ()):
            if not any(fnmatch.fnmatchcase(f, name) for name in entries):
                problems.append(f"{kind}: {f} is in the code but not on the list")
        print(f"{kind}: {len(found) if found is not None else len(entries)}{'' if found is not None else ' (listed by hand)'}")
    print("\n".join(problems) or "Everything found in the code is assigned to its studies.")
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main())
