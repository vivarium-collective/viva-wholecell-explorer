"""Build one view: ``python -m viva_wholecell_explorer_builders <view> --cache C --repo R --out F``.

Run by the Explorer inside the model's checkout ``R``. Refuses to build with any other code: a
view built by the wrong code would describe the wrong model.
"""
from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path

from viva_wholecell_explorer_builders import FAMILIES, VIEWS, NotProvided, view_module
from viva_wholecell_explorer_builders._common import write_json


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m viva_wholecell_explorer_builders", description=__doc__.splitlines()[0])
    ap.add_argument("view", choices=sorted(VIEWS))
    ap.add_argument("--cache", required=True, help="the model build (ParCa cache folder); '-' for a view of the code alone")
    ap.add_argument("--repo", required=True, help="the model's checkout, whose code builds the view")
    ap.add_argument("--out", required=True, help="the view file to write")
    ap.add_argument("--family", default="v2ecoli", choices=sorted(FAMILIES))
    ap.add_argument("--ref", default=None, help="git ref source links point at")
    ap.add_argument("--no-links", action="store_true", help="no source links (code not on GitHub)")
    ap.add_argument("--opt", action="append", default=[], metavar="KEY=VALUE",
                    help="a builder option (e.g. flat_dir=...); repeatable")
    a = ap.parse_args(argv)
    package = importlib.import_module(FAMILIES[a.family])
    # the package must be the one in --repo: a checkout's, or, for an installed model, the one its folder
    # links to (viva_wholecell_explorer.checkout.installed_root)
    got = Path(package.__file__).resolve().parent
    want = (Path(a.repo) / FAMILIES[a.family]).resolve()
    if got != want:
        print(f"refusing: {FAMILIES[a.family]} comes from {got}, not {want}", file=sys.stderr)
        return 2
    _, schema = VIEWS[a.view]
    try:
        module = view_module(a.view, a.family)      # a family's own builder where its code differs
    except NotProvided as e:
        print(f"NotProvided: {e}", file=sys.stderr)
        return 3
    opts = dict(o.split("=", 1) for o in a.opt)
    view = importlib.import_module(module).build(None if a.cache == "-" else Path(a.cache), repo_root=a.repo,
                                                 ref=None if a.no_links else (a.ref or "main"), **opts)
    view.update(view=a.view, schema=schema, family=a.family,
                built_with={"checkout": str(Path(a.repo).resolve()), "ref": a.ref})
    view.setdefault("version", schema)          # the catalog's own version field, kept for readers
    write_json(view, a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
