"""How a viva-mgen model is made, from its data files to the cell: the Explorer's Model pipeline page.

viva-mgen has no fitting step (no ParCa): the cell is built from data files by loaders and handed to its
processes. Read from the model's own code, without running it:

* the data files of its build (``datasets/``), and which loaders read each;
* the loaders (``viva_mgen.kb``): what each says it does, the files it reads -- named in its source,
  directly or through the loaders it calls -- and who calls it: the cell's composite, and the processes
  whose modules call it;
* the cell: its processes.

What each file is, and the references the model rests on, are the model's own words: its data-source
register (``viva_mgen.data_sources.list_sources``, the workbench's Resources tab), where it has one.
"""
from __future__ import annotations

import ast
import inspect
from pathlib import Path

VERSION = 1


def _first_line(doc: "str | None") -> str:
    return (inspect.cleandoc(doc).split("\n\n")[0].replace("\n", " ").strip()) if doc else ""


def _loaders(kb_path: Path, files: set) -> dict:
    """kb function -> {doc, files it names, kb functions it calls}, from the module's source."""
    tree = ast.parse(kb_path.read_text(encoding="utf-8"))
    names = {n.name for n in tree.body if isinstance(n, ast.FunctionDef) and not n.name.startswith("_")}
    out = {}
    for n in tree.body:
        if not isinstance(n, ast.FunctionDef) or n.name.startswith("_"):
            continue
        named, calls = set(), set()
        for x in ast.walk(n):
            if isinstance(x, ast.Constant) and isinstance(x.value, str) and x.value in files:
                named.add(x.value)
            if isinstance(x, ast.Call) and isinstance(x.func, ast.Name) and x.func.id in names and x.func.id != n.name:
                calls.add(x.func.id)
        out[n.name] = {"doc": _first_line(ast.get_docstring(n)), "names": sorted(named), "calls": sorted(calls)}
    # the files a loader reads through the loaders it calls
    def reach(f, seen=()):
        got = set(out[f]["names"])
        for c in out[f]["calls"]:
            if c not in seen:
                got |= reach(c, seen + (f,))
        return got
    for f in out:
        out[f]["files"] = sorted(reach(f))
    return out


def _callers(pkg_dir: Path, loaders: set, files: set) -> tuple[dict, dict]:
    """module (path in the package) -> the kb loaders it calls (``kb.load_x(...)``, or one imported by name);
    and module -> the data files it names itself (read without a kb loader)."""
    out, direct = {}, {}
    for path in sorted(pkg_dir.rglob("*.py")):
        if path.name == "kb.py":
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        imported = {a.asname or a.name for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)
                    and (n.module or "").split(".")[-1] == "kb" for a in n.names if a.name in loaders}
        used = set()
        for x in ast.walk(tree):
            if isinstance(x, ast.Call):
                f = x.func
                if isinstance(f, ast.Attribute) and f.attr in loaders and isinstance(f.value, ast.Name) and f.value.id == "kb":
                    used.add(f.attr)
                elif isinstance(f, ast.Name) and f.id in imported:
                    used.add(f.id)
        rel = str(path.relative_to(pkg_dir.parent))
        if used:
            out[rel] = sorted(used)
        named = {x.value for x in ast.walk(tree) if isinstance(x, ast.Constant) and isinstance(x.value, str) and x.value in files}
        if named:
            direct[rel] = sorted(named)
    return out, direct


def build(cache_dir=None, repo_root=None, ref=None, **_opts) -> dict:
    import viva_mgen
    from viva_mgen import kb
    from viva_mgen.composites.mgen import build_mgen

    data = Path(cache_dir) if cache_dir else kb.dataset_dir()
    pkg = Path(viva_mgen.__file__).resolve().parent
    files = {p.name: p for p in sorted(data.iterdir()) if p.is_file() and not p.name.startswith(".")}
    loaders = _loaders(Path(kb.__file__), set(files))
    loaders = {n: x for n, x in loaders.items() if x["files"]}      # a helper that reads no file is not a loader
    callers, direct = _callers(pkg, set(loaders), set(files))
    # the cell's processes, by the module their class is in
    doc = build_mgen()
    procs = {}
    for name, node in doc.items():
        if isinstance(node, dict) and node.get("_type") == "process":
            module = node.get("address", "").split(":", 1)[-1].rpartition(".")[0]
            procs.setdefault(module.replace(".", "/") + ".py", []).append(name)
    composite = str(Path(inspect.getsourcefile(build_mgen)).resolve().relative_to(pkg.parent))
    for name, x in loaders.items():
        mods = [m for m, used in callers.items() if name in used]
        x["used_by"] = {"composite": composite in mods,
                        "processes": sorted({p for m in mods for p in procs.get(m, [])}),
                        "modules": [m for m in mods if m != composite and m not in procs]}
    # the model's own register of its data: what each file is, its link, and the references it rests on
    try:
        from viva_mgen.data_sources import list_sources
        register = list_sources()
    except Exception:                         # noqa: BLE001 -- a model without one: files named only
        register = []
    about = {Path(r.get("path") or "").name: r for r in register if r.get("path")}
    references = [{"note": r.get("note"), "url": r.get("url"), "path": r.get("path") or None}
                  for r in register if r.get("category") == "reference" and Path(r.get("path") or "").name not in files]
    readers = {f: sorted(n for n, x in loaders.items() if f in x["files"]) for f in files}
    # files read by a module itself, not through a kb loader (constants, provenance, validation ...)
    read_by = {f: sorted(m for m, named in direct.items() if f in named) for f in files}
    by_procs = {f: sorted({p for m in read_by[f] for p in procs.get(m, [])}) for f in files}
    return {
        "version": VERSION,
        "kind": "loaders",
        "build": {"folder": data.name, "path": str(data)},
        "files": [{"name": f, "bytes": p.stat().st_size, "readers": readers[f],
                   "category": (about.get(f) or {}).get("category"), "note": (about.get(f) or {}).get("note"),
                   "url": (about.get(f) or {}).get("url"),
                   "read_by_modules": [m for m in read_by[f] if m not in procs], "read_by_processes": by_procs[f]}
                  for f, p in files.items()],
        "loaders": [dict(x, name=n, module="viva_mgen/kb.py") for n, x in sorted(loaders.items())],
        "composite": {"name": "build_mgen", "module": composite,
                      "loaders": sorted(n for n, x in loaders.items() if x["used_by"]["composite"])},
        "cell": {"n_processes": sum(len(v) for v in procs.values())},
        "references": references,
    }
