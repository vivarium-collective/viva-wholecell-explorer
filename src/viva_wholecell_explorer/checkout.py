"""The model's checkout: the repository whose code and files describe the model being explored.

The Explorer is its own package and holds no model code, so it is told which checkout a model comes
from instead of assuming it lives inside one. In order:

1. ``set_default(path)``: the server's ``--model-repo``;
2. the ``VIVA_WHOLECELL_EXPLORER_MODEL_REPO`` environment variable;
3. the checkout that holds the current folder (a workspace started inside a v2ecoli checkout).

A checkout is a folder with ``.git`` and a model package (``v2ecoli/__init__.py``). Paths into it
that modules keep at module level are ``lazy(...)``: they look the checkout up on first use, so
importing the Explorer never needs one.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

ENV = "VIVA_WHOLECELL_EXPLORER_MODEL_REPO"
LEGACY_ENV = "VIVA_ECOLI_EXPLORER_MODEL_REPO"   # the package's earlier name: still read, so a set-up made then works
PACKAGE = "v2ecoli"                    # the default family's package (messages, and checkouts of it)
# what each model family is, as the builders declare it (viva_wholecell_explorer_builders.FAMILY_INFO):
# its package, the folder that marks a checkout of it; how it calls itself; the file that is its model build
# (a family without one: every file of its build folder); where a checkout, or an installed package, keeps
# its build by default
from viva_wholecell_explorer_builders import FAMILIES as FAMILY_PACKAGES, FAMILY_INFO  # noqa: E402 -- plain data

FAMILY_NAMES = {f: i["name"] for f, i in FAMILY_INFO.items()}
BUILD_FILE = {f: i["build_file"] for f, i in FAMILY_INFO.items() if i.get("build_file")}
DEFAULT_BUILD = {f: i["build"] for f, i in FAMILY_INFO.items() if i.get("build")}
INSTALLED_BUILD = {f: i["installed_build"] for f, i in FAMILY_INFO.items() if i.get("installed_build")}
#: the file that makes a folder an installed model's root (``installed_root``)
INSTALLED_MARK = ".viva-installed-model.json"


def model_name(path=None) -> str:
    """The model's own name for a checkout (the default one): what the Explorer calls itself after."""
    try:
        fam = family_of(path if path is not None else default())
    except NoCheckout:
        fam = None
    return FAMILY_NAMES.get(fam or "", PACKAGE)
_DEFAULT: "Path | None" = None


class NoCheckout(LookupError):
    """No model checkout was given, and the current folder is not inside one."""


def family_of(path) -> "str | None":
    """Which model family a model root holds, or None: a checkout's (its package folder says), or an
    installed model's (its mark says)."""
    p = Path(path)
    mark = installed_mark(p)
    if mark is not None:
        return mark.get("family") if (p / mark.get("package", "") / "__init__.py").exists() else None
    if not (p / ".git").exists():
        return None
    return next((fam for fam, pkg in FAMILY_PACKAGES.items() if (p / pkg / "__init__.py").exists()), None)


def installed_mark(path) -> "dict | None":
    """An installed model's root (``installed_root``): its package, family and Python; None for any other folder."""
    try:
        return json.loads((Path(path) / INSTALLED_MARK).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def installed_root(package: str, python, under) -> Path:
    """A model installed as a package in an environment (a workspace's: the workbench installs model
    packages so), as a folder the Explorer reads as it reads a checkout: a link to the installed package and
    a mark naming its family and the Python that runs it. Builders, recordings and views then work as for a
    checkout. Made in ``under`` (the Explorer's index folder); raises NoCheckout when no builders read that
    package or ``python`` cannot import it."""
    import hashlib
    import subprocess
    fam = next((f for f, p in FAMILY_PACKAGES.items() if p == package), None)
    if fam is None:
        raise NoCheckout(f"no builders read a package {package!r} (they read {', '.join(sorted(FAMILY_PACKAGES.values()))})")
    python = str(Path(python))
    probe = ("import importlib.util, sys; s = importlib.util.find_spec(sys.argv[1]); "
             "print(list(s.submodule_search_locations)[0] if s and s.submodule_search_locations else '')")
    # asked from a folder of no package (``-c`` looks in the current folder first): where the environment
    # has it installed, never a same-named folder the Explorer happens to be started in
    neutral = Path(under) / "installed"
    neutral.mkdir(parents=True, exist_ok=True)
    try:
        where = subprocess.run([python, "-c", probe, package], capture_output=True, text=True, timeout=120,
                               cwd=str(neutral)).stdout.strip()
    except (OSError, subprocess.SubprocessError) as e:
        raise NoCheckout(f"could not ask {python} where {package} is: {e}") from e
    if not where or not (Path(where) / "__init__.py").exists():
        raise NoCheckout(f"{package} is not installed for {python}")
    root = Path(under) / "installed" / f"{package}-{hashlib.sha256(python.encode()).hexdigest()[:8]}"
    root.mkdir(parents=True, exist_ok=True)
    link = root / package
    if link.is_symlink() and link.resolve() != Path(where).resolve():
        link.unlink()                           # reinstalled elsewhere: point at where it is now
    if not link.exists():
        link.symlink_to(Path(where).resolve(), target_is_directory=True)
    (root / INSTALLED_MARK).write_text(json.dumps({"package": package, "family": fam, "python": python,
                                                   "installed_at": str(Path(where).resolve())}, indent=1),
                                       encoding="utf-8")
    return root.resolve()


def resolve(spec, under, python=None) -> Path:
    """A model as the command line or a workspace names it: a checkout's path, or ``package:<name>`` for a
    model installed in an environment (``package:<name>@<python>``; default: the Python running this)."""
    import sys
    s = str(spec)
    if s.startswith("package:"):
        name, _, py = s[len("package:"):].partition("@")
        return installed_root(name, py or python or sys.executable, under)
    return Path(s).resolve()


def is_installed(path) -> bool:
    return installed_mark(path) is not None


def package_of(path) -> str:
    """The model package of a checkout: its family's (the default family's when it holds none)."""
    return FAMILY_PACKAGES.get(family_of(path) or "", PACKAGE)


def is_checkout(path) -> bool:
    return family_of(path) is not None


def find(start) -> "Path | None":
    """The checkout ``start`` lies in (itself or a parent), or None."""
    try:
        p = Path(start).resolve()
    except OSError:
        return None
    for d in [p] + list(p.parents):
        if is_checkout(d):
            return d
    return None


def set_default(path) -> Path:
    global _DEFAULT
    p = Path(path).resolve()
    if not is_checkout(p):
        raise NoCheckout(f"{p} is not a model checkout (a .git and one of "
                         f"{', '.join(f'{v}/__init__.py' for v in FAMILY_PACKAGES.values())})")
    _DEFAULT = p
    return p


def default() -> Path:
    if _DEFAULT is not None:
        return _DEFAULT
    env = env_repo()
    if env:
        return set_default(env)
    found = find(Path.cwd())
    if found is None:
        raise NoCheckout(f"no model checkout: pass --model-repo, set {ENV}, or start inside a {PACKAGE} checkout")
    return found


class lazy(os.PathLike):
    """A path into the default checkout, worked out on first use: ``lazy("v2ecoli", "processes")``.
    Behaves as the Path it names for /, str(), os.fspath() and Path's methods and attributes."""

    def __init__(self, *parts):
        self._parts = parts

    def path(self) -> Path:
        return default().joinpath(*self._parts)

    def __fspath__(self):
        return str(self.path())

    def __str__(self):
        return str(self.path())

    def __repr__(self):
        return f"lazy({'/'.join(self._parts) or '.'})"

    def __truediv__(self, other):            # still lazy: module constants are built from others
        return lazy(*self._parts, *Path(other).parts)

    def __eq__(self, other):
        return self.path() == (other.path() if isinstance(other, lazy) else other)

    def __hash__(self):
        return hash(self.path())

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        return getattr(self.path(), name)


def env_repo() -> "str | None":
    """The checkout the environment names: ``VIVA_WHOLECELL_EXPLORER_MODEL_REPO``, else the earlier name's."""
    return os.environ.get(ENV) or os.environ.get(LEGACY_ENV) or None


def build_files(cache, path=None) -> list:
    """The files that make up a model build in folder ``cache``, for the family of checkout ``path``
    (the default one): its build file, or, for a family without one, every file in the folder."""
    try:
        fam = family_of(path if path is not None else default())
    except NoCheckout:
        fam = None
    name = BUILD_FILE.get(fam or "", "simData.cPickle")
    if fam and fam not in BUILD_FILE:
        return sorted(f for f in Path(cache).iterdir() if f.is_file() and not f.name.startswith("."))
    return [Path(cache) / name]


def has_build(cache, path=None) -> bool:
    """Whether ``cache`` holds a model build of the checkout's family."""
    try:
        files = build_files(cache, path)
    except OSError:
        return False
    return bool(files) and all(f.exists() for f in files)


def default_build(path) -> "Path | None":
    """Where the model at ``path`` keeps its build by default: a checkout's (``DEFAULT_BUILD``), an installed
    package's (``INSTALLED_BUILD``, inside it); None when its family has no default."""
    fam = family_of(path) or ""
    mark = installed_mark(path)
    if mark is None:
        rel = DEFAULT_BUILD.get(fam)
        return Path(path).resolve() / rel if rel else None
    # installed: inside the package (a wheel carries it there), else beside the source the package is
    # installed from (an editable install's tree keeps it where a checkout does); the first that exists
    found = [Path(path).resolve() / INSTALLED_BUILD[fam]] if fam in INSTALLED_BUILD else []
    if fam in DEFAULT_BUILD and mark.get("installed_at"):
        found.append(Path(mark["installed_at"]).parent / DEFAULT_BUILD[fam])
    return next((f for f in found if f.exists()), found[0] if found else None)
