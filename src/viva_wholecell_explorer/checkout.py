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

import os
from pathlib import Path

ENV = "VIVA_WHOLECELL_EXPLORER_MODEL_REPO"
LEGACY_ENV = "VIVA_ECOLI_EXPLORER_MODEL_REPO"   # the package's earlier name: still read, so a set-up made then works
PACKAGE = "v2ecoli"                    # the default family's package (messages, and checkouts of it)
# each model family the builders read -> its package, the folder that marks a checkout of it
FAMILY_PACKAGES = {"v2ecoli": "v2ecoli", "vecoli": "ecoli"}
FAMILY_NAMES = {"v2ecoli": "v2ecoli", "vecoli": "vEcoli"}      # how each model calls itself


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
    """Which model family a checkout holds (its package folder says), or None."""
    p = Path(path)
    if not (p / ".git").exists():
        return None
    return next((fam for fam, pkg in FAMILY_PACKAGES.items() if (p / pkg / "__init__.py").exists()), None)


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
