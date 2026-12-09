"""Loading a v2ecoli model build: ``simData.cPickle`` and the flat files (inside its checkout)."""
from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path


def load_sim_data(path):
    """Load a ParCa ``simData.cPickle`` read-only, through the repo's allowlisted
    loader (``LoadSimData``) rather than a new pickle import. ``condition=None``
    keeps the cache's own condition instead of resetting it to "basal"; no
    other patch (internal shifts, mar regulon) is requested."""
    try:
        from v2ecoli.library.sim_data import LoadSimData
    except ImportError:                 # vEcoli: the loader v2ecoli's came from, under its own package
        from ecoli.library.sim_data import LoadSimData
    return LoadSimData(sim_data_path=str(path), condition=None).sim_data


def default_flat_dir() -> Path:
    spec = importlib.util.find_spec("reconstruction")
    if spec is None or not spec.submodule_search_locations:
        raise FileNotFoundError("vEcoli 'reconstruction' package not installed; pass flat_dir")
    return Path(list(spec.submodule_search_locations)[0]) / "ecoli" / "flat"


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
