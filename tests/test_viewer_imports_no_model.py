"""The viewer imports no model code: what it shows about a model is built by the model's own code.

* in its source: no module of ``viva_wholecell_explorer`` imports the model package, except those that run
  inside a model's environment as a job (named below, with why); and no builder imports the viewer;
* live: the Explorer, started as a new user's is and taken through its pages (check_server: the model's
  pages, and a run's when the model's checkout has one), never imports the model -- an import guard
  in its process (sitecustomize) logs and refuses any attempt.
  Builders and jobs run in their own processes, with the model's code on their path.
"""
from __future__ import annotations

import ast
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

import viva_wholecell_explorer
import viva_wholecell_explorer_builders

MODEL = "v2ecoli"
#: modules that run in a model's environment, never in the viewer's process
JOB_MODULES = {
    "ledger.py": "the per-tick recorder, run as `python -m viva_wholecell_explorer.ledger` with the model's Python",
    "replay_generation.py": "a replay, run with the run's (or the model checkout's) code and Python",
    "check_emitters.py": "a developer check that records with every emitter, run in a model checkout",
    "ledger_mgen.py": "viva-mgen's recorder, run as `python -m viva_wholecell_explorer.ledger_mgen` with viva-mgen's Python",
}


def _imports(path: Path) -> list:
    out = []
    for n in ast.walk(ast.parse(path.read_text())):
        if isinstance(n, ast.Import):
            out += [(a.name, n.lineno) for a in n.names]
        elif isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
            out.append((n.module, n.lineno))
    return out


def test_no_viewer_module_imports_the_model():
    root = Path(viva_wholecell_explorer.__file__).parent
    bad = [f"{f.name}:{line}: import {name}" for f in sorted(root.glob("*.py")) if f.name not in JOB_MODULES
           for name, line in _imports(f) if name == MODEL or name.startswith(MODEL + ".")]
    assert not bad, "the viewer imports the model (build it in a builder instead):\n" + "\n".join(bad)


def test_the_job_modules_named_still_exist():
    root = Path(viva_wholecell_explorer.__file__).parent
    assert all((root / f).exists() for f in JOB_MODULES)


def test_no_builder_imports_the_viewer():
    """Builders run alone in the model's environment, with only themselves and the model on the path."""
    root = Path(viva_wholecell_explorer_builders.__file__).parent
    bad = [f"{f.relative_to(root)}:{line}: import {name}" for f in sorted(root.rglob("*.py"))
           for name, line in _imports(f) if name == "viva_wholecell_explorer" or name.startswith("viva_wholecell_explorer.")]
    assert not bad, "a builder imports the viewer:\n" + "\n".join(bad)


_GUARD = textwrap.dedent('''
    import os, sys, traceback

    class _NoModel:
        """Refuses the model package in this process, and says where it was asked for."""
        def find_spec(self, name, path=None, target=None):
            if name == "v2ecoli" or name.startswith("v2ecoli."):
                with open(os.environ["VIVA_WHOLECELL_EXPLORER_IMPORT_LOG"], "a") as fh:
                    fh.write(name + "\\n" + "".join(traceback.format_stack(limit=14)) + "---\\n")
                raise ImportError(f"the viewer imported {name}")
            return None

    sys.meta_path.insert(0, _NoModel())
''')


def test_the_running_explorer_never_imports_the_model(tmp_path):
    cache = Path(os.environ.get("V2ECOLI_CACHE_DIR", "out/cache"))
    if not (cache / "simData.cPickle").exists():
        pytest.skip(f"no ParCa cache at {cache} (set V2ECOLI_CACHE_DIR)")
    guard = tmp_path / "guard"
    guard.mkdir()
    (guard / "sitecustomize.py").write_text(_GUARD)
    log = tmp_path / "imports.log"
    src = Path(viva_wholecell_explorer.__file__).parents[1]
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(guard), str(src)]),
               VIVA_WHOLECELL_EXPLORER_IMPORT_LOG=str(log))
    from viva_wholecell_explorer import checkout       # its runs' pages too, when the model's checkout has some
    ws = checkout.find(cache)
    r = subprocess.run([sys.executable, "-m", "viva_wholecell_explorer.check_server", "--cache", str(cache.resolve()),
                        "--no-record"] + (["--workspace", str(ws)] if ws else []),
                       env=env, capture_output=True, text=True, timeout=1500)
    attempts = log.read_text() if log.exists() else ""
    assert not attempts, "the viewer imported the model:\n" + attempts[:4000]
    assert r.returncode == 0, (r.stdout[-3000:], r.stderr[-2000:])
