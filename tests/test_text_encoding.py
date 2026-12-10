"""Every text file the Explorer reads or writes is read as UTF-8, whatever the process's locale.

A package imported into the process can switch its C locale (COPASI's SWIG bindings set it to "C"):
from then on, a read_text() or open() without an encoding decodes as ASCII, and the ParCa step files
(an em dash in their first line) fail to read -- which looked like flaky tests, depending on order."""
import ast
import os
import subprocess
import sys
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[1] / "src"


def _text_calls_without_encoding(tree):
    for n in ast.walk(tree):
        if not isinstance(n, ast.Call) or "encoding" in {k.arg for k in n.keywords}:
            continue
        fn = n.func
        if isinstance(fn, ast.Attribute) and fn.attr == "read_text" and n.args:
            continue        # importlib.metadata's Distribution.read_text(<file>): package metadata, no encoding
        if isinstance(fn, ast.Attribute) and fn.attr in ("read_text", "write_text"):
            yield n
        elif isinstance(fn, ast.Name) and fn.id == "open":
            mode = n.args[1] if len(n.args) > 1 else next((k.value for k in n.keywords if k.arg == "mode"), None)
            if not (isinstance(mode, ast.Constant) and "b" in str(mode.value)):
                yield n


def test_every_text_read_and_write_names_its_encoding():
    missing = [f"{f.relative_to(SRC)}:{n.lineno}" for f in sorted(SRC.rglob("*.py"))
               for n in _text_calls_without_encoding(ast.parse(f.read_text(encoding="utf-8")))]
    assert not missing, missing


@pytest.mark.needs_model
def test_the_model_pipeline_reads_under_an_ascii_locale():
    from viva_wholecell_explorer import checkout
    try:
        repo = checkout.default()
    except checkout.NoCheckout:
        pytest.skip("no model checkout to read the ParCa steps of")
    probe = ("import locale; locale.setlocale(locale.LC_CTYPE, 'C')\n"
             "from viva_wholecell_explorer import model_flow as mf\n"
             "steps = mf.parca_steps(); mf.parts(steps); print(len(steps))\n")
    env = dict(os.environ, PYTHONUTF8="0", PYTHONPATH=str(SRC), **{checkout.ENV: str(repo)})
    r = subprocess.run([sys.executable, "-c", probe], env=env, capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stderr[-600:]
    assert int(r.stdout.strip().splitlines()[-1]) > 0
