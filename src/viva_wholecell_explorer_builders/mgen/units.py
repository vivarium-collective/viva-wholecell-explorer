"""The unit of each recorded column, as viva-mgen's processes describe what they write: the "Outputs" section of
their docstrings ("Current cell volume (fL), snapshot."), followed through each process's wiring."""
from __future__ import annotations

import importlib
import inspect
import re

from viva_wholecell_explorer_builders import _units

EXCEPTIONS: dict = {}

_ONE = r"(?:fg|pg|ng|µg|ug|mg|g|kg|fL|pL|nL|mL|L|nm|µm|um|mm|nM|µM|uM|mM|M|mmol|µmol|umol|mol|s|min|h|bp|nt|aa|Da|kDa)"
_A_UNIT = rf"{_ONE}(?:\s*[/*·]\s*{_ONE})*"
_IN_TEXT = re.compile(rf"\(({_A_UNIT})\)|\bin ({_A_UNIT})(?=[\s,.;]|$)")


def outputs_described(doc: str) -> dict:
    """{output: its description} from a docstring's "Outputs" section (numpy style: ``name : type``, then indented)."""
    lines = (doc or "").splitlines()
    start = next((i + 2 for i in range(len(lines) - 1)
                  if lines[i].strip().startswith("Outputs") and re.fullmatch(r"-{3,}", lines[i + 1].strip())), None)
    out, names = {}, []
    for i in range(start, len(lines)) if start is not None else ():
        ln = lines[i]
        if i + 1 < len(lines) and re.fullmatch(r"-{3,}", lines[i + 1].strip()) and ln.strip():
            break                                # the next section
        m = re.match(r"([A-Za-z_][\w, ]*?)\s*:\s*\S+(.*)$", ln)
        if m:                                    # "mass, volume : float", with what follows the type on its line
            names = [n.strip() for n in m.group(1).split(",")]
            for n in names:
                out[n] = m.group(2).strip()
        elif ln.strip() and ln[:1].isspace():
            for n in names:
                out[n] = (out[n] + " " + ln.strip()).strip()
    return out


def text_unit(text: str) -> "str | None":
    """The one unit a description gives, or None when it gives none or several."""
    got = {a or b for a, b in _IN_TEXT.findall(text or "")}
    return got.pop() if len(got) == 1 else None


def build(cache_dir=None, repo_root=None, ref=None, **_opts) -> dict:
    from viva_mgen.composites.mgen import build_mgen
    stated, unread = [], {}
    for name, node in build_mgen().items():
        if not (isinstance(node, dict) and node.get("_type") == "process"):
            continue
        module, _, cls_name = str(node.get("address", "")).split(":", 1)[-1].rpartition(".")
        try:
            cls = getattr(importlib.import_module(module), cls_name)
        except (ImportError, AttributeError, ValueError) as e:
            unread[name] = f"{type(e).__name__}: {e}"[:200]
            continue
        said = outputs_described(inspect.getdoc(cls))
        for port, path in (node.get("outputs") or {}).items():
            if isinstance(path, (list, tuple)) and len(path) > 2 and path[0] == "cell":
                stated.append((_units.column(path[1:]), text_unit(said.get(port)), _units.origin(cls, repo_root)))
    return _units.view(stated, unread, EXCEPTIONS)
