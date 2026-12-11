"""The viewer names no model (AGENTS.md, rule 1): what it knows of a model comes from the model's builders.

A model's names in the viewer's code -- a model or family name, a recorded column (``listeners__...``), a
unique-molecule type, a reference database, a path into a model build -- make a page that works for one
model and is silently empty for another. The ones still there, from before the rule, are counted per file
in ``model_literals.json``. This check is a ratchet:

* a file with more than its count fails: name the thing in the model's builder instead, and read it here;
* a file with fewer fails too, until its count is lowered to match, so the count only ever goes down.

Code only: comments do not count; text the page shows does (it is still a model's name on the page).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import viva_wholecell_explorer

VIEWER = Path(viva_wholecell_explorer.__file__).parent
BASELINE = Path(__file__).with_name("model_literals.json")

#: what counts as naming a model, by kind
KINDS = {
    "model name": re.compile(r"""["'](?:v2ecoli|vecoli|vEcoli|ecoli|mgen|viva-mgen|viva_mgen)["']"""),
    "recorded column": re.compile(r"listeners__[A-Za-z0-9_]+"),
    "unique-molecule type": re.compile(
        r"""["'](?:active_RNAP|active_ribosome|active_replisome|full_chromosome|chromosome_domain|oriC|promoter|DnaA_box)["']"""),
    "reference database": re.compile(r"(?i)ecocyc|biocyc"),
    "model build path": re.compile(r"\bsim_data\.[a-z_]+"),
}


def _code(path: Path) -> "list[str]":
    """The file's lines without their comments (Python ``#``, JavaScript ``//`` and ``/* */`` on one line)."""
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if path.suffix == ".py":
            line = re.sub(r"(^|\s)#.*$", "", line)
        else:
            line = re.sub(r"/\*.*?\*/", "", line)
            line = re.sub(r"(^|\s)//.*$", "", line)
        out.append(line)
    return out


def count() -> dict:
    """file (relative to the viewer) -> kind -> how many times it names a model."""
    got: dict = {}
    for f in sorted(list(VIEWER.glob("*.py")) + list((VIEWER / "static").glob("*.html"))):
        lines = _code(f)
        n = {k: sum(len(p.findall(x)) for x in lines) for k, p in KINDS.items()}
        n = {k: v for k, v in n.items() if v}
        if n:
            got[str(f.relative_to(VIEWER))] = n
    return got


def test_the_viewer_names_no_more_of_a_model_than_it_did():
    now, was = count(), json.loads(BASELINE.read_text(encoding="utf-8"))
    more = [f"{f}: {k} {n} (was {was.get(f, {}).get(k, 0)})" for f, ks in now.items() for k, n in ks.items()
            if n > was.get(f, {}).get(k, 0)]
    assert not more, ("the viewer names a model where it did not (AGENTS.md, rule 1): name it in the model's "
                      "builder and read it from there:\n  " + "\n  ".join(more))
    fewer = [f"{f}: {k} {now.get(f, {}).get(k, 0)} (was {n})" for f, ks in was.items() for k, n in ks.items()
             if now.get(f, {}).get(k, 0) < n]
    assert not fewer, ("fewer model names than counted -- good; lower their counts in tests/model_literals.json "
                       "(python tests/test_viewer_names_no_model.py writes them):\n  " + "\n  ".join(fewer))


if __name__ == "__main__":                       # write today's counts (only ever after removing some)
    BASELINE.write_text(json.dumps(count(), indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {BASELINE}")
