"""Does the page state the unit of every recorded number whose unit the model's own code states (units.yaml)?

    python compare_units.py RUN --model v2ecoli --server http://localhost:8451 --out results/units_RUN.json

Opens the page of each such column and keeps what it says next to that column: its name, value, axis and description.
"""
import argparse
import json
import re
import urllib.parse
from pathlib import Path

import yaml
from playwright.sync_api import sync_playwright

# the ways a page may write each unit, in symbols or in words
WAYS = {"fg": r"\bfg\b|femtogram", "fL": r"\bfL\b|femtolit", "nm": r"\bnm\b|nanomet", "mM": r"\bmM\b|millimolar|mmol/L", "µM": r"[µμ]M\b|\buM\b|micromolar",
        "aa/s": r"\baa/s\b|amino acids? per [\w ]*second", "g*s/L": r"g\s?[·*]\s?s\s?/\s?L"}


def states(unit: str, text: str) -> bool:
    return bool(re.search(WAYS[unit], text))


def beside(text: str, label: str) -> str:
    """What the page says from a column's label up to the next chart's buttons, or its sentence in the list of constants."""
    got = [text[m.start():].split("+ Plot")[0][:600] for m in re.finditer(rf"(?m)^{re.escape(label)}(?: across generations)?$", text)]
    got += [m.group(0) for m in re.finditer(rf"\b{re.escape(label)} (?:is constant over this generation: |= )[^·\n]*", text)]
    return "\n".join(got)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run")
    for x in ("--model", "--server", "--out"):
        ap.add_argument(x, required=True)
    a = ap.parse_args()
    want = yaml.safe_load((Path(__file__).parent / "units.yaml").read_text())[a.model]["columns"]
    out = []
    with sync_playwright() as p:
        b = p.chromium.launch()
        pg = b.new_page(viewport={"width": 1440, "height": 1000})
        listed = pg.request.get(f"{a.server}/api/recorded?run={urllib.parse.quote(a.run)}", timeout=60000).json()
        columns = [c["column"] for g in listed["groups"] for c in g["columns"]]
        pages = {}
        for pattern, unit in want.items():
            for column in [c for c in columns if re.fullmatch(pattern, c)]:
                group, name = column.split("__")[1], column.split("__", 2)[2]
                if group not in pages:
                    pg.goto("about:blank")
                    pg.goto(f"{a.server}/?run={urllib.parse.quote(a.run)}#recorded={column}")
                    pg.wait_for_function("t => document.body.innerText.includes(t)", arg="PNG", timeout=30000)
                    pg.wait_for_timeout(2500)
                    pages[group] = pg.evaluate("document.body.innerText")
                said = beside(pages[group], name.replace("__", " ").replace("_", " "))
                out.append({"column": column, "unit": unit, "found": bool(said), "stated": states(unit, said), "page_says": " ".join(said.split())[:240]})
        b.close()
    Path(a.out).write_text(json.dumps({"run": a.run, "model": a.model, "columns": out}, indent=0, ensure_ascii=False) + "\n")
    print(a.run, len(out), "columns;", "no unit:", [c["column"] for c in out if c["found"] and not c["stated"]], "; not found on the page:", [c["column"] for c in out if not c["found"]])


if __name__ == "__main__":
    main()
