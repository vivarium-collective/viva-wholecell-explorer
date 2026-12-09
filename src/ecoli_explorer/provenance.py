"""Where a model's values come from: what pages look up in the value-source view.

The sources themselves are rebuilt by the model's own code (``ecoli_explorer_builders.v2ecoli.provenance``,
stored under the regulation view's ``sources``). Here: looking a reaction's definition up in them,
and, until the data-file pages read through a builder too, reading ParCa's source files.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from ecoli_explorer.checkout import lazy

_REPO_ROOT = lazy()           # the model's checkout (checkout.py)


V2ECOLI_BLOB = "https://github.com/vivarium-collective/v2ecoli/blob/main/{path}#L{line}"


SOURCES_BLOB = "https://github.com/vivarium-collective/ecoli-sources/blob/{commit}/{path}#L{line}"


class Sources:
    def __init__(self):
        from v2ecoli.processes.parca.reconstruction.ecoli.sources import SourceBundle
        self.bundle = SourceBundle()
        self._tables: dict = {}
        self.commit = _sources_commit()

    def path(self, key) -> Path:
        return Path(self.bundle.path(key))

    def table(self, key) -> list[dict]:
        """Rows of one file, each with its 1-based physical line number."""
        if key not in self._tables:
            rows = []
            with open(self.path(key), newline="") as fh:
                header = None
                for lineno, line in enumerate(fh, 1):
                    if line.startswith("#") or not line.strip():
                        continue
                    cells = next(csv.reader([line.rstrip("\n")], delimiter="\t", quotechar="\x00"))
                    cells = [_cell(c) for c in cells]
                    if header is None:
                        header = cells
                        continue
                    row = dict(zip(header, cells))
                    row["_line"] = lineno
                    rows.append(row)
            self._tables[key] = rows
        return self._tables[key]

    def ref(self, key, line=None) -> dict:
        p = self.path(key).resolve()
        name = p.name if "__" not in key else key.replace("__", "/") + p.suffix
        parts = p.as_posix().split("/site-packages/ecoli_sources/", 1)
        if len(parts) == 2:
            rel = "ecoli_sources/" + parts[1]
            url = SOURCES_BLOB.format(commit=self.commit, path=rel, line=line or 1) if self.commit else None
            where = f"ecoli-sources@{self.commit[:7]}" if self.commit else "ecoli-sources"
        else:
            try:
                rel = p.relative_to(_REPO_ROOT).as_posix()
                url = V2ECOLI_BLOB.format(path=rel, line=line or 1)
            except ValueError:
                url = None
            where = "v2ecoli override"
        if line is None and url:
            url = url.rsplit("#", 1)[0]
        return {"file": name, "line": line, "url": url, "where": where, "key": key}


def _cell(c: str):
    c = c.strip()
    if c == "":
        return ""
    try:
        return json.loads(c)
    except ValueError:
        return c


def _sources_commit() -> str | None:
    try:
        import importlib.metadata as md
        d = json.loads(md.distribution("ecoli-sources").read_text("direct_url.json") or "{}")
        return (d.get("vcs_info") or {}).get("commit_id")
    except Exception:
        return None


def _longest_prefix(rid, table):
    rid = rid[: -len(" (reverse)")] if rid.endswith(" (reverse)") else rid
    if rid in table:
        return rid
    for i in range(len(rid) - 1, 0, -1):
        if rid[i] in "-[_" and rid[:i] in table:
            return rid[:i]
    return None


def definition_of(rs: dict, kind: str, rid: str, base: str | None = None):
    table = (rs.get("definitions") or {}).get(kind) or {}
    for cand in (rid, base):
        if cand and cand in table:
            return dict(table[cand], file_id=cand)
    k = _longest_prefix(base or rid, table)
    return dict(table[k], file_id=k) if k else None
