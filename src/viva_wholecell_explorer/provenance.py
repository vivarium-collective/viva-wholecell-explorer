"""Where a model's values come from: what pages look up in the value-source view.

The sources themselves are rebuilt by the model's own code (``viva_wholecell_explorer_builders.v2ecoli.provenance``,
stored under the regulation view's ``sources``). Here: looking a reaction's definition up in them,
and, until the data-file pages read through a builder too, reading ParCa's source files.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from viva_wholecell_explorer.checkout import lazy

_REPO_ROOT = lazy()           # the model's checkout (checkout.py)


V2ECOLI_BLOB = "https://github.com/vivarium-collective/v2ecoli/blob/main/{path}#L{line}"


SOURCES_BLOB = "https://github.com/vivarium-collective/ecoli-sources/blob/{commit}/{path}#L{line}"


def parca_sources(repo=None) -> dict:
    """The files ParCa reads and what its loader makes of them (``viva_wholecell_explorer_builders.v2ecoli.
    parca_sources``), as the model checkout's code finds them, with step 1's options; built once
    per code. Raises ``builders.BuildFailed``."""
    from viva_wholecell_explorer import builders, data_routes
    opts = data_routes.step1_options()
    kw = {k: v for k, v in opts.items() if not isinstance(v, dict) and k != "bundle"}
    for k, v in opts.items():
        if isinstance(v, dict) and k == "new_genes_option":
            kw[k] = "off"                        # step 1's default ('' / 'off' = none)
    return builders.build_now("parca_sources", None, repo,
                              opts={"loader_options": json.dumps(kw, sort_keys=True)})


class Sources:
    """The files ParCa reads, by key: where each one is, its rows (with line numbers) and links."""

    def __init__(self, view: "dict | None" = None):
        view = view if view is not None else parca_sources()
        self.files = view.get("files") or {}
        self._tables: dict = {}
        self.commit = (view.get("package") or {}).get("commit")

    def path(self, key) -> Path:
        p = self.files.get(key)
        if p is None:
            raise KeyError(f"no source file for {key!r}")
        return Path(p)

    def table(self, key) -> list[dict]:
        """Rows of one file, each with its 1-based physical line number."""
        if key not in self._tables:
            rows = []
            with open(self.path(key), newline="", encoding="utf-8") as fh:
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
