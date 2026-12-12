"""Save an online demo of the Explorer: a static site with no server behind it.

The Explorer's page asks its server for everything it shows (``/api/...``). This opens a list of
pages in a headless browser against a live Explorer, saves every answer the page asked for, and
writes a folder any static host can serve (GitHub Pages)::

    site/
      index.html     the Explorer's own page, told it is a demo (window.EXPLORER_STATIC)
      api/index.json request key -> saved answer file and status
      api/<n>.json   the saved answers
      search.json    the model's name list, so search works over every molecule
      .nojekyll

In the demo the page answers each request from its file (index.html, ``STATIC``); a request the
crawl never made gets "not part of the demo". The crawl records the page in demo mode itself, so
its requests are exactly the ones the demo will make. It never changes anything: every request
other than a GET is blocked while it runs.

Usage::

    python -m viva_wholecell_explorer.static_site --url http://127.0.0.1:8396 \\
        --pages demo.toml --index-dir <the Explorer's index dir> --out site

``demo.toml`` names the run and the pages (see ``docs/online-demo.md``). Needs Playwright with
Chrome or Chromium (``pip install playwright``); it is not a dependency of the Explorer itself.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import threading
import time
import tomllib
import urllib.parse
import urllib.request
from pathlib import Path
from urllib.parse import parse_qsl, urlsplit

STATIC = Path(__file__).parent / "static"


def request_key(url: str) -> str | None:
    """The key the demo page files a request under: the path after ``/api/`` and its query, sorted.

    Must match ``requestKey`` in index.html: JSON of ``[path, [[name, value], ...]]``."""
    parts = urlsplit(url)
    i = parts.path.rfind("/api/")
    if i < 0:
        return None
    query = sorted(parse_qsl(parts.query, keep_blank_values=True))
    return json.dumps([parts.path[i + 5:], [list(p) for p in query]], separators=(",", ":"), ensure_ascii=False)


def load_config(path: Path) -> dict:
    """The demo's settings: the run, what the bar says, the install link and the pages, by group."""
    cfg = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    pages = []
    for g in cfg.get("group", []):
        for p in g.get("pages", []):
            pages.append({"group": g.get("name", "Pages"), "label": p["label"], "hash": p["hash"]})
    if not cfg.get("run"):
        raise SystemExit(f"{path}: name the run to save (run = \"...\")")
    return {"run": cfg["run"], "about": cfg.get("about", ""), "install_url": cfg.get("install_url", ""),
            "pages": pages, "wait_s": float(cfg.get("wait_s", 2.0)), "timeout_s": float(cfg.get("timeout_s", 120)),
            "start_page_links": bool(cfg.get("start_page_links", True)), "click": list(cfg.get("click", [])),
            "follow": int(cfg.get("follow_links", 0)), "follow_cap": int(cfg.get("follow_cap", 40))}


def page_config(cfg: dict, recording: bool) -> dict:
    """What the page is told (window.EXPLORER_STATIC)."""
    return {"run": cfg["run"], "about": cfg["about"], "install_url": cfg["install_url"],
            "pages": [{k: p[k] for k in ("group", "label", "hash")} for p in cfg["pages"]], "recording": recording}


def with_config(html: str, conf: dict) -> str:
    """The Explorer's page with ``window.EXPLORER_STATIC`` set before its own scripts run."""
    tag = "<script>window.EXPLORER_STATIC = " + json.dumps(conf).replace("</", "<\\/") + ";</script>\n"
    if "</head>" not in html:
        raise ValueError("the Explorer's index.html has no </head>")
    return html.replace("</head>", tag + "</head>", 1)


def page_id(hash_: str) -> str | None:
    """The page a ``#id=...`` address opens (decoded, without its other parts such as ``&c=``); else None."""
    if not hash_.startswith("#id="):
        return None
    return urllib.parse.unquote(hash_[len("#id="):].split("&")[0]) or None


def _get_json(url: str):
    with urllib.request.urlopen(url, timeout=300) as r:
        return json.load(r)


class Checkpoint:
    """A crawl's progress on disk, so a crawl that stops (a browser that dies, a killed build) carries on.

    Each answer is written as it arrives (its body file first, then a line naming it, so a line always has
    its file); the pages still to open are rewritten after each page. A checkpoint belongs to one demo:
    the settings and the Explorer it was saved from (``fingerprint``); one for other settings is refused."""

    def __init__(self, folder: Path, base: str, cfg: dict):
        self.dir = Path(folder)
        self.fingerprint = hashlib.sha256(json.dumps([base.rstrip("/"), cfg], sort_keys=True).encode()).hexdigest()[:16]
        self._n = 0

    def load(self) -> dict | None:
        """``{"saved", "visits", "done", "seen"}`` from an earlier crawl of this demo; None if there is none."""
        prog = self.dir / "progress.json"
        if not prog.exists():                        # stopped before its first page finished: nothing to keep
            self.clear()
            return None
        state = json.loads(prog.read_text(encoding="utf-8"))
        if state.get("fingerprint") != self.fingerprint:
            raise SystemExit(f"{self.dir} holds a crawl of other settings or another Explorer: "
                             "rerun with --fresh to start over")
        saved = {}
        index = self.dir / "answers.jsonl"
        for line in (index.read_text(encoding="utf-8").splitlines() if index.exists() else []):
            try:
                k, status, f = json.loads(line)
            except ValueError:                       # a line cut short when the crawl stopped
                continue
            saved[k] = (status, (self.dir / "bodies" / f).read_bytes())
            self._n = max(self._n, int(f) + 1)
        return {"saved": saved, "visits": state["visits"], "done": state["done"], "seen": set(state["seen"])}

    def answer(self, key: str, status: int, body: bytes) -> None:
        (self.dir / "bodies").mkdir(parents=True, exist_ok=True)
        f = str(self._n)
        self._n += 1
        (self.dir / "bodies" / f).write_bytes(body)
        with open(self.dir / "answers.jsonl", "a", encoding="utf-8") as fh:
            fh.write(json.dumps([key, status, f], ensure_ascii=False) + "\n")

    def progress(self, visits: list, done: int, seen: set) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        tmp = self.dir / "progress.json.tmp"
        tmp.write_text(json.dumps({"fingerprint": self.fingerprint, "visits": visits, "done": done,
                                   "seen": sorted(seen)}, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, self.dir / "progress.json")

    def clear(self) -> None:
        shutil.rmtree(self.dir, ignore_errors=True)


def _watchdog(limit_s: float, last: list) -> None:
    """Stop the process if no page finishes for *limit_s*: a browser that dies can leave the crawl waiting
    for ever with no error. Exits 75 (try again); the checkpoint lets the rerun carry on."""
    def run():
        while True:
            time.sleep(min(30.0, limit_s))
            if time.monotonic() - last[0] > limit_s:
                print(f"no page finished in {limit_s:.0f} s: stopping; rerun to carry on", file=sys.stderr, flush=True)
                os._exit(75)
    threading.Thread(target=run, daemon=True).start()


def crawl(base: str, cfg: dict, log=print, checkpoint: Checkpoint | None = None) -> dict[str, tuple[int, bytes]]:
    """Open every page of the demo against the live Explorer at *base*; return every GET answer by key.

    With a *checkpoint*, answers and the pages still to open are kept on disk as it goes, and a crawl
    that stopped carries on from the page it was on."""
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        raise SystemExit("saving a demo needs Playwright: pip install playwright (and Chrome, or "
                         "`playwright install chromium`)")
    html = with_config((STATIC / "index.html").read_text(encoding="utf-8"), page_config(cfg, recording=True))
    saved: dict[str, tuple[int, bytes]] = {}
    pending: set = set()
    with sync_playwright() as p:
        try:
            browser = p.chromium.launch(channel="chrome", headless=True)
        except Exception:
            browser = p.chromium.launch(headless=True)
        try:
            page = browser.new_page(viewport={"width": 1440, "height": 900})

            def route(r):
                req = r.request
                if req.method != "GET":                  # never record, chat or change anything
                    return r.abort()
                if urlsplit(req.url).path in ("/", "/index.html"):
                    return r.fulfill(status=200, content_type="text/html; charset=utf-8", body=html)
                return r.continue_()
            page.route("**/*", route)
            page.on("request", lambda req: pending.add(req) if "/api/" in req.url else None)
            page.on("requestfailed", lambda req: pending.discard(req))

            def done(resp):
                req = resp.request
                pending.discard(req)
                k = request_key(resp.url)
                if k is None or req.method != "GET":
                    return
                try:
                    saved[k] = (resp.status, resp.body())
                except Exception:                        # a body the browser dropped: the demo says "not saved"
                    return
                if checkpoint is not None:
                    checkpoint.answer(k, *saved[k])
            page.on("response", done)

            def settle():
                quiet_since, start = None, time.monotonic()
                while time.monotonic() - start < cfg["timeout_s"]:
                    page.wait_for_timeout(250)
                    if pending:
                        quiet_since = None
                    elif quiet_since is None:
                        quiet_since = time.monotonic()
                    elif time.monotonic() - quiet_since >= cfg["wait_s"]:
                        return True
                return False

            visits = [{"label": "start page", "hash": "", "hop": 0}] + [dict(v, hop=0) for v in cfg["pages"]]
            seen = {page_id(v["hash"]) or v["hash"] for v in visits}
            i = 0
            earlier = checkpoint.load() if checkpoint is not None else None
            if earlier:
                saved.update(earlier["saved"])
                visits, i, seen = earlier["visits"], earlier["done"], earlier["seen"]
                log(f"carrying on from page {i + 1} of {len(visits)} so far ({len(saved)} answers already saved)")
            last = [time.monotonic()]
            _watchdog(max(600.0, 3 * cfg["timeout_s"]), last)
            while i < len(visits):
                v = visits[i]
                i += 1
                page.goto(base.rstrip("/") + "/" + v["hash"], wait_until="load", timeout=cfg["timeout_s"] * 1000)
                ok = settle()
                h = page.evaluate("() => document.documentElement.scrollHeight")
                for y in range(0, h, 700):                  # cards drawn as they scroll into view
                    page.evaluate(f"() => window.scrollTo(0, {y})")
                    page.wait_for_timeout(150)
                ok = settle() and ok
                # controls that load more without changing the address (a browse table's subcategories):
                # click each once, so what they load is saved too
                for sel in cfg["click"]:
                    for n in range(page.locator(sel).count()):
                        try:
                            page.locator(sel).nth(n).click(timeout=5000)
                        except Exception:
                            continue
                        ok = settle() and ok
                log(f"  {v['label']:<34} {len(saved):>5} answers saved" + ("" if ok else "  (still loading at the time limit)"))
                if v["hop"] < cfg["follow"] and v["hash"].startswith("#id="):
                    # the pages this one links to (its gene, mRNA, regulators, reactions...), so a visitor can
                    # follow a molecule; the first follow_cap in page order, so a long list (every gene a
                    # regulator controls) stays bounded
                    links = page.eval_on_selector_all("#side a[href^='#id='], #content a[href^='#id=']",
                                                      "els => els.map(e => [e.getAttribute('href'), e.textContent])")
                    new = []
                    for href, text in links:
                        pid = page_id(href)
                        if pid and pid not in seen and len(new) < cfg["follow_cap"]:
                            seen.add(pid)
                            new.append({"label": "→ " + " ".join(text.split())[:30], "hash": "#id=" + urllib.parse.quote(pid, safe=""),
                                        "hop": v["hop"] + 1})
                    visits.extend(new)
                if v["hash"] == "" and cfg["start_page_links"]:
                    # the start page's own cards (the model's categories, measurements, the whole cell, the
                    # map): what a visitor clicks first, so their pages are saved too
                    page.evaluate("() => window.scrollTo(0, 0)")
                    for href, text in page.eval_on_selector_all(
                            "#browse-row a[href^='#']", "els => els.map(e => [e.getAttribute('href'), e.textContent])"):
                        if href not in seen:
                            seen.add(href)
                            visits.append({"label": " ".join(text.split())[:30], "hash": href, "hop": cfg["follow"]})
                last[0] = time.monotonic()
                if checkpoint is not None:
                    checkpoint.progress(visits, i, seen)
        finally:
            browser.close()
    return saved


def search_list(base: str, cfg: dict, index_dir: Path, saved: dict) -> dict:
    """The model's names for search in the demo, each marked saved or not."""
    meta = _get_json(base.rstrip("/") + "/api/meta")
    sha = (meta.get("sim_data_sha256") or "")[:16]
    views = sorted(Path(index_dir).glob(f"views/name_index_{sha}_*.json"), key=lambda f: f.stat().st_mtime)
    if not sha or not views:
        raise SystemExit(f"no name index for this model's build ({sha or 'unknown'}) in {index_dir}/views")
    view = json.loads(views[-1].read_text(encoding="utf-8"))
    from viva_wholecell_explorer.name_index import NameIndex      # as the server reads it: with the reaction-only names
    view["entries"] = NameIndex(entries=view["entries"], meta=view.get("meta", {}), reactions=view.get("reactions", {})).entries
    opened = {dict(q).get("id") for path, q in map(json.loads, saved) if path == "entity" and saved_ok(saved, path, q)}
    keep = ("name", "kind", "in_model", "reaction_only", "in_medium", "medium_mM", "medium_unlimited", "n_reactions", "total_count", "texts")
    entries = [dict({k: e.get(k) for k in keep}, id=eid, saved=eid in opened) for eid, e in view["entries"].items()]
    procs = _get_json(base.rstrip("/") + "/api/processes?run=" + urllib.request.quote(cfg["run"])).get("processes", [])
    page_ids = {p["hash"][len("#id="):] for p in cfg["pages"] if p["hash"].startswith("#id=")}
    from viva_wholecell_explorer.name_index import HOW_LABEL, HOW_RANK
    return {"entries": entries, "how_rank": HOW_RANK, "how_label": HOW_LABEL,
            "processes": [{"path": p["path"], "label": p["label"], "kind": p["kind"],
                           "saved": ("process:" + p["path"]) in page_ids} for p in procs]}


def saved_first(base: str, cfg: dict, saved: dict, log=print) -> int:
    """Put the demo's own pages first in every saved browse table (its first page, unfiltered).

    A table's first page holds the model's first hundred rows, which may hold none of the pages the demo
    saved. Each saved page that belongs in the table is moved to the top, marked ``demo_saved`` (the page
    shades it), with its row as the live Explorer gives it (asked for by id); the rest follow
    as they were. Returns how many rows were moved up."""
    ids = [p["hash"][len("#id="):] for p in cfg["pages"] if p["hash"].startswith("#id=")]
    moved = 0
    for k in list(saved):
        path, query = json.loads(k)
        status, body = saved[k]
        q = dict(query)
        if path != "catalog" or status != 200 or q.get("q") or q.get("page", "0") != "0":
            continue
        d = json.loads(body)
        rows = d.get("rows") or []
        by_id = {r.get("id"): r for r in rows}
        top = []
        for eid in ids:
            row = by_id.get(eid)
            if row is None:                                  # not on the first page: ask for it by id
                ask = dict(q, q=eid)
                url = base.rstrip("/") + "/api/catalog?" + urllib.parse.urlencode(ask)
                row = next((r for r in _get_json(url).get("rows") or [] if r.get("id") == eid), None)
            if row is not None:
                top.append(dict(row, demo_saved=True))           # the page shades it
        if not top:
            continue
        first = {r["id"] for r in top}
        d["rows"] = top + [r for r in rows if r.get("id") not in first]
        saved[k] = (status, json.dumps(d, separators=(",", ":"), ensure_ascii=False).encode("utf-8"))
        moved += len(top)
        log(f"  {q.get('kind', '?')}{'/' + q['sub'] if q.get('sub') else ''}: {len(top)} saved pages listed first")
    return moved


def saved_ok(saved: dict, path: str, q: list) -> bool:
    k = json.dumps([path, q], separators=(",", ":"), ensure_ascii=False)
    return k in saved and saved[k][0] == 200


def write_site(out: Path, cfg: dict, saved: dict, names: dict) -> dict:
    """Write the demo folder; returns its size and counts."""
    out = Path(out)
    if out.exists():
        shutil.rmtree(out)
    (out / "api").mkdir(parents=True)
    index = {}
    for n, (k, (status, body)) in enumerate(sorted(saved.items())):
        f = f"{n}.json"
        (out / "api" / f).write_bytes(body)
        index[k] = {"f": f, "s": status}
    (out / "api" / "index.json").write_text(json.dumps(index, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    (out / "search.json").write_text(json.dumps(names, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    html = with_config((STATIC / "index.html").read_text(encoding="utf-8"), page_config(cfg, recording=False))
    (out / "index.html").write_text(html, encoding="utf-8")
    (out / ".nojekyll").write_text("", encoding="utf-8")
    size = sum(f.stat().st_size for f in out.rglob("*") if f.is_file())
    return {"answers": len(index), "bytes": size, "errors": sum(1 for v in index.values() if v["s"] >= 400)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--url", required=True, help="a running Explorer with the demo's run (its --run)")
    ap.add_argument("--pages", required=True, type=Path, help="the demo's settings and pages (TOML)")
    ap.add_argument("--index-dir", required=True, type=Path, help="that Explorer's --index-dir (for the name list)")
    ap.add_argument("--out", required=True, type=Path, help="the folder to write (replaced)")
    ap.add_argument("--fresh", action="store_true",
                    help="start over, discarding the progress an earlier, unfinished crawl kept in <out>.partial")
    a = ap.parse_args(argv)
    cfg = load_config(a.pages)
    runs = [r["name"] for r in _get_json(a.url.rstrip("/") + "/api/runs").get("runs", [])]
    if cfg["run"] not in runs:
        raise SystemExit(f"the Explorer at {a.url} has no run {cfg['run']!r} (it has: {', '.join(runs) or 'none'})")
    print(f"saving {len(cfg['pages'])} pages of run {cfg['run']} from {a.url}")
    checkpoint = Checkpoint(a.out.with_name(a.out.name + ".partial"), a.url, cfg)
    if a.fresh:
        checkpoint.clear()
    saved = crawl(a.url, cfg, checkpoint=checkpoint)
    saved_first(a.url, cfg, saved)
    names = search_list(a.url, cfg, a.index_dir, saved)
    info = write_site(a.out, cfg, saved, names)
    checkpoint.clear()
    print(f"wrote {a.out}: {info['answers']} answers ({info['errors']} errors), {info['bytes'] / 1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
