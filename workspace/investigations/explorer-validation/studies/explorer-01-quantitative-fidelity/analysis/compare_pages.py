"""Study 1: the numbers and charts the pages show, against the replies those pages got from the server. Run with a Python that has Playwright.

    python compare_pages.py <run> --model v2ecoli --server http://localhost:8451 --part tables --out results/pages_x.json

Every number is read as shown, and is right if the server's value, rounded to the digits shown, gives it.
"""
import argparse
import json
import math
import random
import re
import urllib.parse
import urllib.request
from pathlib import Path

from playwright.sync_api import sync_playwright

import reference as ref

UP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")
NUMBER = re.compile(r"([+−-]?)(\d[\d,]*(?:\.\d+)?)(?:×10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)|e([+-]?\d+))?\s?([kMB%])?(?![\w])")


def read(text: str):
    """(value, half a unit of the last digit shown), or None when the text shows no number."""
    m = NUMBER.search(text)
    if not m:
        return None
    sign, digits, up, e, suffix = m.groups()
    exp = int(up.translate(UP)) if up else int(e) if e else 0
    scale = 10.0 ** exp * {"k": 1e3, "M": 1e6, "B": 1e9, "%": 1e-2}.get(suffix, 1.0)
    digits = digits.replace(",", "")
    places = len(digits.split(".")[1]) if "." in digits else 0
    return (-1 if sign in "−-" and sign else 1) * float(digits) * scale, 0.5 * 10.0 ** -places * scale


def shows(text: str, value) -> bool:
    r = read(text)
    if r is None or value is None:
        return r is None and value is None
    return abs(r[0] - float(value)) <= r[1] * (1 + 1e-6) + 1e-12 * abs(float(value))


KEEP = """(() => { window.__kept = []; const f = window.fetch;                 // the page's own requests, kept as it reads them
  window.fetch = async (...a) => { const r = await f(...a); const u = String(a[0] && a[0].url || a[0]);
    if (/(^|\\/)api\\//.test(u)) { const c = r.clone(); c.text().then(t => window.__kept.push([u, t])).catch(() => {});
      if (window.__alter) { const d = await r.json(); window.__alter(u, d); return new Response(JSON.stringify(d), {status: r.status, headers: {'Content-Type': 'application/json'}}); } }
    return r; } })()"""

# the reader's own control: the page is given altered replies, the reader compares with the true ones
ALTER = """window.__alter = (u, d) => {
  if (u.includes('catalog') && d.rows) d.rows.forEach((r, i) => { if (i % 2) for (const c of d.columns) if (typeof r[c.key] === 'number') r[c.key] = r[c.key] * 1.1 + 1; });
  if (u.includes('api/cell') && d.series) { d.series.volume.pop(); d.series.dry_mass[1000] *= 1.05; } }"""

CHARTS = """() => [...document.querySelectorAll('.chost')].filter(h => h._series && h.querySelector('svg') && !h.querySelector('.chost')).map((h, i) => {
  h.dataset.study1 = i;
  const svg = h.querySelector('svg'), hit = svg.querySelector('.hit, #hit');
  const vb = svg.viewBox.baseVal, r = svg.getBoundingClientRect();
  return {i, title: h._title || '', unit: h._unit || '', yunit: [...svg.querySelectorAll('.yunit, .axtitle, text[transform]')].map(t => t.textContent),
    aria: svg.getAttribute('aria-label') || '', w: vb.width, seen: r.width > 0, heading: (h.closest('section, .psec, .panel') || h.parentElement).innerText.slice(0, 200),
    hit: hit && {x: +hit.getAttribute('x'), w: +hit.getAttribute('width')},
    ticks: [...svg.querySelectorAll('.gridline')].map(g => [+g.getAttribute('y1'), g.nextElementSibling ? g.nextElementSibling.textContent : '']),
    paths: [...svg.querySelectorAll('path[fill=none]')].map(p => p.getAttribute('d')),
    series: h._series.map(s => ({name: s.name, t: [...s.t], v: [...s.v].map(x => x == null || Number.isNaN(x) ? null : x)}))};
})"""


# every chart outside the large frames: the small ones by their class, whatever their number of points, and any other long line
SMALL = """() => [...document.querySelectorAll('svg')].filter(s => !s.closest('.chost') && s.getBoundingClientRect().width > 40).map(s => {
  const d = [...s.querySelectorAll('path')].map(p => p.getAttribute('d') || ''), n = Math.max(0, ...d.map(x => (x.match(/[ML]/g) || []).length));
  return {points: n, tiny: !!s.closest('.mini, .spark'), says: s.getAttribute('aria-label') || (s.closest('.mini') ? 'tiny chart in a table' : ''), near: (s.closest('[title]') || s).getAttribute('title') || '',
    text: (s.parentElement.parentElement || s.parentElement).innerText.slice(0, 160), lines: [...s.querySelectorAll('path[fill=none]')].map(p => p.getAttribute('d') || '')} }).filter(x => x.tiny || x.points >= 50)"""


def small_line(path, arrays):
    """What a small chart's line draws: the reply's list it follows, how many steps that list has, and how far off any point is."""
    drawn, best = points(path), None
    for v in arrays.values():
        at = [k for k, x in enumerate(v) if x is not None]
        if len(at) != len(drawn) or len(drawn) < 3:
            continue
        for t in [range(len(v))] + [u for u in arrays.values() if len(u) == len(v) and u is not v and None not in u and all(b > a for a, b in zip(u, u[1:]))]:
            o = off([(t[k], v[k]) for k in at], drawn)
            if o is not None and (best is None or o < best["off"]):
                best = {"points": len(v), "not_recorded": len(v) - len(at), "off": o}
    return {"drawn": len(drawn), **(best or {"points": len(drawn), "not_recorded": 0, "off": None})}


class Pages:
    def __init__(self, browser, base, run, seed, control=False):
        self.pg = browser.new_page(viewport={"width": 1440, "height": 1000})
        self.pg.add_init_script(KEEP)
        if control:
            self.pg.add_init_script(ALTER)
        self.pg.set_default_timeout(20000)
        self.base, self.run, self.replies = base.rstrip("/"), run, {}
        self.values, self.charts, self.rnd = [], [], random.Random(seed)
        self.asked, self.view, self.small, self.nothing = {}, "", [], []
        self.there = []                                                     # kinds with few values: how many there are in all

    def open(self, address: str, wait: str):
        self.pg.goto("about:blank")
        self.pg.goto(f"{self.base}/?run={self.run}{self.view}#{address}")
        self.pg.locator(wait).first.wait_for(timeout=30000)
        try:
            self.pg.wait_for_load_state("networkidle", timeout=8000)
        except Exception:
            pass
        self.pg.wait_for_timeout(700)
        self.keep()
        self.address = address

    def keep(self):
        self.replies = {}
        for url, text in self.pg.evaluate("window.__kept"):
            try:
                self.replies.setdefault(url.split("api/", 1)[1].split("?")[0], []).append((urllib.parse.parse_qs(url.split("?", 1)[1] if "?" in url else ""), json.loads(text)))
            except ValueError:
                pass

    def reply(self, api, **q):
        for query, r in self.replies.get(api, []):
            if all(query.get(k) == [v] for k, v in q.items()):
                return r
        url = f"{self.base}/api/{api}?" + urllib.parse.urlencode({"run": self.run, **q})
        if url not in self.asked:
            with urllib.request.urlopen(url, timeout=60) as r:
                self.asked[url] = json.loads(r.read())
        return self.asked[url]

    def value(self, page, kind, where, text, value, unit=None, basis=None):
        self.values.append({"page": page, "kind": kind, "where": where, "shown": text.strip(), "server": value, "right": shows(text, value), "unit": unit, "basis": basis})

    def draw(self, page, each=None):
        """Every chart on the page: its points against the server's reply, where they are drawn, and one value on pointing at it."""
        found = [c for c in self.pg.evaluate(CHARTS) if c["seen"]]
        if each and len(found) > each:
            found = self.rnd.sample(found, each)
        arrays = {}
        for rs in self.replies.values():
            for _, r in rs:
                gather(r, arrays)
        for x in self.pg.evaluate(SMALL):
            self.small.append({"page": page, "address": self.address, **x, "lines": [small_line(d, arrays) for d in x["lines"]]})
        for c in found:
            for k, s in enumerate(c["series"]):
                keep = [(t, v) for t, v in zip(s["t"], s["v"]) if v is not None]
                drawn = points(c["paths"][k]) if k < len(c["paths"]) and c["paths"][k] else []
                self.charts.append({"page": page, "address": self.address, "title": c["title"], "series": s["name"], "unit": c["unit"], "axis": c["yunit"], "aria": c["aria"],
                                    "points": len(s["v"]), "not_recorded": len(s["v"]) - len(keep), "drawn": len(drawn), "first": s["t"][0] if s["t"] else None, "last": s["t"][-1] if s["t"] else None,
                                    "in_reply": key(s["v"]) in arrays, "multiple_of_reply": key(s["v"]) in arrays or multiple(s["v"], arrays.values()), "off": off(keep, drawn), "axis_off": None if len(c["yunit"]) > 1 and k == 0 and len(c["series"]) > 1 else axis(c["ticks"], keep, drawn),
                                    "axis_labels": [t for _, t in c["ticks"]]})
            if c["hit"] and len(c["series"]) == 1 and len(c["series"][0]["t"]) > 1:
                self.point(page, c)

    def point(self, page, c):
        s = c["series"][0]
        loc = self.pg.locator(f'[data-study1="{c["i"]}"]')
        loc.scroll_into_view_if_needed(timeout=5000)
        b = loc.locator("svg").first.bounding_box()
        x = c["hit"]["x"] + self.rnd.uniform(0.03, 0.97) * c["hit"]["w"]
        self.pg.mouse.move(b["x"] + x * b["width"] / c["w"], b["y"] + b["height"] * 0.5)
        got = loc.evaluate("""h => { const x = h.querySelector('.xh, #xh'); const own = [...h.querySelectorAll('.tip')].filter(e => e.getClientRects().length)[0] || h;   // a frame may hold a second chart, with a label of its own
            const b = [...own.querySelectorAll('b')].filter(e => e.getClientRects().length && !e.closest('.clegend'));
            return x && x.getAttribute('visibility') === 'visible' && b.length ? [+x.getAttribute('x1'), b[b.length - 1].textContent, b[b.length - 1].parentElement.innerText] : null }""")
        if not got:
            return
        end = s["t"][-1]
        at = min(range(len(s["t"])), key=lambda i: abs(c["hit"]["x"] + s["t"][i] / end * c["hit"]["w"] - got[0]))
        self.value(page, "chart, pointing at it", f"{c['title']}, {s['t'][at]:g} s", got[1], s["v"][at], unit=c["unit"], basis=" ".join(c["yunit"]) + " | " + got[2].replace("\n", " "))


def key(v):
    return len(v), hash(tuple(v))


def multiple(v, arrays):
    """Whether v is one of the reply's lists times one number: a sum per bin shown per minute, say. The number, or False."""
    for r in arrays:
        if len(r) == len(v) and all((x is None) == (y is None) for x, y in zip(r, v)):
            pairs = [(x, y) for x, y in zip(r, v) if x is not None]
            big = max(pairs, key=lambda p: abs(p[0]), default=None)
            if big and big[0] and big[1]:
                f = big[1] / big[0]
                if all(abs(x * f - y) <= 1e-9 * abs(big[1]) for x, y in pairs):
                    return f
    return False


def gather(r, out):
    if isinstance(r, dict):
        for x in r.values():
            gather(x, out)
    elif isinstance(r, list):
        if len(r) > 1 and all(x is None or isinstance(x, (int, float)) for x in r[:3]):
            try:
                out[key(r)] = r
            except TypeError:
                pass
        elif r and isinstance(r[0], (dict, list)):
            for x in r:
                gather(x, out)


def points(path: str) -> list:
    """The points a chart's line goes through. A step chart goes across, then up or down to each next point."""
    out, x = [], None
    for cmd, args in re.findall(r"([MLHV])([^MLHVZ]*)", path):
        if cmd == "H":
            x = float(args)
        elif cmd == "V":
            out.append((x, float(args)))
        else:
            x, y = map(float, args.split(","))
            out.append((x, y))
    return out


def line(xy):
    """Least-squares a, b of y = a x + b, each distinct point once: a value held for most of a run would pull the line to its own rounding."""
    xy = sorted(set(xy))
    n = len(xy)
    mx, my = sum(x for x, _ in xy) / n, sum(y for _, y in xy) / n
    d = sum((x - mx) ** 2 for x, _ in xy)
    a = sum((x - mx) * (y - my) for x, y in xy) / d if d else 0.0
    return a, my - a * mx


def off(points, drawn):
    """How far, in pixels, any drawn point is from where its time and value put it. Drawn to 0.1, so up to about 0.06 is rounding."""
    if len(points) != len(drawn) or len(points) < 3:
        return None
    worst = 0.0
    for k in (0, 1):
        xy = [(p[k], d[k]) for p, d in zip(points, drawn)]
        a, b = line(xy)
        worst = max(worst, max(abs(a * x + b - y) for x, y in xy))
    return worst


def axis(ticks, points, drawn):
    """How far, in pixels, any tick of the value axis is from the height its label says, beyond the label's own rounding."""
    if len(points) != len(drawn) or len(points) < 3 or max(p[1] for p in points) == min(p[1] for p in points):
        return None
    a, b = line([(p[1], d[1]) for p, d in zip(points, drawn)])
    worst = None
    for y, text in ticks:
        r = read(text)
        if r:
            worst = max(worst or 0.0, abs(a * r[0] + b - y) - (abs(a) * r[1] if re.search(r"[.kMB%]", text) else 0.0))
    return worst


# ---- the pages

def tables(P, model):
    kinds = ["metabolites", "proteins", "complexes", "tus", "reactions", "parameters", "tfs"] + (["unique"] if model == "v2ecoli" else [])
    for kind in kinds:
        P.open(f"browse={kind}", ".btab tbody tr, .bempty")
        got = [r for q, r in P.replies.get("catalog", []) if r.get("kind") == kind]
        if not got:
            continue
        r = got[-1]
        cells = P.pg.evaluate("() => [...document.querySelectorAll('.btab tbody tr')].map(t => [...t.children].map(c => c.innerText))")
        heads = P.pg.evaluate("() => [...document.querySelectorAll('.btab thead th')].map(t => t.innerText)")
        basis = P.pg.evaluate("() => [...document.querySelectorAll('.bhead-tools [aria-pressed=true], .bhead-tools .on')].map(b => b.innerText).join(', ')")
        for j, c in enumerate(r["columns"]):
            if c["kind"] not in ("num", "signed", "sci", "pct") and not any(isinstance(x.get(c["key"]), (int, float)) for x in r["rows"]):
                continue
            have = [i for i, x in enumerate(r["rows"]) if isinstance(x.get(c["key"]), (int, float)) and not isinstance(x.get(c["key"]), bool) and i < len(cells)]
            for i in P.rnd.sample(have, min(12, len(have))):
                P.value(f"list of {kind}", c["label"], f"{r['rows'][i].get('id')}, row {i}", cells[i][j], r["rows"][i][c["key"]], unit=heads[j], basis=basis if c.get("run") else "model build")


def molecules(P, model):
    if model == "v2ecoli":
        cat = {k: 6 for k in ("metabolites", "proteins", "complexes", "tus")}
    else:
        cat = {"metabolites": 4, "proteins": 12, "complexes": 8, "tus": 10}
    for kind, n in cat.items():
        rows = P.reply("catalog", kind=kind, size="200", sort="start", dir="desc")["rows"]
        for row in P.rnd.sample(rows, min(n, len(rows))):
            molecule(P, kind, str(row["id"]))


def molecule(P, kind, i):
    P.open("id=" + urllib.parse.quote(i, safe=""), "#run .ptitle, #run svg, #run .cat")
    page = f"page of a molecule ({kind})"
    r = P.reply("run-molecule", id=i)
    text = P.pg.locator("#run").inner_text()
    for s in r.get("species", []):
        m = re.search(re.escape(s["species"]) + r" · initial → final: (\S+) → (\S+) \(net ([^)]+)\)", text)
        if m:
            for k, x in zip(("initial", "final", "net"), m.groups()):
                P.value(page, f"count, {k}", s["species"], x.rstrip("."), s[k], unit="count per cell", basis=" ".join(text[m.start():m.end() + 160].split()))
    got = P.pg.evaluate("""() => [...document.querySelectorAll('#run tr[title]')].map(t => [t.title.split(' — ')[0], [...t.querySelectorAll('[data-v]')].map(x => x.dataset.v), t.lastElementChild.innerText])""")
    want = {w["path"]: w for s in r.get("species", [])[:1] for w in s["writers"]}
    for path, bars, net in got:
        if path in want and len(r["species"]) == 1:
            for b in bars:
                k, x = b.split(" ", 1)
                P.value(page, f"by process, {k}", f"{i}, {path}", x, abs(want[path][k]), unit="molecules", basis="cumulative over the run")
            P.value(page, "by process, net", f"{i}, {path}", net, want[path]["net"], unit="molecules", basis="cumulative over the run")
    e = P.reply("expression", id=i) if kind == "proteins" else {}
    c = ((e.get("monomer") or {}).get("run") or {})
    m = re.search(r"count, initial → final\s+(\S+) → (\S+)", text)
    if c and m:
        P.value(page, "protein in all its forms, initial", i, m.group(1), c["first"], unit="count", basis="Protein counts include copies in complexes" if "include copies in complexes" in text else None)
        P.value(page, "protein in all its forms, final", i, m.group(2), c["last"], unit="count", basis="Protein counts include copies in complexes" if "include copies in complexes" in text else None)
    m = re.search(r"\bPROTEIN\n[\s\S]{0,60}?half-life\s+([\d.,]+) (min|h)", text)
    if m and (e.get("monomer") or {}).get("half_life_min"):
        P.value(page, "protein half-life", i, m.group(1), e["monomer"]["half_life_min"] / (60 if m.group(2) == "h" else 1), unit=m.group(2), basis="model input")
    P.draw(page)

def reactions(P, model):
    rows = P.reply("catalog", kind="reactions", size="200", f="t:metabolic,ran" if model == "v2ecoli" else "t:metabolic")["rows"]
    rows = [r for r in rows if r.get("type_key") == "metabolic"] or rows
    for row in P.rnd.sample(rows, min(14, len(rows))):
        P.open("id=" + urllib.parse.quote("reaction:" + row["id"], safe=""), "#side h1")
        P.draw("page of a reaction")
        r, text = P.reply("reaction", id=row["id"]), P.pg.evaluate("document.body.innerText")
        P.reaction_text = text
        st = r.get("stats") or {}
        for kind, rule, v, unit in (("mean rate", r"(\S+) reactions/s\s+mean rate", abs(st.get("mean") or 0), "reactions/s"), ("highest rate", r"(\S+) reactions/s\s+peak", abs(st.get("peak") or 0), "reactions/s"),
                                    ("rate added up", r"(\S+)\s+Σ \|rate\|", st.get("turnovers"), "reactions"), ("steps active", r"(\S+)\s+of time steps with", st.get("active_frac"), "of time steps")):
            m = re.search(rule, text)
            if m and st:
                P.value("page of a reaction", kind, row["id"], m.group(1), v, unit=unit, basis=text[m.start():m.end() + 40].replace("\n", " "))


def cell(P, model):
    P.open("cell", ".chost svg")
    P.draw("whole cell")
    r, text = P.reply("cell"), P.pg.evaluate("document.body.innerText")
    c = r["cell"]
    m = re.search(r"([\d.,]+) → ([\d.,]+) fg \(×([\d.]+)\) over (\S+) min", text)
    if m:
        for x, k in zip(m.groups(), ("dry_mass_start", "dry_mass_end", "dry_mass_fold", "duration_min")):
            P.value("whole cell", k.replace("_", " "), P.run, x, c[k], unit={"duration_min": "min", "dry_mass_fold": "×"}.get(k, "fg"), basis="dry mass of one cell")
    m = re.search(r"doubling time (\S+) min", text)
    if m:
        P.value("whole cell", "doubling time", P.run, m.group(1), c["doubling_min"], unit="min", basis="from the dry-mass fold change")
    m = re.search(r"([\d.]+) → ([\d.]+) fL", text)
    if m:
        for x, k in zip(m.groups(), ("volume_start", "volume_end")):
            P.value("whole cell", k.replace("_", " "), P.run, x, c[k], unit="fL", basis="one cell")


def measurements(P, model):
    P.open("recorded", "tr.rec")
    rows = P.pg.evaluate("() => [...document.querySelectorAll('tr.rec')].filter(t => t.querySelector('a[title]')).map(t => [t.querySelector('a[title]').title, ...[...t.children].slice(1).map(c => c.innerText)])")
    cols = {c["column"]: c for g in P.reply("recorded")["groups"] for c in g["columns"]}
    for column, unit, text in P.rnd.sample([x for x in rows if x[0] in cols], min(90, len([x for x in rows if x[0] in cols]))):
        c = cols[column]
        ends = re.split(" → ", text) if "→" in text else [text.replace("constant", "")] * 1
        for x, k in zip(ends, ("first", "last")):
            if read(x):
                P.value("measurements", f"recorded number, {k}", column, x, c[k], unit=unit, basis=column)
    groups = sorted({c.split("__")[1] for c in cols})
    for g in P.rnd.sample(groups, min(5, len(groups))):
        first = next(c for c in cols if c.split("__")[1] == g)
        P.open("recorded=" + first, "#main, body")
        P.pg.wait_for_timeout(1500)
        P.draw(f"one listener", each=14)


def lineage(P, model):
    lines = json.loads(urllib.request.urlopen(P.base + "/api/runs").read()).get("lineages") or []
    if not lines:
        return
    d, name = lines[0]["path"], lines[0]["name"]
    P.run = urllib.parse.quote(f"recorded:{name}:{P.rnd.randrange(1, 11)}")
    P.view = "&view=multigen"
    cols = [c["column"] for c in P.reply("lineage-columns", dir=d)["columns"]]
    groups = sorted({c.split("__")[1] for c in cols})
    for g in P.rnd.sample(groups, min(6, len(groups))):                     # a page shows every column of one listener
        P.open("recorded=" + next(c for c in cols if c.split("__")[1] == g), "body")
        try:
            P.pg.locator(".chost svg").first.wait_for(timeout=9000)
        except Exception:
            P.nothing.append(f"{g}: no chart" + (", the page lists its columns as constant" if "Constant" in P.pg.evaluate("document.body.innerText") else ""))
            continue
        P.pg.wait_for_timeout(1500)
        P.keep()
        P.draw("one listener, across generations", each=6)
    ids = [r["id"] for r in P.reply("catalog", kind="proteins", size="200")["rows"]]
    for i in P.rnd.sample(ids, 8):
        P.open("id=" + urllib.parse.quote(i, safe=""), ".chost svg")
        P.pg.wait_for_timeout(1500)
        P.keep()
        P.draw("page of a molecule, across generations")
    P.view = ""
    P.open("cell", ".chost svg")
    P.draw("whole cell, one generation of a lineage")


def others(P, model):
    P.open("compartments", "table tbody tr[data-tag]")
    r = {c["tag"]: c for c in P.reply("compartments")["compartments"]}
    heads = P.pg.evaluate("() => [...document.querySelectorAll('table thead th')].map(t => t.innerText)")
    keys = {"Metabolites": "metabolites", "Proteins": "proteins", "Complexes": "complexes", "RNAs": "rnas", "Other molecules": "other"}
    for tag, cells in P.pg.evaluate("() => [...document.querySelectorAll('tr[data-tag]')].map(t => [t.dataset.tag, [...t.children].map(c => c.innerText)])"):
        for h, x in zip(heads, cells):
            k = keys.get(h) or ("protein_copies0" if h.startswith("Initial protein") else None)
            if k and k in r[tag]:
                P.value("compartments", h, tag, x if read(x) else "0", r[tag][k], unit=h, basis="model build")
    rows = [x for x in P.reply("catalog", kind="parameters", size="200")["rows"] if isinstance(x.get("value"), (int, float))]
    if any(x.get("href_id") for x in rows):
        P.nothing.append("parameters have no page of their own here: they are on the page of the process that uses them")
        rows = []
    for x in P.rnd.sample(rows, min(12, len(rows))):
        P.open("param=" + urllib.parse.quote(f"scalars:{x['id']}", safe=":"), "table tr")
        text = P.pg.evaluate("() => { const t = [...document.querySelectorAll('tr')].find(t => t.firstElementChild && t.firstElementChild.innerText === 'Value'); return t ? t.lastElementChild.innerText : null }")
        if text:
            P.value("page of a parameter", "value", x["id"], text, x["value"], unit=x.get("units") or None, basis="model input")
    procs = P.reply("catalog", kind="processes", size="60")["rows"]
    P.processes = procs


def views(P, model):
    r = P.reply("genome")
    genes = [g for g in r["genes"] if g.get("simulated")]
    for g in P.rnd.sample(genes, 10):
        P.open(f"genome&gene={g['id']}", "svg")
        text = P.pg.evaluate("document.body.innerText")
        m = re.search(r"Position\s+([\d,]+) → ([\d,]+) bp \(([\d,]+) bp\), (\S) strand", text)
        if m:
            ends = (g["from"], g["to"]) if g["forward"] else (g["to"], g["from"])
            for k, x, v in zip(("first base", "last base", "length"), m.groups(), (*ends, (g["to"] - g["from"]) % r["length"] + 1)):
                P.value("genome", k, g["id"], x, v, unit="bp", basis="position on the chromosome")
        m = re.search(r"([\d,]+) bp (counter-)?clockwise of", text)
        if m and model == "v2ecoli":
            P.value("genome", "distance from the origin", g["id"], m.group(1), abs(g["start"]), unit="bp", basis="from oriC")
    P.open("player", "#pl-range")
    d, n = P.reply("player"), len(P.reply("player")["time"])
    names = {**{k: v for k, v in (d.get("labels") or {}).items()}}
    for i in P.rnd.sample(range(1, n), 6):
        P.pg.evaluate("i => { const e = document.querySelector('#pl-range'); e.value = i; e.dispatchEvent(new Event('input', {bubbles: true})); e.dispatchEvent(new Event('change', {bubbles: true})); }", i)
        P.pg.wait_for_timeout(1200)
        text = P.pg.evaluate("document.body.innerText")
        at = int(P.pg.evaluate("document.querySelector('#pl-range').value"))
        text = text[text.find("Cell over the run"):text.find("Cell state summary")]
        for k, v in d["series"].items():
            m = re.search(rf"^{re.escape(names.get(k, k))} ([−+\d]\S*)$", text, re.M)
            if m and v[at] is not None:
                P.value("cell player", "reading at one time step", f"{k}, step {at}", m.group(1), v[at], unit=d["units"].get(k) or None, basis=names.get(k, k))
    P.open("map", "svg text")
    links = P.reply("process-map")
    label = {x["writer"]: x["label"] for x in links["nodes"]}
    want = {}
    for x in links["links"]:
        want.setdefault(f"{label[x['from']]} → {label[x['to']]}", x["per_tick"] + sum(u["per_tick"] for u in x["unique"]))
    lines = re.findall(r"^(.+ → .+)\t.*\t(\S+)\s*$", P.pg.evaluate("document.body.innerText"), re.M)
    for pair, x in P.rnd.sample(lines, min(12, len(lines))):
        if pair in want:
            P.value("process map", "molecules per time step", pair, x, want[pair], unit="molecules per time step", basis="estimated, not traced")
    procs = [str(x["id"]) for x in P.reply("catalog", kind="processes", size="100")["rows"]]
    first = P.rnd.sample(procs, min(9, len(procs)))
    rest = [i for i in procs if i not in first]
    for k, i in enumerate(first + P.rnd.sample(rest, len(rest))):
        if k >= 9 and sum(v["kind"] == "setting" for v in P.values) >= 10:          # the plan's least number for a kind
            break
        i = i.removeprefix("process:")
        P.open("id=" + urllib.parse.quote("process:" + i, safe=":"), "#side h1")
        rows = dict(re.findall(r"^(\w+)\t([^\t\n]+)", P.pg.evaluate("document.body.innerText"), re.M))
        st = {k: v for k, v in (P.reply("process", path=i).get("settings") or {}).items() if isinstance(v, (int, float)) and not isinstance(v, bool) and k in rows}
        for k, v in list(st.items())[:6]:
            P.value("page of a process", "setting", f"{i}, {k}", rows[k], v, unit=None, basis="value fixed at the start")
    else:                                                                      # every process page was opened: that is all there are
        P.there.append({"page": "page of a process", "kind": "setting", "values": sum(v["kind"] == "setting" for v in P.values)})


def networks(P, model):
    """The metabolism map and the whole network at three time steps: the largest fluxes, the exchange, how many reactions carry flux."""
    move = "([q, i]) => { const e = document.querySelector(q); e.value = i; e.dispatchEvent(new Event('input', {bubbles: true})); e.dispatchEvent(new Event('change', {bubbles: true})); }"
    for address, slider, page in (("metabolism", "#mm-range", "metabolism map"), ("network", "#net-range", "whole metabolic network")):
        try:
            P.open(address, slider)
        except Exception:
            P.nothing.append(f"{page}: no time course in this recording")
            continue
        P.pg.wait_for_timeout(2500)
        P.keep()
        last = int(P.pg.evaluate("q => document.querySelector(q).max", slider))
        for i in P.rnd.sample(range(1, last + 1), 3):
            P.pg.evaluate(move, [slider, i])
            P.pg.wait_for_timeout(2500)
            text = P.pg.evaluate("document.body.innerText")
            if page == "metabolism map":
                r = P.reply("metabolism-map", map="0")
                for x in r["off"]:
                    name = x["id"].replace(" (reverse)", " (reverse direction)")
                    m = re.search(rf"^{re.escape(name)} →\n(\S+)$", text, re.M)
                    if m:
                        P.value(page, "largest fluxes not on the map", f"{x['id']}, step {i}", m.group(1), x["series"][i], unit="mmol/L/s" if "largest fluxes at this time point (mmol/L/s)" in text else None, basis="one direction")
                for x in r["exchange"]:
                    m = re.search(rf"^{re.escape(x['id'])}\n(uptake|secretion) (\S+)$", text, re.M)
                    if m:
                        P.value(page, "exchange", f"{x['id']}, step {i}", m.group(2), abs(x["series"][i]), unit="molecules per time step" if "Molecules per time step; uptake" in text else None, basis=m.group(1))
            else:
                r, row = P.reply("metabolic-network"), P.reply("metabolic-network-frames", i=str(i), n="1")["rows"][0]
                m = re.search(r"non-zero flux at this time point\s+([\d,]+) of ([\d,]+)", text)
                if m:
                    P.value(page, "reactions with flux", f"step {i}", m.group(1), sum(bool(x) for x in row), unit="reactions", basis="at this time point")
                for name, x in zip(r["active"], row):
                    m = x and re.search(rf"^{re.escape(name)}\n([−\d]\S*)$", text[text.find("Largest |net flux|"):], re.M)
                    if m:
                        P.value(page, "largest net fluxes", f"{name}, step {i}", m.group(1), x, unit="mmol/L/s" if "at this time point (mmol/L/s)" in text else None, basis="net")


def everything(P, kind):
    """Every row of one list, not only the first page of it."""
    rows, k = [], 0
    while k == 0 or k * 200 < r["total"]:
        r = P.reply("catalog", kind=kind, size="200", page=str(k))
        rows, k = rows + r["rows"], k + 1
    return rows


def more(P, model):
    """More pages for the kinds of number that the other parts met fewer than 10 times. Every page opened here is read in full."""
    enough = lambda page, kinds, have: all(sum(v["page"] == page and v["kind"] == k for v in P.values) >= 10 - have for k in kinds)
    made = ("by process, made", "by process, used", "by process, net")
    todo = {"v2ecoli": {"metabolites": made, "tus": (*made, "count, initial", "count, final", "count, net")},
            "viva-mgen": {"tus": made, "complexes": ("count, initial", "count, final", "count, net", "chart, pointing at it")}}[model]
    for kind, kinds in todo.items():
        rows = everything(P, kind)
        for row in P.rnd.sample(rows, len(rows)):
            i = str(row["id"])
            s = P.reply("run-molecule", id=i).get("species", [])
            if kind != "complexes" and not (len(s) == 1 and s[0]["writers"]):
                continue                                                    # the page gives changes by process only for a molecule that changed, in one compartment
            molecule(P, kind, i)
            if enough(f"page of a molecule ({kind})", kinds, 0):
                break
    if model == "viva-mgen":                                                # short lists: those rows, and how many there are
        for kind in ("metabolites", "tfs", "parameters"):
            rows = everything(P, kind)
            for c in P.reply("catalog", kind=kind, size="200", page="0")["columns"]:
                n = sum(isinstance(x.get(c["key"]), (int, float)) and not isinstance(x.get(c["key"]), bool) for x in rows)
                if 0 < n < 10:
                    P.there.append({"page": f"list of {kind}", "kind": c["label"], "values": n})
        P.open("browse=metabolites", ".btab tbody tr")                      # the few values of a long list may be on its later pages
        while P.pg.locator("#b-next:not([disabled])").count():
            P.pg.click("#b-next")
            P.pg.wait_for_timeout(1500)
            P.keep()
            r = [r for q, r in P.replies["catalog"] if r.get("kind") == "metabolites"][-1]
            cells = P.pg.evaluate("() => [...document.querySelectorAll('.btab tbody tr')].map(t => [...t.children].map(c => c.innerText))")
            for j, c in enumerate(r["columns"]):
                if any(x["page"] == "list of metabolites" and x["kind"] == c["label"] for x in P.there):
                    for x, row in zip(r["rows"], cells):
                        if isinstance(x.get(c["key"]), (int, float)):
                            P.value("list of metabolites", c["label"], str(x["id"]), row[j], x[c["key"]], unit=c["label"], basis="count per cell")
        P.there.append({"page": "process map", "kind": "molecules per time step", "values": len(P.reply("process-map")["links"])})
    P.open("network", "#net-range")
    P.pg.wait_for_timeout(2500)
    P.keep()
    last = int(P.pg.evaluate("document.querySelector('#net-range').max"))
    for i in P.rnd.sample(range(1, last + 1), 10):
        P.pg.evaluate("i => { const e = document.querySelector('#net-range'); e.value = i; e.dispatchEvent(new Event('input', {bubbles: true})); e.dispatchEvent(new Event('change', {bubbles: true})); }", i)
        P.pg.wait_for_timeout(1500)
        m = re.search(r"non-zero flux at this time point\s+([\d,]+) of ([\d,]+)", P.pg.evaluate("document.body.innerText"))
        if m:
            row = P.reply("metabolic-network-frames", i=str(i), n="1")["rows"][0]
            P.value("whole metabolic network", "reactions with flux", f"step {i}", m.group(1), sum(bool(x) for x in row), unit="reactions", basis="at this time point")


def morelines(P, model):
    """More molecules across generations."""
    d = json.loads(urllib.request.urlopen(P.base + "/api/runs").read())["lineages"][0]
    P.run = urllib.parse.quote(f"recorded:{d['name']}:{P.rnd.randrange(1, 11)}")
    P.view = "&view=multigen"
    for i in P.rnd.sample([r["id"] for r in P.reply("catalog", kind="proteins", size="200")["rows"]], 6):
        P.open("id=" + urllib.parse.quote(i, safe=""), ".chost svg")
        P.pg.wait_for_timeout(1500)
        P.keep()
        P.draw("page of a molecule, across generations")


def plots(P, model):
    """The Plots page: recorded numbers, molecules and reactions drawn at random, six panels at a time."""
    cols = [c["column"] for g in P.reply("recorded")["groups"] for c in g["columns"]]
    kinds = ("metabolites", "proteins", "complexes", "tus")
    ids = [str(r["id"]) for k in kinds for r in P.rnd.sample(P.reply("catalog", kind=k, size="200", sort="start", dir="desc")["rows"], 12)]
    species = [s["species"] for i in ids for s in P.reply("run-molecule", id=i).get("species", [])[:1]]
    rates = ["reaction:" + r["id"] for r in P.rnd.sample(P.reply("catalog", kind="reactions", size="200", f="t:metabolic,ran")["rows"], 6)] if model == "v2ecoli" else []
    ask = P.rnd.sample(cols, min(10, len(cols))) + ["bulk:" + s for s in P.rnd.sample(species, min(14, len(species)))] + rates
    P.rnd.shuffle(ask)
    for k in range(0, len(ask), 6):
        P.open("plots=" + urllib.parse.quote(";".join(urllib.parse.quote(c, safe="") for c in ask[k:k + 6]), safe=""), ".plotpanel .chost svg, .plotpanel svg")
        P.pg.wait_for_timeout(2500)
        P.keep()
        P.draw("Plots")
        P.pg.evaluate("localStorage.clear()")                               # the page keeps its panels: the next six alone, none read twice


def variants(P, model):
    """The Compare variants page, given two variants by hand as a user does. What the page shows against the reply; the statistics are study 2's."""
    if model != "v2ecoli":
        P.nothing.append("Compare variants needs two recordings; there is one, and the page refuses to compare it with itself")
        return
    sides = [["run:basal_s0"], ["run:with_aa_s0"]]
    P.open("groups", "#g-run")
    for i, runs in enumerate(sides):
        for r in runs:
            P.pg.select_option(f'[data-add="{i}"]', r)
        P.pg.fill(f'[data-gname="{i}"]', f"variant {'AB'[i]}")
    P.pg.click("#g-run")
    P.pg.locator("#g-table .gtable tbody tr[data-i], #g-err:not(:empty)").first.wait_for(timeout=90000)
    P.pg.wait_for_timeout(800)
    P.keep()
    r = P.replies["comparison"][-1][1]
    unit = P.pg.evaluate("() => [...document.querySelectorAll('#g-table th')].map(t => t.innerText.replace(/\\s+/g, ' '))")
    rows = P.pg.evaluate("() => [...document.querySelectorAll('#g-table tr[data-i]')].map(t => [+t.dataset.i, [...t.children].map(c => c.innerText)])")
    for i, cells in P.rnd.sample(rows, min(20, len(rows))):
        for j, g in enumerate(r["groups"]):
            v = r["means"][j][i]
            P.value("Compare variants", "mean of a molecule", f"{r['molecules'][i]}, {g['name']}", cells[1 + j], v, unit=unit[1 + j], basis=unit[1 + j])
            if not P.values[-1]["right"] and read(cells[1 + j])[0] == float(f"{v:.3g}"):       # 3,292 shown as 3,290: three digits, which the page does not say
                P.values[-1]["why"] = "shown to three digits without saying so"
        x = cells[1 + len(r["groups"])]
        if read(x):
            P.value("Compare variants", "log2 fold change", r["molecules"][i], re.sub(r"[◆◇]", "", x), r["lfc"][0][i], unit=unit[-1], basis="log2 of (value + 1)")
    props = P.pg.evaluate("() => [...document.querySelectorAll('tr.gprop')].map(t => [+t.dataset.prop, [...t.children].map(c => c.innerText)])")
    for i, cells in props:
        p = r["properties"][i]
        for j, g in enumerate(r["groups"]):
            v = next((x["mean"] for x in p["groups"] if x["name"] == g["name"]), None)
            if v is not None:
                P.value("Compare variants", "mean of a cell property", f"{p['key']}, {g['name']}", re.sub(r"\(\d+\)\s*$", "", cells[1 + j]), v, unit=p.get("unit") or None, basis="mean of the replicates")
        e = (p.get("contrasts") or [{}])[0].get("estimate")
        if e is not None and read(cells[-1].replace("×", "", 1)):
            P.value("Compare variants", "change of a cell property", p["key"], cells[-1].replace("×", "", 1), e, unit=p["scale"], basis="ratio" if p["scale"] == "ratio" else "difference")


PARTS = {"more": more, "morelines": morelines, "plots": plots, "variants": variants, "networks": networks, "views": views, "tables": tables, "molecules": molecules, "reactions": reactions, "cell": cell, "measurements": measurements, "lineage": lineage, "others": others}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run")
    ap.add_argument("--model", required=True)
    ap.add_argument("--server", required=True)
    ap.add_argument("--part", required=True, choices=PARTS)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--control", action="store_true", help="give the page altered replies: the reader must notice")
    a = ap.parse_args()
    seed = ref.plan()["seed"]
    with sync_playwright() as p:
        b = p.chromium.launch()
        P = Pages(b, a.server, a.run, f"{seed} {a.run} {a.part}", a.control)
        P.stopped = None
        try:
            PARTS[a.part](P, a.model)
        except Exception as e:                                              # what was read so far is kept, and the stop is on record
            P.stopped = f"{getattr(P, 'address', '')}: {type(e).__name__}: {str(e)[:300]}"
        b.close()
    if not P.values and not P.charts and not P.stopped:                     # never a silent pass
        P.nothing.append("no number and no chart was found on these pages")
    a.out.write_text(json.dumps({"run": a.run, "model": a.model, "part": a.part, "stopped": P.stopped, "values": P.values, "charts": P.charts, "small": P.small, "nothing": P.nothing, "there": P.there}, indent=0, ensure_ascii=False) + "\n")
    wrong = [v for v in P.values if not v["right"]]
    print(a.run, a.part, len(P.values), "values,", len(wrong), "wrong;", len(P.charts), "charts", P.stopped or "", "; ".join(P.nothing))


if __name__ == "__main__":
    main()
