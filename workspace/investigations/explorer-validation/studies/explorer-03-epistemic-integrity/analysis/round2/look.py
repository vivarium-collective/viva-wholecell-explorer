"""Read places on the pages: text, notes shown on pointing, charts and their gaps, a picture.   look.py <copy label> <port> <jobs.json> <out.json>"""
import json, re, sys
from pathlib import Path
from playwright.sync_api import sync_playwright
label, port, jobs, out = sys.argv[1:5]
CH = """() => [...document.querySelectorAll('.chost')].filter(h => h._series && h.querySelector('svg')).map(h => ({title: h._title || '', unit: h._unit || '', axis: [...h.querySelectorAll('.yunit,.axtitle')].map(t => t.textContent),
  paths: [...h.querySelectorAll('path[fill=none]')].map(p => p.getAttribute('d') || ''), series: h._series.map(s => { const v = [...s.v], bad = v.map(x => x == null || Number.isNaN(x)); let runs = 0; for (let i = 1; i < v.length - 1; i++) if (bad[i] && !bad[i-1]) runs++;
    return {name: s.name, n: v.length, blank: bad.filter(Boolean).length, gaps: runs, t0: s.t[0], t1: s.t[s.t.length-1], zero: v.filter(x => x === 0).length, mid: v[Math.round(v.length * 0.495)]} })}))"""
TI = """() => [...document.querySelectorAll('#content [title], #side [title], #main [title], header [title], .linbar [title]')].filter(e => e.getClientRects().length).map(e => [e.innerText.slice(0, 60).replace(/\\n/g, ' '), e.title]).slice(0, 1500)"""
def read(todo):
  res = []
  with sync_playwright() as p:
      b = p.chromium.launch(); cx = b.new_context(viewport={"width": 1440, "height": 1100})
      for j in todo:
          pg = cx.new_page(); errs = []; pg.on("pageerror", lambda e: errs.append(str(e)[:200])); live = set()
          pg.on("request", lambda q: live.add(q) if "/api/" in q.url and "stream" not in q.url else None); pg.on("response", lambda a: live.discard(a.request)); pg.on("requestfailed", live.discard); r_live = live; r = {"id": j["id"], "page": j["page"], "url": f"?{j.get('q','')}#{j.get('h','')}"}
          try:
              for k, v in (j.get("storage") or {}).items(): pg.add_init_script(f"localStorage.setItem({json.dumps(k)}, {json.dumps(v)})")
              pg.goto(f"http://localhost:{port}/?{j.get('q','')}#{j.get('h','')}")
              t, still = "", 0
              for _ in range(j.get("tries", 60)):
                  pg.wait_for_timeout(500); was, t = t, pg.evaluate("document.body.innerText")
                  still = still + 1 if t == was and not live else 0
                  if _ > 5 and still >= 4 and not re.search(r"Loading|Computing|building|Reading ", t, re.I) and (not j.get("h") or pg.evaluate("document.querySelector('#landing').hidden")): break
              pg.wait_for_timeout(700)
              for a in j.get("do", []):
                  try: r.setdefault("did", []).append(pg.evaluate(a))
                  except Exception as e: r.setdefault("did", []).append("failed: " + str(e)[:200])
                  pg.wait_for_timeout(j.get("after", 1500))
              r["pointed"] = []
              for title, frac in j.get("point", []):                # what a chart says on pointing at it, part-way along its time axis
                  h = pg.evaluate("""t => { const h = [...document.querySelectorAll('.chost')].find(h => (h._title || '').startsWith(t) && h.querySelector('.hit, #hit')); if (!h) return null; h.dataset.pt = t; h.scrollIntoView({block: 'center'}); return true }""", title)
                  if not h: r["pointed"].append([title, None]); continue
                  pg.wait_for_timeout(300); loc = pg.locator(f'[data-pt="{title}"]'); bx = loc.locator(".hit, #hit").first.bounding_box()
                  pg.mouse.move(bx["x"] + frac * bx["width"], bx["y"] + bx["height"] / 2); pg.wait_for_timeout(200)
                  r["pointed"].append([title, pg.evaluate("() => [...document.querySelectorAll('.tip, #tip')].filter(e => e.getClientRects().length && getComputedStyle(e).visibility !== 'hidden').map(e => e.innerText.replace(/\\n/g, ' | '))")])
              r["text"] = pg.evaluate("document.body.innerText"); r["titles"] = pg.evaluate(TI); r["charts"] = pg.evaluate(CH)
              for c in r["charts"]: c["pieces"] = [d.count("M") for d in c.pop("paths")]
              pic = Path(out).with_suffix(""); pic.mkdir(exist_ok=True); pg.screenshot(path=str(pic / f"{j['id']}.png"), full_page=bool(j.get("full")))
          except Exception as e: r["error"] = str(e)[:400]
          r["page_errors"] = errs; r["unanswered"] = [q.url[-160:] for q in live]; res.append(r); pg.close()
      b.close()
  return res
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    J = json.load(open(jobs)); n = min(3, len(J))
    with ProcessPoolExecutor(n) as ex: res = [r for part in ex.map(read, [J[i::n] for i in range(n)]) for r in part]
    res.sort(key=lambda r: [j["id"] for j in J].index(r["id"])); json.dump(res, open(out, "w"), indent=0); print(label, len(res), "read;", [r["id"] for r in res if r.get("error")])
