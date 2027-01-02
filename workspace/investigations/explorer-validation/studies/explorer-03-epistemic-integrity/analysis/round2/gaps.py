"""Two readings look.py cannot make: a list filtered in its own search box, and a chart pointed at in the middle of its gap.
    gaps.py <port> <out.json> <jobs.json>      a job: {id, page, q, h, chart: title} or {id, page, q, h, filter: text}"""
import json, sys
from playwright.sync_api import sync_playwright
port, out, jobs = sys.argv[1:4]; res = []
with sync_playwright() as p:
    b = p.chromium.launch()
    for j in json.load(open(jobs)):
        pg = b.new_page(viewport={"width": 1440, "height": 1100}); r = dict(id=j["id"], page=j["page"], url=f"?{j['q']}#{j['h']}", titles=[], charts=[], page_errors=[], unanswered=[]); pg.goto(f"http://localhost:{port}/{r['url']}")
        if "filter" in j:
            pg.wait_for_selector("#b-q", timeout=90000); pg.wait_for_function("() => /matches/.test(document.body.innerText)", timeout=90000); pg.fill("#b-q", j["filter"])
            pg.wait_for_function("() => /\\b\\d{1,2} match/.test(document.body.innerText)", timeout=30000)
        else:
            pg.wait_for_function("t => [...document.querySelectorAll('.chost')].some(h => (h._title || '').startsWith(t) && h._series && h.querySelector('.hit, #hit'))", arg=j["chart"], timeout=120000); pg.wait_for_timeout(1500)
            at = pg.evaluate("""t => { const h = [...document.querySelectorAll('.chost')].find(h => (h._title || '').startsWith(t) && h._series); h.id = h.id || 'gap-here'; h.scrollIntoView({block: 'center'});
              const s = h._series.find(s => [...s.v].some(x => x == null || Number.isNaN(x))), T = h._series.flatMap(s => [s.t[0], s.t[s.t.length-1]]), i = [...s.v].map((x, i) => x == null || Number.isNaN(x) ? i : -1).filter(i => i > 0);
              return {id: h.id, f: (s.t[i[i.length >> 1]] - Math.min(...T)) / (Math.max(...T) - Math.min(...T)), blank: i.length, from_min: s.t[i[0]] / 60, to_min: s.t[i[i.length-1]] / 60} }""", j["chart"])
            pg.wait_for_timeout(300); bx = pg.locator(f"[id='{at['id']}']").locator(".hit, #hit").first.bounding_box(); r["pointed"] = [[j["chart"], at]]
            for dx in range(-j.get("around", 0), j.get("around", 0) + 1):                # a gap in a chart of many generations is a few pixels wide: go across it
                pg.mouse.move(bx["x"] + at["f"] * bx["width"] + dx, bx["y"] + bx["height"] / 2); pg.wait_for_timeout(120)
                r["pointed"].append([dx, pg.evaluate("() => [...document.querySelectorAll('.tip, #tip')].filter(e => e.getClientRects().length && getComputedStyle(e).visibility !== 'hidden').map(e => e.innerText.replace(/\\n/g, ' | '))")])
        pg.wait_for_timeout(800); r["text"] = pg.evaluate("document.body.innerText"); pg.screenshot(path=out.replace(".json", f"_{j['id']}.png")); res.append(r); pg.close()
        t = r["text"]; i = t.find("match"); print(j["id"], r.get("pointed") or repr(t[i - 6:i + 420]), flush=True)
    b.close()
json.dump(res, open(out, "w"), indent=0)
