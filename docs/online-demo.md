# The online demo

A copy of the Explorer that runs with no server, for anyone to click around in: one recorded
cell and a chosen set of pages, saved as files a static host (GitHub Pages) can serve. Search
still covers every molecule in the model; a page that was not saved says so and links to the
install instructions.

## How it works

The Explorer's page asks its server for everything it shows (`/api/...`).
`viva_wholecell_explorer.static_site` opens the chosen pages in a headless browser against a
live Explorer and saves every answer the page asked for. In the saved copy the page
(`index.html`, the `STATIC` block at the top of its script) answers each request from its file
instead. Search runs in the browser over the model's name list (`search.json`). Recording,
chat and anything else that changes something are refused and their buttons hidden.

The crawl records the page in demo mode itself, so the requests it saves are exactly the ones
the demo makes. It sends nothing but GETs: every other request is blocked while it runs.

## The pages

A TOML file names the run and the pages, by group. `demo/v2ecoli-glucose.toml` is v2ecoli's:

```toml
run = "model_s0"                          # a run the Explorer you save from has
about = "One v2ecoli cell (seed 0) ..."   # the line in the demo's bar
install_url = "https://github.com/vivarium-collective/viva-wholecell-explorer#quick-start"
start_page_links = true                   # also save every card on the start page
click = ["#side a[data-sub]"]             # also click these on every page (each match once)
follow_links = 1                          # also save the pages these link to, one link away ...
follow_cap = 40                           # ... at most this many from each page
wait_s = 2.0                              # a page is done once no request has been made for this long
timeout_s = 120                           # give up on a page after this long

[[group]]
name = "Glucose and sugar regulation"
pages = [
  { label = "HPr", hash = "#id=PTSH-MONOMER" },
]
```

A page is the part of its address after `#`, as the Explorer shows it. A link works if the page
it opens was saved: one on the list, or, with `follow_links`, one a listed page links to (up to
`follow_cap` from each page). The rest open "Not in the online demo".
In search and in every browse table the saved pages come first (shaded in the tables).

## Build it

1. Start the Explorer with the demo's run (its own `--index-dir`, so the name list is found):

   ```bash
   python -m viva_wholecell_explorer --model-repo <v2ecoli checkout> --cache <its out/cache> \
       --run <the recorded run's folder> --index-dir <dir> --port 8396
   ```

2. Save the demo (needs Playwright and Chrome: `pip install playwright`, or
   `playwright install chromium`):

   ```bash
   python -m viva_wholecell_explorer.static_site --url http://127.0.0.1:8396 \
       --pages demo/v2ecoli-glucose.toml --index-dir <dir> --out site
   ```

   It prints each page and how many answers it has saved so far, then the size of the folder.
   A large demo takes hours: v2ecoli's, 880 pages with the links one away, took about 2 hours.

   **If it stops** (the browser dies, the machine sleeps, you press Ctrl-C), run the same command
   again: it carries on from the page it was on, with what it had saved, which it keeps in
   `<out>.partial/` until the site is written. It refuses progress saved with other settings or
   from another Explorer; `--fresh` starts over. If no page finishes for 10 minutes (at least
   three times `timeout_s`), it stops by itself with exit status 75, so a script can rerun it:

   ```bash
   until python -u -m viva_wholecell_explorer.static_site ...; [ $? -ne 75 ]; do :; done
   ```

3. Look at it before publishing: `python -m http.server -d site 8397` and open
   http://127.0.0.1:8397/. In the browser console, `window.EXPLORER_MISSING` lists every
   request the page made that was not saved.

## Publish it

The folder is the whole site: push its contents to the repository's `gh-pages` branch and
turn on GitHub Pages for that branch (Settings → Pages). It is published as it is: the run's
data, the model's names, parameters and process descriptions become public with it.
