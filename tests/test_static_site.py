"""The online demo (static_site.py): how requests are filed, what the page is told, what is written.

Needs no model, no server and no browser: the crawl itself is checked by building a demo
(docs/online-demo.md), these check the parts both sides of the demo must agree on.
"""
import json
from pathlib import Path

import pytest

from viva_wholecell_explorer import static_site
from viva_wholecell_explorer.static_site import request_key

PAGE = (static_site.STATIC / "index.html").read_text(encoding="utf-8")


# --------------------------------------------------------------------------- #
# request keys: the page files a request under the same key the crawl saved it with
# --------------------------------------------------------------------------- #

def test_key_ignores_host_base_path_and_query_order():
    a = request_key("http://127.0.0.1:1/api/entity?run=r1&id=X")
    b = request_key("https://example.org/some/base/api/entity?id=X&run=r1")
    assert a == b
    path, query = json.loads(a)
    assert path == "entity"
    assert query == sorted(query)


def test_key_decodes_the_query_as_the_browser_does():
    # URLSearchParams reads "+" and "%20" as a space, and percent-escapes as their characters
    assert request_key("/api/search?q=a+b") == request_key("/api/search?q=a%20b")
    assert json.loads(request_key("/api/entity?id=PTSH%2DMONOMER%5Bc%5D"))[1] == [["id", "PTSH-MONOMER[c]"]]


def test_key_keeps_repeated_and_empty_parameters():
    path, query = json.loads(request_key("/api/catalog?f=&f=x&q="))
    assert query == [["f", ""], ["f", "x"], ["q", ""]]


def test_only_api_requests_have_keys():
    assert request_key("http://127.0.0.1:1/index.html") is None
    assert request_key("http://127.0.0.1:1/search.json") is None


def test_page_files_requests_the_same_way():
    """index.html's requestKey must build JSON of [path after /api/, sorted [name, value] pairs]."""
    assert "const requestKey" in PAGE and 'p.lastIndexOf("/api/")' in PAGE
    assert "JSON.stringify([p.slice(i + 5), sortQuery([...url.searchParams])])" in PAGE


# --------------------------------------------------------------------------- #
# the demo's settings and what the page is told
# --------------------------------------------------------------------------- #

def _write_cfg(tmp_path, text):
    f = tmp_path / "demo.toml"
    f.write_text(text, encoding="utf-8")
    return f


def test_config_keeps_page_order_and_groups(tmp_path):
    groups = {"First": ["#a", "#b"], "Second": ["#c"]}
    body = 'run = "r"\n' + "".join(
        f'[[group]]\nname = "{g}"\npages = [' + ", ".join(f'{{ label = "{h}", hash = "{h}" }}' for h in hs) + "]\n"
        for g, hs in groups.items())
    cfg = static_site.load_config(_write_cfg(tmp_path, body))
    assert [p["hash"] for p in cfg["pages"]] == [h for hs in groups.values() for h in hs]
    assert [p["group"] for p in cfg["pages"]] == [g for g, hs in groups.items() for _ in hs]


def test_config_needs_a_run(tmp_path):
    with pytest.raises(SystemExit):
        static_site.load_config(_write_cfg(tmp_path, '[[group]]\nname = "x"\npages = []\n'))


def test_the_shipped_demo_config_loads():
    cfg = static_site.load_config(Path(__file__).parents[1] / "demo" / "v2ecoli-glucose.toml")
    assert cfg["run"] and cfg["pages"]
    assert all(p["hash"].startswith("#") for p in cfg["pages"])


def test_config_is_set_before_the_page_scripts_and_cannot_close_its_tag():
    conf = {"run": "r", "about": "</script><script>alert(1)</script>", "pages": [], "recording": False}
    html = static_site.with_config(PAGE, conf)
    # set in <head>, so the page's own script (in <body>) reads it when it starts
    assert html.index("window.EXPLORER_STATIC") < html.index("</head>") < html.index("const STATIC = window.EXPLORER_STATIC")
    assert "</script><script>alert" not in html
    tag = html[html.index("window.EXPLORER_STATIC"):html.index("</head>")]
    assert json.loads(tag[tag.index("=") + 1:tag.rindex(";</script>")].replace("<\\/", "</")) == conf


def test_page_reads_the_files_the_site_writes(tmp_path):
    cfg = {"run": "r", "about": "", "install_url": "", "pages": []}
    body = b'{"ok": true}'
    key = request_key("/api/meta?run=r")
    info = static_site.write_site(tmp_path / "site", cfg, {key: (200, body)}, {"entries": [], "processes": []})
    site = tmp_path / "site"
    index = json.loads((site / "api" / "index.json").read_text(encoding="utf-8"))
    assert (site / "api" / index[key]["f"]).read_bytes() == body and index[key]["s"] == 200
    assert info["answers"] == len(index) and info["errors"] == 0
    for name in ("api/index.json", "search.json"):            # the names the page asks for
        assert (site / name).exists() and f'"{name}"' in PAGE
    assert (site / ".nojekyll").exists()
    assert "window.EXPLORER_STATIC" in (site / "index.html").read_text(encoding="utf-8")


def test_saved_errors_are_counted(tmp_path):
    cfg = {"run": "r", "about": "", "install_url": "", "pages": []}
    saved = {request_key("/api/entity?id=A"): (200, b"{}"), request_key("/api/entity?id=B"): (404, b"{}")}
    info = static_site.write_site(tmp_path / "site", cfg, saved, {"entries": [], "processes": []})
    assert info["errors"] == sum(1 for s, _ in saved.values() if s >= 400)


# --------------------------------------------------------------------------- #
# browse tables: the demo's own pages first
# --------------------------------------------------------------------------- #

def test_saved_pages_lead_each_browse_table(monkeypatch):
    """A saved page on the table's first page moves up; one further down is asked for by id; others keep order."""
    on_page, further, unsaved = "ON-PAGE", "FURTHER", "NOT-SAVED"
    rows = [{"id": f"row{i}"} for i in range(3)] + [{"id": on_page}] + [{"id": unsaved}]
    cfg = {"pages": [{"hash": f"#id={further}"}, {"hash": f"#id={on_page}"}, {"hash": "#map"}]}
    asked = []

    def fake_get(url):
        asked.append(url)
        return {"rows": [{"id": further + "-LOOKALIKE"}, {"id": further}]}    # a filter may match more than the id
    monkeypatch.setattr(static_site, "_get_json", fake_get)
    table = request_key("/api/catalog?kind=k&page=0&q=&run=r")
    filtered = request_key("/api/catalog?kind=k&page=0&q=x&run=r")         # a visitor's filter: left as saved
    saved = {table: (200, json.dumps({"rows": rows}).encode()), filtered: (200, json.dumps({"rows": rows}).encode())}
    moved = static_site.saved_first("http://x", cfg, saved, log=lambda *_: None)
    got = json.loads(saved[table][1])["rows"]
    assert [r["id"] for r in got] == [further, on_page] + [r["id"] for r in rows if r["id"] != on_page]
    assert [bool(r.get("demo_saved")) for r in got] == [True, True] + [False] * (len(rows) - 1)
    assert moved == 2 and len(asked) == 1 and f"q={further}" in asked[0]
    assert json.loads(saved[filtered][1])["rows"] == rows


def test_a_link_and_its_variants_name_one_page():
    """A followed link is saved once: encoded or not, with or without a compartment, it is the same page."""
    pid = "process:agents/0/x"
    from urllib.parse import quote
    variants = [f"#id={pid}", f"#id={quote(pid, safe='')}", f"#id={quote(pid, safe='')}&c=c"]
    assert {static_site.page_id(v) for v in variants} == {pid}
    assert static_site.page_id("#map") is None and static_site.page_id("#id=") is None


# --- carrying on after a crawl stops ---------------------------------------------------------------

DEMO = {"run": "r", "pages": [{"label": "a", "hash": "#id=A"}], "follow": 1}


def _progress(ck, n_pages, done):
    visits = [{"label": f"p{n}", "hash": f"#id=P{n}", "hop": 0} for n in range(n_pages)]
    ck.progress(visits, done, {v["hash"][4:] for v in visits})
    return visits


def test_a_checkpoint_gives_back_what_the_crawl_kept(tmp_path):
    ck = static_site.Checkpoint(tmp_path / "out.partial", "http://x/", DEMO)
    answers = {'["entity",[["id","A"]]]': (200, b'{"a":1}'), '["entity",[["id","B"]]]': (404, b"no")}
    for k, (status, body) in answers.items():
        ck.answer(k, status, body)
    visits = _progress(ck, 3, 2)
    back = static_site.Checkpoint(tmp_path / "out.partial", "http://x", DEMO).load()
    assert back["saved"] == answers
    assert back["visits"] == visits and back["done"] == 2
    assert back["seen"] == {v["hash"][4:] for v in visits}


def test_a_later_answer_to_the_same_request_wins(tmp_path):
    ck = static_site.Checkpoint(tmp_path / "p", "http://x", DEMO)
    k = '["entity",[["id","A"]]]'
    ck.answer(k, 200, b"old")
    ck.answer(k, 200, b"new")
    _progress(ck, 1, 1)
    again = static_site.Checkpoint(tmp_path / "p", "http://x", DEMO)
    assert again.load()["saved"][k] == (200, b"new")
    again.answer('["meta",[]]', 200, b"m")            # numbering carries on: nothing written earlier is overwritten
    assert static_site.Checkpoint(tmp_path / "p", "http://x", DEMO).load()["saved"][k] == (200, b"new")


def test_a_line_cut_short_is_skipped(tmp_path):
    ck = static_site.Checkpoint(tmp_path / "p", "http://x", DEMO)
    ck.answer('["meta",[]]', 200, b"m")
    _progress(ck, 1, 1)
    with open(tmp_path / "p" / "answers.jsonl", "a", encoding="utf-8") as fh:
        fh.write('["entity",[["id"')
    assert list(static_site.Checkpoint(tmp_path / "p", "http://x", DEMO).load()["saved"]) == ['["meta",[]]']


def test_a_checkpoint_of_other_settings_is_refused(tmp_path):
    ck = static_site.Checkpoint(tmp_path / "p", "http://x", DEMO)
    _progress(ck, 1, 1)
    with pytest.raises(SystemExit, match="--fresh"):
        static_site.Checkpoint(tmp_path / "p", "http://x", dict(DEMO, follow=0)).load()
    with pytest.raises(SystemExit, match="--fresh"):
        static_site.Checkpoint(tmp_path / "p", "http://other", DEMO).load()


def test_answers_from_before_the_first_page_finished_are_dropped(tmp_path):
    ck = static_site.Checkpoint(tmp_path / "p", "http://x", DEMO)
    ck.answer('["meta",[]]', 200, b"m")               # no page finished: no progress written
    assert static_site.Checkpoint(tmp_path / "p", "http://x", DEMO).load() is None
    assert not (tmp_path / "p").exists()
