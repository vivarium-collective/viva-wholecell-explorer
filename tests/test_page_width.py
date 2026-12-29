"""What is on a page fills the room it has, on any screen. A fixed max-width is what stops it, one place at a
time, and is noticed only on a larger screen; so each one the page has is listed here with why. One that is
not listed fails: let it fill its card (a drawing: ``grown()``), or list it.

test_browser_walk.py::test_every_page_fills_a_window_of_any_width checks the same on the drawn pages."""
import re
from pathlib import Path

PAGE = Path(__file__).parents[1] / "src" / "viva_wholecell_explorer" / "static" / "index.html"

#: selector: why it stays narrow
DELIBERATE = {
    # the home page: a centred column
    ".hero": "home page", ".hero p": "home page", ".hero-search": "home page", ".stats": "home page", ".mapcta": "home page", ".demopages": "the demo's home page",
    # a box to type or choose in, a button, a name in a bar: as wide as what it holds
    ".search": "search box", ".gnfind": "search box", ".modelpill": "top bar", ".mchip": "top bar", ".mchip .mbuild": "top bar", ".mchip .mbranch": "top bar",
    ".runpick select": "menu", ".runpick.cmp select": "menu", "#modelpill.cmp-on .runpick select": "menu", "#modelpill.cmp-on .runpick.cmp select": "menu",
    "#modelpill .runpick select": "menu", "#modelpill .runpick.cmp select": "menu", ".dm-btn": "menu", "#modelpill.cmp-on .dm-btn": "menu",
    ".runpick.cmp .dm-btn": "menu", "#modelpill .dm-btn": "menu", ".linbar .lbrun .dm-btn": "menu", "body.askopen .linbar .lbrun .dm-btn": "menu",
    ".cb-gens": "menu", ".cmpseg button": "button", ".askai": "button", ".plchipname": "name in a button", ".mnsecname": "name in a bar",
    # opened over the page
    ".ovmenu": "menu", ".dm-panel": "menu", ".gtip": "hover text", ".pltip": "hover text", ".pltip.gnpin": "hover text", ".plkeypop.ginfopop": "pop-up",
    # a column of a table that has others beside it
    ".btab td.bname": "table column, wider on a wide screen", ".btab .bsub": "table column, wider on a wide screen", ".btab td.bclip": "table column, whole text on hover",
    # two short columns: wider, a value is far from what it is the value of
    ".gkv": "names and values", ".pflow": "two small boxes and an arrow",
    # a drawing that fills its card until its words would be too large
    ".pltrk svg": "drawing", ".plcwrap": "drawing, fitted to the window's height",
}
#: the same written on an element (style="..."): the start of what it is set to
DELIBERATE_INLINE = {
    "${grown(W)}": "drawing", "${W}px": "a plot's caption, as wide as its plot", "100%": "no wider than its place", "none": "no limit",
    "160px": "menu", "320px": "search box", "16em": "table column", "52ch": "table column, whole text on hover",
    "380px": "names and values", "420px": "one small box", "520px": "names and values", "640px": "names and values",
}


def _limits(page: str) -> "tuple[dict, set]":
    css = re.sub(r"/\*.*?\*/", "", "\n".join(re.findall(r"<style[^>]*>(.*?)</style>", page, re.S)), flags=re.S)
    css = re.sub(r"@(media|container)[^{]*\{", "", css)
    rules: dict = {}
    for selectors, body in re.findall(r"([^{}]+)\{([^{}]*)\}", css):
        m = re.search(r"max-width:\s*([^;]+)", body)
        if m and re.search(r"\d(px|ch|r?em)", m[1]):
            for sel in selectors.split(","):
                rules.setdefault(" ".join(sel.split()), m[1].strip())
    return rules, {x.strip() for x in re.findall(r'style="[^"]*?max-width: ?([^;"]+)', page)}


def test_nothing_new_on_the_page_has_a_fixed_width():
    rules, inline = _limits(PAGE.read_text(encoding="utf-8"))
    assert rules and inline
    new = {k: v for k, v in rules.items() if k not in DELIBERATE}
    assert not new, f"these stop short of the room they have on a large screen; let them fill it, or list why not: {new}"
    assert not inline - set(DELIBERATE_INLINE), inline - set(DELIBERATE_INLINE)


def test_the_list_holds_only_what_the_page_has():
    rules, inline = _limits(PAGE.read_text(encoding="utf-8"))
    assert not set(DELIBERATE) - set(rules) and not set(DELIBERATE_INLINE) - inline


def test_a_fixed_width_is_found_wherever_it_is_written():
    page = '<style>.a, .b { color: red; max-width: 90ch } @media (max-width: 9px) { .c { max-width: 20px; } } .d { max-width: 100%; }</style><p style="margin:0;max-width:110ch">'
    assert _limits(page) == ({".a": "90ch", ".b": "90ch", ".c": "20px"}, {"110ch"})
