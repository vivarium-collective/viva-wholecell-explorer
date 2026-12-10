"""What an E. coli model (v2ecoli, vEcoli) is, for the Explorer's page: the organism, its logo and card icon, the
database its ids link to, and a few things to try first.

The page names the model and draws its front page from this; it says nothing about E. coli itself.
"""
from __future__ import annotations

# a rod-shaped cell (E. coli is a rod), with a small network inside
LOGO = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" width="24" height="24" fill="none">'
        '<rect x="1.6" y="6" width="20.8" height="12" rx="6" stroke="#fff" stroke-width="1.5"/>'
        '<path d="M7 14.2 12 9.6l5 4.6" stroke="#fff" stroke-width="1.2" stroke-linecap="round" '
        'stroke-linejoin="round" opacity=".85"/><circle cx="7" cy="14.2" r="1.7" fill="#fff"/>'
        '<circle cx="12" cy="9.6" r="1.7" fill="#fff"/><circle cx="17" cy="14.2" r="1.7" fill="#fff"/></svg>')

# the "whole cell" card's icon (24x24 strokes): the rod with its chromosome and a flagellum
CELL_ICON = ('<rect x="1.5" y="7" width="16" height="10.5" rx="5.25"/><path d="M5.5 12.25c1-2 2-2 3 0s2 2 3 0 '
             '1.5-1.2 2-.3"/><path d="M17.5 12.25c1.2-1.6 2.1-1.6 2.9 0s1.4 1.4 2.1.4"/>')

# [label, what it opens]: an entity id, "reaction:<id>" or "process:<path>". The page shows only those
# this model build has.
EXAMPLES = [["glucose", "GLC"], ["DnaA", "PD03831"], ["ATP synthase", "reaction:ATPSYN-RXN"],
            ["30S ribosome", "CPLX0-3953"], ["ppGpp", "GUANOSINE-5DP-3DP"],
            ["metabolism", "process:agents/0/ecoli-metabolism"]]


def build(cache_dir=None, repo_root=None, ref=None, **_opts) -> dict:
    return {
        "organism": {"name": "Escherichia coli", "short": "E. coli"},
        "logo_svg": LOGO,
        "cell_icon": CELL_ICON,
        "database": {"name": "EcoCyc", "url": "https://ecocyc.org", "missing": "No EcoCyc object."},
        "examples": EXAMPLES,
    }
