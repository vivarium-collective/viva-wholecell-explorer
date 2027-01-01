"""The unit of each listener column, read from the types v2ecoli's processes and steps declare for what they write
(``float[mM]``, ``quantity[float,fg]``). Read from the classes: no cell is built, so no model build is needed."""
from __future__ import annotations

from viva_wholecell_explorer_builders import _units

_ISSUE = "https://github.com/vivarium-collective/v2ecoli/issues/1109"
_RATE = {"stated": None, "unit": "µM/s", "why": f"kinetics.py, ppgpp_metabolite_changes: no unit declared yet ({_ISSUE})"}
_FREE = {"stated": None, "unit": "nM", "why": f"dnaa_box_binding.py: no unit declared yet ({_ISSUE})"}

#: until v2ecoli declares them (its issue #1109): column -> what it states now, and the unit its code writes
EXCEPTIONS = {
    # labelled mM, but set to the amino acids' counts (metabolism.py, update_amino_acid_targets)
    "listeners__enzyme_kinetics__target_aa_conc": {
        "stated": "mM", "unit": "count", "why": f"metabolism.py keeps these targets as counts; it declares mM ({_ISSUE})"},
    "listeners__growth_limits__rela_syn": _RATE,
    "listeners__growth_limits__spot_syn": _RATE,
    "listeners__growth_limits__spot_deg": _RATE,
    "listeners__growth_limits__spot_deg_inhibited": _RATE,
    "listeners__dnaA_binding__free_DnaA_ATP_nM": _FREE,
    "listeners__dnaA_binding__free_DnaA_ADP_nM": _FREE,
    "listeners__fba_results__reaction_fluxes": {
        "stated": None, "unit": "mmol/L/s",
        "why": f"metabolism.py: a concentration change divided by the time step; no unit declared yet ({_ISSUE})"},
}


def declared(listeners: dict):
    """(column, unit or None) of every field under a declared ``listeners`` output."""
    def walk(node, path):
        for k, v in node.items():
            if str(k).startswith("_"):
                continue
            if isinstance(v, dict) and not any(str(x).startswith("_") for x in v):
                yield from walk(v, path + (k,))
            else:
                yield _units.column(path + (k,)), _units.type_unit(v.get("_type") if isinstance(v, dict) else v)
    yield from walk(listeners, ())


def build(cache_dir=None, repo_root=None, ref=None, **_opts) -> dict:
    stated, unread = [], {}
    for cls in _units.classes("v2ecoli", ("processes", "steps"), skip=(".parca", ".tests")):
        if not callable(getattr(cls, "outputs", None)):
            continue
        why = None
        for inst in _units.bare(cls):
            try:
                out = inst.outputs()
            except Exception as e:               # noqa: BLE001 -- its declaration needs the set-up
                why = f"{type(e).__name__}: {e}"[:200]
                continue
            lst = out.get("listeners") if isinstance(out, dict) else None
            where = _units.origin(cls, repo_root)
            stated += [(c, u, where) for c, u in declared(lst)] if isinstance(lst, dict) else []
            why = None
            break
        if why:
            unread[cls.__name__] = why
    return _units.view(stated, unread, EXCEPTIONS)
