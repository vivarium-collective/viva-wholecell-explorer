"""The unit of each listener column, as vEcoli's ports schemas state it: the text in a field's
``_properties.metadata`` (``split_divider_schema("fg")``). Read from the classes: no cell is built."""
from __future__ import annotations

from viva_wholecell_explorer_builders import _units


def _x(unit, why):
    return {"stated": None, "unit": unit, "why": why + "; vEcoli states no unit"}


_LIKE = "the same listener as v2ecoli's, which declares it"
_G, _R, _E = "listeners__growth_limits__", "listeners__ribosome_data__", "listeners__enzyme_kinetics__"
#: what vEcoli's listeners hold but its schemas do not say
EXCEPTIONS = {
    "listeners__mass__volume": _x("fL", "mass_listener.py: the mass over the cell's density"),
    "listeners__replication_data__critical_initiation_mass": _x("fg", _LIKE),
    **{_G + k: _x("µM", _LIKE) for k in ("aa_conc", "synthetase_conc", "uncharged_trna_conc", "charged_trna_conc",
                                         "ribosome_conc", "ppgpp_conc", "rela_conc", "spot_conc")},
    _G + "aa_supply_aa_conc": _x("mM", _LIKE),
    **{_G + k: _x("µM/s", "ppgpp_metabolite_changes") for k in ("rela_syn", "spot_syn", "spot_deg", "spot_deg_inhibited")},
    _R + "effective_elongation_rate": _x("aa/s", _LIKE),
    _R + "process_elongation_rate": _x("aa/s", _LIKE),
    _E + "counts_to_molar": _x("mM", _LIKE),
    _E + "target_aa_conc": _x("count", "metabolism.py keeps these targets as counts"),
    "listeners__fba_results__coefficient": _x("g·s/L", _LIKE),
    "listeners__fba_results__reaction_fluxes": _x("mmol/L/s", "metabolism.py: a concentration change divided by the time step"),
}


def stated_in(schema, path=()):
    """(column, unit or None) of every field of a ports schema's ``listeners``."""
    if not isinstance(schema, dict):
        return
    if path and any(str(k).startswith("_") for k in schema):
        meta = (schema.get("_properties") or {}).get("metadata") if isinstance(schema.get("_properties"), dict) else None
        yield _units.column(path), (meta if isinstance(meta, str) and _units._UNIT.fullmatch(meta) else None)
        return
    for k, v in schema.items():
        if not str(k).startswith("_"):
            yield from stated_in(v, path + (k,))


def _instances(cls):
    inst = object.__new__(cls)
    try:
        inst.__init__()                          # most need nothing but their defaults
    except Exception:                            # noqa: BLE001 -- as far as it got: the mass listener names its
        pass                                     # parts before it asks for the model build
    yield inst
    yield from _units.bare(cls)


def build(cache_dir=None, repo_root=None, ref=None, **_opts) -> dict:
    stated, unread = [], {}
    for cls in _units.classes("ecoli", ("processes",), skip=(".antibiotics", ".environment", ".spatiality", ".test", ".parca")):
        if not callable(getattr(cls, "ports_schema", None)):
            continue
        why = None
        for inst in _instances(cls):
            try:
                out = inst.ports_schema()
            except Exception as e:               # noqa: BLE001
                why = f"{type(e).__name__}: {e}"[:200]
                continue
            where = _units.origin(cls, repo_root)
            stated += [(c, u, where) for c, u in stated_in(out.get("listeners") if isinstance(out, dict) else None)]
            why = None
            break
        if why:
            unread[cls.__name__] = why
    return _units.view(stated, unread, EXCEPTIONS)
