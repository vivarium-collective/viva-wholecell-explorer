"""A reaction and its reverse can nearly cancel: what is left must be the recorded difference, not the rounding of the arithmetic."""
from types import SimpleNamespace

import numpy as np

from viva_wholecell_explorer.run_view import MetabolismFluxes, ReactionRates

N = 400
rng = np.random.default_rng(7)
C2M = rng.uniform(1e-6, 3e-6, N)
FORWARD = rng.uniform(1e-3, 1e-1, N)
REVERSE = FORWARD * (1 - rng.integers(0, 40, N) * 2.0 ** -52)      # apart by a few of the smallest steps a number has
LEFT = (FORWARD - REVERSE) / C2M


def fluxes(ids=("R", "R (reverse)")):
    """A run's fluxes as they are read from its file, for one reaction that turns A into B."""
    mf = object.__new__(MetabolismFluxes)
    mf.run = SimpleNamespace(species_index={"A": 0, "B": 1}, times=np.arange(N, dtype=float), dir=None)
    mf.rxn_ids, mf.flux_t = list(ids), np.stack([FORWARD, REVERSE])[: len(ids)]
    mf.row_time, mf.c2m, mf.ex_ids, mf.targets = np.arange(N, dtype=float), C2M, {}, set()
    mf._row_of_time = {float(t): k for k, t in enumerate(mf.row_time)}
    mf.s_species, mf.s_rxn, mf.s_coeff = np.array([1, 1])[: len(ids)], np.arange(len(ids)), np.array([1.0, -1.0])[: len(ids)]
    return mf


def rates(monkeypatch, mf):
    monkeypatch.setattr("viva_wholecell_explorer.run_view.MetabolismFluxes", lambda run: mf)
    return ReactionRates(mf.run)


def test_the_rate_at_every_step_is_the_recorded_difference(monkeypatch):
    got = rates(monkeypatch, fluxes()).series("R")
    assert np.allclose(got["rate"], LEFT, rtol=1e-12, atol=0) and got["reversible"]
    assert np.count_nonzero(LEFT) > N / 2                       # the differences are there to be lost


def test_the_mean_net_rate_is_the_mean_of_those(monkeypatch):
    got = rates(monkeypatch, fluxes()).of("R")
    assert np.isclose(got["net"], LEFT.mean(), rtol=1e-12, atol=0)
    assert np.isclose(got["forward"], (FORWARD / C2M).mean()) and np.isclose(got["reverse"], (REVERSE / C2M).mean())


def test_a_metabolites_change_by_the_reaction_is_the_same_difference():
    assert np.allclose(fluxes().per_tick("B")["reactions"]["R"], LEFT, rtol=1e-12, atol=0)


def test_a_reaction_with_one_direction_keeps_its_rate(monkeypatch):
    for name in ("R", "R (reverse)"):                           # the second is listed only as the reverse, and shown as it runs
        r = rates(monkeypatch, fluxes((name,)))
        assert np.allclose(r.series("R")["rate"], FORWARD / C2M) and not r.series("R")["reversible"]
        assert np.isclose(r.of("R")["net"], (FORWARD / C2M).mean()) and r.of("R")["reverse"] is None
