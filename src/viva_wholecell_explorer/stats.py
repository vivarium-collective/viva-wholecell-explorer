"""Which molecules differ between variants, and how sure that is.

A *sample* is one independent replicate (a seed's lineage, or one run); a *variant* (``groups`` here) is the samples
set up the same way; a *contrast* is one question asked of the variants ("knockout vs wild type"). Each sample brings one
value per molecule (made elsewhere: a cycle mean, a value at birth, per cell or per µm³).

The test is limma's, written here from its papers rather than taken from a package (the Python port, InMoose,
is GPL; the Explorer is Apache-2.0; tests/test_stats.py checks the two agree):

1. y = log2(value + pseudo), so a 0 stays finite;
2. per molecule, a linear model with one mean per variant; a contrast is a weighted sum of variant means;
3. each molecule's residual variance is shrunk toward a prior fitted to all molecules -- a scaled inverse
   chi-square whose scale may follow the molecule's mean abundance (``trend``) -- so 3-5 seeds give a usable
   test (Smyth 2004, doi:10.2202/1544-6115.1027);
4. a moderated t per molecule and contrast; with ``min_lfc`` > 0, the null is |log2 fold change| <= min_lfc
   (McCarthy & Smyth 2009, TREAT) instead of a cut-off applied after the test;
5. Benjamini-Hochberg q over every molecule and contrast tested together (doi:10.1111/j.2517-6161.1995.tb02031.x).

Molecules too rare to test, and contrasts naming a variant with no samples for a molecule, are not tested and say
so. Molecules on in one side of a contrast and absent (all 0) in the other are marked (``Result.on_off``): tested
like the others with ``test_on_off``, else set aside. One whose present side is a single sample is not tested either
way: 0s on one side and one value on the other leave no spread to test against, and it would always be called. With one sample in every
group there is no variance to estimate: fold changes only.

numpy, and ``scipy.special`` / ``scipy.stats`` for the digamma and t functions.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

TESTED, TOO_RARE, ON_OFF, MISSING, NO_VARIANCE = "tested", "too rare", "on/off", "missing", "not tested"


# -- contrasts ---------------------------------------------------------------------------------------------------

def against_reference(groups, reference) -> dict:
    """Each variant against ``reference``: {"A vs ref": {"A": 1, "ref": -1}, ...}."""
    return {f"{g} vs {reference}": {g: 1.0, reference: -1.0} for g in groups if g != reference}


def all_pairs(groups) -> dict:
    """Every variant against every later one."""
    gs = list(groups)
    return {f"{b} vs {a}": {b: 1.0, a: -1.0} for i, a in enumerate(gs) for b in gs[i + 1:]}


def steps(order) -> dict:
    """Each variant against the one before it, for ordered variants (doses, time points)."""
    o = list(order)
    return {f"{b} vs {a}": {b: 1.0, a: -1.0} for a, b in zip(o, o[1:])}


def trend(order) -> dict:
    """A linear trend over ordered variants: the least-squares slope of the variant means against their position,
    so its fold change is per step (weights (i - mean i) / sum (i - mean i)^2)."""
    o = list(order)
    pos = np.arange(len(o), dtype=float) - (len(o) - 1) / 2
    w = pos / float((pos ** 2).sum())
    return {f"trend per step, {o[0]} to {o[-1]}": {g: float(x) for g, x in zip(o, w)}}


# -- the prior on the variances ----------------------------------------------------------------------------------

def _trigamma_inverse(x):
    """y with trigamma(y) = x, by Newton's method from y = 0.5 + 1/x (Smyth 2004, appendix)."""
    from scipy.special import polygamma
    x = np.asarray(x, dtype=float)
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1.0 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.all(-dif / y < 1e-8):
            break
    return np.where(x > 1e7, 1.0 / np.sqrt(x), np.where(x < 1e-6, 1.0 / x, y))


def _natural_spline(x, k):
    """A basis of the natural cubic splines with ``k`` knots (the two ends of ``x`` and k - 2 at its
    quantiles), constant included: dimension k (Hastie, Tibshirani & Friedman, eq. 5.4-5.5)."""
    knots = np.quantile(x, np.linspace(0.0, 1.0, k))
    last = knots[-1]

    def d(j):
        return (np.clip(x - knots[j], 0, None) ** 3 - np.clip(x - last, 0, None) ** 3) / (last - knots[j])
    cols = [np.ones_like(x), x] + [d(j) - d(k - 2) for j in range(k - 2)]
    return np.column_stack(cols)


def prior(s2, df, covariate=None) -> tuple:
    """(scale s0², or one per molecule with a covariate; prior degrees of freedom d0, inf when the variances
    vary no more than sampling alone explains), fitted by moments of log s² (Smyth 2004, section 6.2)."""
    from scipy.special import digamma, polygamma
    s2 = np.asarray(s2, dtype=float)
    df = np.asarray(df, dtype=float)
    med = float(np.median(s2))
    s2 = np.maximum(s2, 1e-5 * (med if med > 0 else 1.0))      # an exact 0 (a deterministic model) stays finite
    e = np.log(s2) - digamma(df / 2) + np.log(df / 2)
    n = len(e)
    if covariate is None:
        mean, rank = np.full(n, e.mean()), 1
    else:
        c = np.asarray(covariate, dtype=float)
        k = min(1 + (n >= 3) + (n >= 6) + (n >= 30), len(np.unique(c)))
        if k < 2:
            mean, rank = np.full(n, e.mean()), 1
        else:
            basis = _natural_spline(c, k)
            coef, *_ = np.linalg.lstsq(basis, e, rcond=None)
            mean, rank = basis @ coef, np.linalg.matrix_rank(basis)
    var = float(((e - mean) ** 2).sum() / (n - rank)) - float(np.mean(polygamma(1, df / 2)))
    if var > 0:
        d0 = float(2 * _trigamma_inverse(var))
        s02 = np.exp(mean + digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0, s02 = np.inf, np.exp(mean)
    return (s02 if covariate is not None else float(s02[0])), d0


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (q) of a 1-d array; NaN stays NaN and is not counted."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.flatnonzero(~np.isnan(p))
    if not len(ok):
        return q
    order = ok[np.argsort(p[ok])]
    m = len(order)
    adj = p[order] * m / np.arange(1, m + 1)
    q[order] = np.minimum(1.0, np.minimum.accumulate(adj[::-1])[::-1])
    return q


# -- the comparison ----------------------------------------------------------------------------------------------

@dataclass
class Result:
    """Molecules × contrasts. ``lfc`` is the log2 fold change of (value + pseudo); ``status`` says, per molecule
    and contrast, whether it was tested and if not why (TESTED, TOO_RARE, ON_OFF, MISSING, NO_VARIANCE)."""
    molecules: list
    contrasts: list
    groups: list
    lfc: np.ndarray
    se: np.ndarray
    t: np.ndarray
    p: np.ndarray
    q: np.ndarray
    ci: tuple                    # (low, high), each molecules × contrasts
    df: np.ndarray               # total degrees of freedom per molecule
    status: np.ndarray           # molecules × contrasts, strings
    means: np.ndarray            # molecules × groups, of the values as given (not logged)
    n: np.ndarray                # molecules × groups, samples that recorded the molecule
    d0: float
    s02: object
    settings: dict = field(default_factory=dict)
    on_off: "np.ndarray | None" = None    # molecules × contrasts: absent (all 0) in one side, present in the other

    def test(self) -> str:
        """What test was done, in words."""
        s = self.settings
        if not np.any(self.status == TESTED):
            return "not tested (no variant has two replicates): log2 fold changes only"
        if not s.get("moderate", True):
            return "t test, each quantity its own variance (no moderation)"
        prior = "d0=inf" if not np.isfinite(self.d0) else f"d0={self.d0:.3g}"
        return (f"moderated t (limma method, {'trend' if s['trend'] else 'no trend'}, {prior})"
                + (f", TREAT |log2FC| > {s['lfc']:g}" if s["lfc"] else "")
                + f"; Benjamini-Hochberg q over {int(np.sum(self.status == TESTED))} molecule-contrasts")

    def test_rows(self) -> list:
        """The test as [label, value] rows, for a methods table."""
        s = self.settings
        n = int(np.sum(self.status == TESTED))
        if not n:
            return [["Test", "Not performed (n = 1 per variant; no replicate variance): log2 fold changes only"]]
        if not s.get("moderate", True):
            rows = [["Test", "Student's t-test (pooled residual variance per feature; no moderation)"]]
        else:
            prior = "∞" if not np.isfinite(self.d0) else f"{self.d0:.3g}"
            rows = [["Test", f"Empirical Bayes moderated t-test (limma{'-trend' if s['trend'] else ''}; prior df d₀ = {prior})"]]
        if s.get("lfc"):
            rows.append(["Threshold", f"TREAT, |log2FC| > {s['lfc']:g}"])
        rows.append(["Multiple testing", f"Benjamini–Hochberg over {n:,} tests; significant at q < {s['alpha']:g}"])
        return rows

    def methods(self) -> str:
        """One line saying what was done, for the top of a result and a CSV header."""
        s = self.settings
        n = {g: int(np.max(self.n[:, j])) if len(self.n) else 0 for j, g in enumerate(self.groups)}
        groups = ", ".join(f"{g} (n={k})" for g, k in n.items())
        return (f"Variants: {groups}. Value: log2(x + {s['pseudo']:g}). Not tested if every variant's mean < "
                f"{s['min_mean']:g}. Test: {self.test()}. Called at q < {s['alpha']:g}.")

    def called(self) -> np.ndarray:
        """+1 up, -1 down, 0 neither or not tested; molecules × contrasts."""
        hit = (self.status == TESTED) & (self.q < self.settings["alpha"])
        return np.where(hit, np.sign(self.lfc), 0).astype(int)


def compare(values, groups, contrasts, molecules=None, *, pseudo=1.0, min_mean=1.0, trend=True, min_lfc=0.0,
            alpha=0.05, conf=0.95, log=True, moderate=True, test_on_off=False) -> Result:
    """``values``: samples × molecules (NaN where a sample did not record a molecule); ``groups``: one variant
    name per sample; ``contrasts``: name -> {group: weight} (see against_reference, all_pairs, steps).
    ``log=False`` compares the values as they are (differences, not fold changes: for a quantity that can be
    0 or negative), with no rarity filter and no on/off; ``moderate=False`` gives each column its own variance
    (an ordinary t): for a few quantities in different units, which share no variance prior."""
    from scipy.stats import t as tdist
    x = np.asarray(values, dtype=float)
    if x.ndim != 2 or x.shape[0] != len(groups):
        raise ValueError("values must be samples × molecules, one variant per sample")
    names = list(dict.fromkeys(groups))
    cnames = list(contrasts)
    for c, w in contrasts.items():
        unknown = set(w) - set(names)
        if unknown:
            raise ValueError(f"contrast {c!r} names variants with no samples: {sorted(unknown)}")
    S, M, G, K = x.shape[0], x.shape[1], len(names), len(cnames)
    gi = np.array([names.index(g) for g in groups])
    W = np.array([[contrasts[c].get(g, 0.0) for c in cnames] for g in names])           # groups × contrasts
    seen = ~np.isnan(x)
    y = np.log2(np.where(seen, x, 0.0) + pseudo) if log else np.where(seen, x, 0.0)

    n = np.zeros((M, G), int)
    means = np.full((M, G), np.nan)
    ymean = np.full((M, G), np.nan)
    rss = np.zeros(M)
    for j in range(G):
        rows = gi == j
        n[:, j] = seen[rows].sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            means[:, j] = np.where(seen[rows], x[rows], 0).sum(axis=0) / n[:, j]
            ymean[:, j] = np.where(seen[rows], y[rows], 0).sum(axis=0) / n[:, j]
        with np.errstate(invalid="ignore"):
            dev = np.where(seen[rows], y[rows] - ymean[:, j], 0.0)    # a molecule no sample saw adds nothing
        rss += (dev ** 2).sum(axis=0)
    resid_df = (n.sum(axis=1) - (n > 0).sum(axis=1)).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        s2 = np.where(resid_df > 0, rss / resid_df, np.nan)
        amean = np.where(seen, y, 0).sum(axis=0) / seen.sum(axis=0)

    involved = W != 0
    # only the variants a contrast names: a variant no sample of which saw the molecule leaves it NaN (missing)
    lfc = np.column_stack([ymean[:, involved[:, k]] @ W[involved[:, k], k] for k in range(K)]) if K else np.zeros((M, 0))
    absent = (n == 0).astype(int) @ involved.astype(int) > 0                          # a named group, no samples
    with np.errstate(divide="ignore"):
        unscaled = np.sqrt((np.where(n > 0, 1.0 / n, np.inf) * 1.0) @ (W ** 2))      # M × K
    rare = (~(np.nanmax(np.where(n > 0, means, -np.inf), axis=1) >= min_mean) if log and min_mean is not None
            else np.zeros(M, bool))
    status = np.full((M, K), TESTED, dtype=object)
    status[resid_df == 0] = NO_VARIANCE
    on_off, alone = np.zeros((M, K), bool), np.zeros((M, K), bool)
    for k in range(K if log and min_mean is not None else 0):
        pos, neg = W[:, k] > 0, W[:, k] < 0
        for side, other in ((pos, neg), (neg, pos)):
            zero = np.all(np.where(n[:, side] > 0, means[:, side] == 0, True), axis=1)
            present = np.nanmax(np.where(n[:, other] > 0, means[:, other], -np.inf), axis=1) >= min_mean
            on_off[zero & present, k] = True
            alone[zero & present & (n[:, other].sum(axis=1) == 1), k] = True
    on_off &= ~rare[:, None] & ~absent
    status[on_off & alone] = NO_VARIANCE
    if not test_on_off:
        status[on_off] = ON_OFF
    status[rare] = TOO_RARE
    status[absent] = MISSING

    fit = (resid_df > 0) & ~rare & np.isfinite(s2)
    se, t, p = (np.full((M, K), np.nan) for _ in range(3))
    d0, s02 = np.nan, np.nan
    df_total = np.full(M, np.nan)
    if not moderate:                                        # each column's own variance: an ordinary t
        ok = fit & (s2 > 0)                                 # no spread at all (identical samples): nothing to test
        d0, s02 = 0.0, np.nan
        df_total = np.where(ok, resid_df, np.nan)
        se = np.sqrt(np.where(ok, s2, np.nan))[:, None] * unscaled
        with np.errstate(invalid="ignore", divide="ignore"):
            t = lfc / se
            p = 2 * tdist.sf(np.abs(t), df_total[:, None])
        status[(status == TESTED) & ~ok[:, None]] = NO_VARIANCE
    elif fit.sum() >= 2:
        s02_fit, d0 = prior(s2[fit], resid_df[fit], amean[fit] if trend else None)
        s0 = np.full(M, np.nan)
        s0[fit] = s02_fit
        s02 = s02_fit
        pooled = resid_df[fit].sum()
        if np.isfinite(d0):
            post = (d0 * s0 + resid_df * s2) / (d0 + resid_df)
            df_total = np.minimum(resid_df + d0, pooled)
        else:
            post, df_total = s0, np.full(M, pooled)
        se = np.sqrt(post)[:, None] * unscaled
        with np.errstate(invalid="ignore", divide="ignore"):
            t = lfc / se
            dfm = df_total[:, None]
            if min_lfc:
                tau = float(min_lfc)
                p = tdist.sf((np.abs(lfc) - tau) / se, dfm) + tdist.sf((np.abs(lfc) + tau) / se, dfm)
            else:
                p = 2 * tdist.sf(np.abs(t), dfm)
    else:
        status[status == TESTED] = NO_VARIANCE
    tested = status == TESTED
    p = np.where(tested, p, np.nan)
    q = np.full((M, K), np.nan)
    q[tested] = bh(p[tested])
    half = tdist.ppf(0.5 + conf / 2, df_total)[:, None] * se if np.isfinite(df_total).any() else np.full((M, K), np.nan)
    ci = (np.where(tested, lfc - half, np.nan), np.where(tested, lfc + half, np.nan))
    return Result(molecules=list(molecules) if molecules is not None else list(range(M)), contrasts=cnames,
                  groups=names, lfc=lfc, se=np.where(tested, se, np.nan), t=np.where(tested, t, np.nan), p=p, q=q,
                  ci=ci, df=df_total, status=status, means=means, n=n, d0=d0, s02=s02,
                  settings=dict(pseudo=pseudo, min_mean=min_mean, trend=trend, lfc=min_lfc, alpha=alpha, conf=conf,
                                log=log, moderate=moderate), on_off=on_off)
