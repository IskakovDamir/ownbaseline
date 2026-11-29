"""
A floor measured on your own cells, without the simulator.

The shipped floor is read from a simulated null, so it covers a score that is its
primitive plus noise and nothing else. A score and an ordinal that share a curved
function of the primitive clear it with zero true conditional skill, because a
straight line on ranks leaves the curve in the residual. In the calibration of
experiments/conditional_null that happened in every replicate.

The null here is built from the data. If the score carries nothing beyond its
primitive, score and ordinal are independent given the primitive, so permuting the
score among cells with nearly the same primitive value leaves the joint law
unchanged (Berrett et al. 2020, JRSS B 82:175). A draw keeps the real primitive, the
real ordinal, their dependence, and the score's own relation to the primitive,
curve included. The estimator then runs on the draw as it runs on the real score.

    from own_baseline.conditional_null import permutation_floor
    r = permutation_floor(score, ordinal, primitive)
    r["value"], r["floor"], r["clears"]

The ordinal is never used to form strata. With more than one covariate strata are too
wide to hold, in calibration or in principle, so gcm() answers there: score and ordinal
are both regressed on the covariates by cross-fitted boosting and the covariance of the
two residuals is tested.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata, spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.isotonic import IsotonicRegression

from .conditional_skill import align, kang_taub, rank_resid_multi

SEED = 42
RESIDUALS = ("linear", "stratum_mean", "isotonic")


def rng_for(*key):
    return np.random.default_rng([SEED, *key])


def m_for(n):
    """Cells per stratum. 25 and 100 held the false-clear rate near nominal in the calibration."""
    return 25 if n <= 3000 else 100


def as_vector(x, name):
    a = np.asarray(x, dtype=float)
    if a.ndim == 2 and 1 in a.shape:
        a = a.ravel()
    if a.ndim != 1:
        raise ValueError(f"{name} must hold one value per cell, got shape {a.shape}")
    return a


def as_covariates(primitives, n):
    """One vector, a sequence of vectors, a 2-D array or the values of a dict, as vectors of n cells."""
    if isinstance(primitives, dict):
        primitives = list(primitives.values())
    if isinstance(primitives, (list, tuple)) and len(primitives) and np.ndim(primitives[0]) == 0:
        primitives = np.asarray(primitives, dtype=float)    # a plain sequence of numbers is one vector
    if isinstance(primitives, (list, tuple)):
        return [as_vector(c, "each primitive") for c in primitives]
    a = np.asarray(primitives, dtype=float)
    if a.ndim != 2:
        return [as_vector(a, "primitives")]
    if a.shape[1] == n:             # one row per primitive, as conditional_skill reads a 2-D array
        return list(a)
    if a.shape[0] == n:
        return [a[:, j] for j in range(a.shape[1])]
    raise ValueError(f"primitives has shape {a.shape} for {n} cells; give one row or one column per primitive")


def checked(score, ordinal, primitives):
    """
    Score, ordinal and covariates as vectors of one length holding no NaN, or a ValueError.

    A NaN is refused and not dropped. rankdata hands one NaN to every rank of its vector,
    the boosted fit reads a column of NaN as missing, and gcm() then returned the T of no
    covariate at all: a score that was its primitive plus noise cleared. An infinity is
    read as before, as the extreme rank.
    """
    s, o = as_vector(score, "score"), as_vector(ordinal, "ordinal")
    covs = as_covariates(primitives, len(s))
    if not covs:
        raise ValueError("no primitive given")
    lengths = sorted({len(c) for c in covs})
    if len(o) != len(s) or lengths != [len(s)]:
        raise ValueError("score, ordinal and primitives must hold one value per cell: "
                         f"score {len(s)}, ordinal {len(o)}, {len(covs)} primitives of length {lengths}")
    bad = np.isnan(np.column_stack([s, o, *covs])).any(axis=1)
    if bad.any():
        raise ValueError(f"{int(bad.sum())} of {len(s)} cells hold a NaN in the score, the ordinal or a primitive; "
                         "drop them first, as `ownbaseline check` does")
    return s, o, covs


def as_key(key):
    return (key,) if isinstance(key, (int, np.integer)) else tuple(key)


def strata_1d(p, m, rng):
    """Consecutive strata of m cells along p; ties broken at random, the last stratum takes the rest."""
    n = len(p)
    shuffled = rng.permutation(n)
    order = shuffled[np.argsort(p[shuffled], kind="stable")]
    labels = np.empty(n, dtype=np.int64)
    labels[order] = np.minimum(np.arange(n) // m, max(n // m - 1, 0))
    return labels


def crossfit(y, X, folds):
    pred = np.empty(len(y))
    for f in np.unique(folds):
        fit = HistGradientBoostingRegressor(max_iter=200, random_state=SEED).fit(X[folds != f], y[folds != f])
        pred[folds == f] = fit.predict(X[folds == f])
    return pred


def gcm(score, ordinal, primitives, *, key=(0,), polarity=None):
    """
    The generalised covariance measure on ranks (Shah and Peters 2020, Ann. Statist. 48:1514).

    Both the score's rank and the ordinal's rank are regressed on the covariates by
    cross-fitted gradient boosting, so a curve shared by score and ordinal leaves both.
    T is standard normal under conditional independence when the two fits converge. The
    score is aligned first, Eq. (1), unless polarity fixes its sign and with it the
    orientation of the ordinal. Returns T, the partial rank correlation and clears. The
    threshold is 3.5 and not 1.96: at k = 4 and large n the boosted fits leave a little of a
    curve behind and T drifts upward, to a mean of 1.45 in the worst calibration case.

    primitives is one (n,) vector, a sequence of them, a 2-D array with one row or one
    column per primitive, or the values of a dict. A NaN in any input raises a ValueError.
    So does a training fold too small for the boosted fit to split, since that fold would
    be predicted by its mean. The calibration ran at n = 3,000 and 39,505
    (experiments/conditional_null/PREREG.md); nothing smaller was measured.
    """
    s, o, covs = checked(score, ordinal, primitives)
    X = np.column_stack([rankdata(c) for c in covs])
    aligned = align(s, o) if polarity is None else polarity * s
    folds = rng_for(4, *as_key(key)).integers(0, 5, len(s))
    leaf = HistGradientBoostingRegressor().min_samples_leaf
    smallest = len(s) - int(np.bincount(folds, minlength=5).max())
    if smallest < 2 * leaf:
        raise ValueError(f"gcm cannot condition on {len(s)} cells: a training fold holds {smallest}, and below "
                         f"{2 * leaf} the boosted fit makes no split")
    rs = rankdata(aligned) - crossfit(rankdata(aligned), X, folds)
    ro = rankdata(o) - crossfit(rankdata(o), X, folds)
    prod = rs * ro
    t = float(np.sqrt(len(s)) * prod.mean() / prod.std())
    r = float(np.corrcoef(rs, ro)[0, 1])
    return {"T": t, "partial_rank_correlation": r, "clears": bool(t > 3.5)}


def permute_within(s, labels, rng):
    base = np.argsort(labels, kind="stable")
    drawn = np.lexsort((rng.random(len(s)), labels))
    out = np.empty_like(s)
    out[base] = s[drawn]
    return out


def resid_isotonic(s, p):
    y, x = rankdata(s), rankdata(p)
    rising = spearmanr(x, y).statistic >= 0
    fit = IsotonicRegression(increasing=bool(rising), out_of_bounds="clip").fit(x, y)
    return y - fit.predict(x)


def resid_stratum_mean(s, labels):
    y = rankdata(s)
    return y - (np.bincount(labels, y) / np.bincount(labels))[labels]


def residuals(s, covs, labels, which):
    if which == "linear":
        return rank_resid_multi(s, covs)
    if which == "isotonic":
        return resid_isotonic(s, covs[0])
    return resid_stratum_mean(s, labels)


def cs_value(s, covs, labels, o, which, polarity=None):
    """Conditional skill. polarity None is the registered reading, the sign taken from the data."""
    if polarity is None:
        return kang_taub(residuals(align(s, o), covs, labels, which), o)
    return kang_taub(residuals(polarity * s, covs, labels, which), o)


def permutation_floor(score, ordinal, primitives, *, residual="linear", m=None, n_draws=200, key=(0,)):
    """
    Conditional skill against a floor measured on these cells.

    Parameters
    ----------
    score, ordinal : (n,) arrays, finite
    primitives : (n,) array, or a one-element sequence, a one-column or one-row array, or
        a one-entry dict
    residual : "linear", the registered fit; "stratum_mean", which also removes a
        non-monotone trace; "isotonic"
    m : cells per stratum, default m_for(n)
    n_draws : draws of the null
    key : seed stream

    Returns a dict with value, floor (the 97.5th percentile of the draws), clears,
    null_mean, m and strata.

    Where the score's ranks are the primitive's, in either direction, its conditional skill
    is zero by construction and the least-squares residual is rounding debris (defect F-2).
    No value is reported then, under any residual: value and floor are None, clears is
    False, and refused says why, as `ownbaseline check` does. The test is the one check
    applies, own_baseline.cli.residual_scale below DEBRIS_RATIO, and it catches exact rank
    agreement only. One tie is enough to pass it: the residual is then no longer debris,
    the score is read, and a monotone function of the primitive can clear.

    A ValueError is raised for a NaN, an unknown residual, and cells that make a single
    stratum, where a draw would permute the score across all cells and condition on
    nothing. The calibration ran at n = 3,000 and 39,505 with the rho parameter at 0.5 and
    0.9 (experiments/conditional_null/PREREG.md).
    """
    from .cli import DEBRIS_RATIO, residual_scale    # not at the top: cli reads the terminal on import
    s, o, covs = checked(score, ordinal, primitives)
    if len(covs) > 1:
        raise ValueError("strata were calibrated for one primitive; use gcm() for several")
    if residual not in RESIDUALS:
        raise ValueError(f"residual must be one of {RESIDUALS}, got {residual!r}")
    if n_draws < 1 or (m is not None and m < 0):
        raise ValueError("n_draws must be at least 1 and m positive")
    key = as_key(key)
    m = m or m_for(len(s))
    labels = strata_1d(covs[0], m, rng_for(2, *key))
    strata = int(labels.max()) + 1
    if strata < 2:
        raise ValueError(f"{len(s)} cells make one stratum at m = {m}, so nothing would be conditioned on; "
                         "use a smaller m or more cells")
    ratio, _ = residual_scale(align(s, o), covs)
    if ratio < DEBRIS_RATIO:
        return {"value": None, "floor": None, "clears": False, "null_mean": None, "m": m, "strata": strata,
                "n_draws": 0, "residual": residual, "residual_scale": ratio,
                "refused": ("the score is a rank-preserving function of this primitive: its largest rank "
                            "residual is {:.1f} times the arithmetic noise floor, where a real residual is "
                            "around 1e14. Its conditional skill is zero by construction.").format(ratio)}
    v = cs_value(s, covs, labels, o, residual)
    d = np.array([cs_value(permute_within(s, labels, rng_for(3, *key, i)), covs, labels, o, residual)
                  for i in range(n_draws)])
    q = float(np.quantile(d, 0.975))
    return {"value": v, "floor": q, "clears": bool(v > q), "null_mean": float(d.mean()), "m": m,
            "strata": strata, "n_draws": n_draws, "residual": residual}
