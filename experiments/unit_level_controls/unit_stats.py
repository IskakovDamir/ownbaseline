"""
unit_stats.py: the trend test over replicated units, for many scores at once.

    from unit_stats import unit_trend
    tau, p, supported, sign = unit_trend(sets, primitive, ordinal, unit, batch, strata, n_perm, rng)

The statistic is the one of specificity/stats.sample_level_test and breadth_analyse.sample_trend_test
on the stratum-mean residual, with the same arithmetic, so S and tau are equal to theirs bit by bit.
Given the same generator the permutations are the same too, and so is p. What is new is that all
columns share one set of permutations.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "specificity"))
from stats import conditional_skill  # noqa: E402

MIN_CELLS = 5            # units with fewer cells are dropped, as in November
COLUMNS = 32             # columns ranked at a time
PAIRS = 10_000_000       # draws x pairs multiplied at a time, 40 MB in float32


def unit_trend(sets, primitive, ordinal, unit, batch, strata, n_perm, rng, skill=None):
    """
    sets       (cells, columns) raw scores, or (cells,) for one; a column is aligned with the ordinal here
    primitive  (cells,) the covariate: the strata were cut from it, and the conditional skill is taken on it
    ordinal    (cells,) stage, constant within a unit
    unit       (cells,) replicated unit: embryo, sample, library
    batch      (cells,) batch of the unit, constant within a unit, or None
    strata     (cells,) strata of the primitive, from own_baseline.conditional_null.strata_1d
    n_perm     permutations of the stage labels between the units of a batch, shared by all columns
    rng        numpy Generator. A caller that splits the columns over several calls passes a generator
               made from the same key each time; otherwise the calls do not share their permutations.
    skill      (columns,) conditional skill of every column on the primitive over cells, Eqs. (1) to (3), where
               it is known. It is computed here if left out, which is most of the running time.

    Returns four arrays, one entry per column:
    tau        Kendall's S between the units' mean residuals and their stages, summed over batches, per pair of different stages
    p          two-sided, with the +1 correction
    supported  p below 0.05, and S has the sign of the conditional skill: the November rule
    sign       +1 or -1, what own_baseline.conditional_skill.align multiplies the column by
    """
    t = unit_table(sets, primitive, ordinal, unit, batch, strata, n_perm, rng, skill)
    return t["tau"], t["p"], t["supported"], t["sign"]


def unit_table(sets, primitive, ordinal, unit, batch, strata, n_perm, rng, skill=None):
    """unit_trend with S, the conditional skill and `passes` beside its four arrays, and the design that was tested."""
    sets = np.asarray(sets)
    sets = sets[:, None] if sets.ndim == 1 else sets
    o, p, strata = np.asarray(ordinal, dtype=np.float64), np.asarray(primitive), np.asarray(strata)
    n, k = sets.shape
    if not n == len(o) == len(p) == len(strata) == len(unit) or (batch is not None and len(batch) != n):
        raise ValueError("scores, primitive, ordinal, unit, batch and strata do not hold the same cells")
    if not (np.isfinite(sets).all() and np.isfinite(o).all()):
        raise ValueError("a score or the ordinal is not finite")
    if skill is not None and np.shape(skill) != (k,):
        raise ValueError("one conditional skill per column is wanted")
    if (np.diff(p[np.lexsort((p, strata))]) < 0).any():
        raise ValueError("the strata are not consecutive along the primitive: they belong to another primitive or to other cells")

    units = unit_design(o, unit, batch)
    stage, (i, j) = units["stage"], units["pairs"]
    observed = np.sign(stage[i] - stage[j])
    n_pairs = float(np.abs(observed).sum())
    null = permuted_signs(units, n_perm, rng)
    by_stratum, by_unit = one_hot(strata), one_hot(unit)
    stratum_of = np.unique(strata, return_inverse=True)[1]
    centre = (n + 1) / 2
    o_rank = rankdata(o) - centre

    out = {key: np.empty(k) for key in ("S", "p", "sign")}
    for a in range(0, k, COLUMNS):
        sl = slice(a, min(a + COLUMNS, k))
        rank = rankdata(sets[:, sl].astype(np.float64), axis=0)
        # ranks are multiples of 1/2 and their sums stay far below 2^53, so this covariance is exact and has Spearman's sign
        sign = np.where(o_rank @ (rank - centre) < 0, -1.0, 1.0)
        rank = np.where(sign < 0, n + 1 - rank, rank)                                # the ranks of the aligned score
        resid = rank - group_means(by_stratum, rank)[stratum_of]
        means = group_means(by_unit, resid)[units["kept"]]
        order = np.sign(means[i] - means[j]).astype(np.float32)                      # pairs of units x columns
        s = observed @ order
        hits, step = np.zeros(order.shape[1]), max(1, PAIRS // max(len(i), 1))
        for lo in range(0, n_perm, step):
            hits += (np.abs(null[lo:lo + step].astype(np.float32) @ order) >= np.abs(s) - 1e-9).sum(axis=0)
        out["S"][sl], out["p"][sl], out["sign"][sl] = s, (1 + hits) / (n_perm + 1), sign
    out["tau"] = out["S"] / n_pairs if n_pairs else np.full(k, np.nan)
    out["conditional_skill"] = np.array([conditional_skill(s.astype(np.float64), [p], o) for s in sets.T] if skill is None else skill, dtype=np.float64)
    out["supported"] = supported(out["p"], out["S"], out["conditional_skill"])
    out["passes"] = passes(out["p"], out["S"], out["conditional_skill"])
    out["design"] = {key: units[key] for key in ("units", "units_dropped", "units_in_tested_batches", "batches_tested",
                                                 "units_of_several_stages")} | {"pairs": n_pairs, "n_perm": n_perm}
    return out


def supported(p, s, skill):
    """The November rule (breadth_analyse.supported): the trend over units has the sign of the conditional skill over cells."""
    return (p < 0.05) & (np.sign(s) == np.sign(skill))


def passes(p, s, skill):
    """Passing over units: supported, and in the direction in which the cell-level floor counts too."""
    return supported(p, s, skill) & (np.asarray(skill) > 0)


def unit_design(ordinal, unit, batch=None):
    """
    The units of at least MIN_CELLS cells, their stages, and the pairs of units that share a batch.
    A batch whose units all have one stage is left out, as in November. Stage and batch of a unit are
    those of its first cell.
    """
    _, first, inv, cells = np.unique(unit, return_index=True, return_inverse=True, return_counts=True)
    kept = cells >= MIN_CELLS
    stage = ordinal[first][kept]
    batch = np.zeros(len(first), dtype=int) if batch is None else np.asarray(batch)[first]
    groups = [np.flatnonzero(batch[kept] == b) for b in np.unique(batch[kept])]
    groups = [g for g in groups if len(np.unique(stage[g])) > 1]
    pairs = [g[np.stack(np.triu_indices(len(g), 1))] for g in groups]
    return {"kept": kept, "stage": stage, "groups": groups, "pairs": np.concatenate(pairs, axis=1) if pairs else np.zeros((2, 0), dtype=int),
            "units": int(kept.sum()), "units_dropped": int((~kept).sum()), "units_in_tested_batches": sum(len(g) for g in groups),
            "batches_tested": len(groups), "units_of_several_stages": len(np.unique(inv[ordinal != ordinal[first][inv]]))}


def permuted_signs(units, n_perm, rng):
    """Sign of the stage difference of every pair under each permutation of stages within batches: draws x pairs, int8."""
    level = np.unique(units["stage"], return_inverse=True)[1].astype(np.int16)        # stages as integers of the same order
    out = [np.zeros((n_perm, 0), dtype=np.int8)]
    for g in units["groups"]:
        drawn = level[g][np.argsort(rng.random((n_perm, len(g))), axis=1)]
        i, j = np.triu_indices(len(g), 1)
        signs = np.empty((n_perm, len(i)), dtype=np.int8)
        step = max(1, PAIRS // len(i))
        for lo in range(0, n_perm, step):
            signs[lo:lo + step] = np.sign(drawn[lo:lo + step][:, i] - drawn[lo:lo + step][:, j])
        out.append(signs)
    return np.concatenate(out, axis=1)


def one_hot(labels):
    """Groups x cells, with a row per distinct label in sorted order."""
    ids, inv = np.unique(labels, return_inverse=True)
    return sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(ids), len(inv)))


def group_means(groups, x):
    """Mean of x over each group: the sums run over cells in file order, as np.bincount adds them."""
    return (groups @ x) / np.diff(groups.indptr)[:, None]
