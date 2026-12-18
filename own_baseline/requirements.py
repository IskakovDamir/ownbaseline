"""
The three requirements: what a score has to pass beyond the floor of `ownbaseline check`.

    1. random gene sets   the score's conditional skill is placed among the same
                          statistic of random gene sets scored on the same cells
    2. the sample         the residual trend is tested over the samples the stages
                          were assigned to, by permuting stages between samples
                          inside each batch
    3. equal depth        every cell is drawn down to one number of counts, and the
                          score and the primitives are recomputed there

`run_requirements` runs the three on a count matrix and returns a dict; the command
`ownbaseline requirements` prints it. The pieces are public, so a study can take one:

    from own_baseline import requirements as rq
    x, _ = rq.log_normalise(counts)                        # cells x genes
    sets = rq.draw_gene_sets(rq.gene_universe(counts))     # 1,000 sets of 200 genes
    null = rq.control_skill(rq.score_gene_sets(x, sets), stage, [gene_count])
    rq.place_among_controls(rq.conditional_skill(score, stage, [gene_count]), null)

These are the functions of experiments/specificity (controls.py, stats.py, analyse.py,
breadth_analyse.py), moved here with the same arithmetic. Every random stream takes a
`seed`, one integer or a sequence of them, and opens numpy's default_rng on it, so the
registered numbers come back when the registered key is given: gene set j of a series was
drawn from [20261122, 1, series, 200, j], which is
draw_gene_sets(universe, seed=(20261122, 1, series, 200)).
experiments/specificity/library_check.py does this for GSE106474 and compares the result
with the stored files.

Counts are cells x genes, scipy sparse or dense, raw and integer. The module needs numpy
and scipy; it reads no file and no AnnData.
"""
from __future__ import annotations

import math
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import scipy.sparse as sp
from scipy.stats import spearmanr

from .conditional_null import cs_value, m_for, permute_within, resid_stratum_mean, strata_1d
from .conditional_skill import align, kang_taub, rank_resid_multi

__all__ = [
    "SEED", "Seed", "rng_for",
    # counts and primitives
    "as_counts", "log_normalise", "detected_genes", "shannon_entropy", "degree_correlation",
    # requirement 1
    "gene_universe", "draw_gene_sets", "score_gene_sets", "conditional_skill", "control_skill",
    "percentile", "place_among_controls", "permutation_floors",
    # requirement 2
    "stratum_residual", "sample_trend_test",
    # requirement 3
    "thin_counts",
    "run_requirements",
]

SEED = 20261122                 # the seed of experiments/specificity
Seed = Union[int, Sequence[int]]

GENES_PER_SET, N_SETS, MIN_CELLS = 200, 1000, 10
DEPTH, N_DRAWS, N_PERM, MIN_CELLS_PER_SAMPLE = 1000, 200, 100_000, 5
ALPHA = 0.05

# second entry of the seed, one per kind of draw; the numbering of experiments/specificity
_SETS, _THIN, _FLOOR_STRATA, _FLOOR_DRAWS, _SAMPLE_STRATA, _SAMPLE_PERM = 1, 4, 5, 6, 7, 8
_ROW_FLOOR = 14

_ROWS = 20_000                  # cells densified at a time


def rng_for(seed: Seed, *key: int) -> np.random.Generator:
    """numpy's default generator on [*seed, *key]."""
    base = (seed,) if isinstance(seed, (int, np.integer)) else tuple(seed)
    return np.random.default_rng([*(int(s) for s in base), *(int(k) for k in key)])


# ---------------------------------------------------------------------------- counts

def as_counts(counts: Any) -> sp.csr_matrix:
    """
    Cells x genes as CSR with no stored zero and no duplicate, or a ValueError.

    Thinning draws counts without replacement, so the matrix must hold raw counts: a
    negative or fractional entry is refused.
    """
    x = sp.csr_matrix(counts)                       # shares the arrays of a CSR input
    if not x.has_canonical_format or np.any(x.data == 0):
        x = x.copy()
        x.sum_duplicates()
        x.eliminate_zeros()
    if not np.all(np.isfinite(x.data)) or np.any(x.data < 0) or np.any(x.data != np.rint(x.data)):
        raise ValueError("the matrix holds values that are negative, fractional or not finite; "
                         "the three requirements need raw integer counts")
    return x


def _library_size(x: sp.csr_matrix) -> np.ndarray:
    return np.asarray(x.sum(axis=1, dtype=np.float64)).ravel()


def log_normalise(counts: Any) -> Tuple[sp.csr_matrix, float]:
    """log1p of counts scaled to the median library size, zeros kept sparse: (matrix, target size)."""
    x = sp.csr_matrix(counts)
    lib = _library_size(x)
    target = float(np.median(lib[lib > 0])) if np.any(lib > 0) else 1.0
    inv = np.divide(target, lib, out=np.zeros_like(lib), where=lib > 0)
    data = np.log1p(x.data.astype(np.float64) * np.repeat(inv, np.diff(x.indptr)))
    return sp.csr_matrix((data, x.indices.copy(), x.indptr.copy()), shape=x.shape), target


def detected_genes(counts: Any) -> np.ndarray:
    """Genes with at least one count, per cell."""
    return np.asarray((sp.csr_matrix(counts) > 0).sum(axis=1)).ravel().astype(np.float64)


def shannon_entropy(counts: Any) -> np.ndarray:
    """Entropy in bits of each cell's count distribution, as potency_metrics.stemid_entropy, without densifying."""
    x = sp.csr_matrix(counts)
    lib = _library_size(x)
    d = x.data.astype(np.float64)
    xlx = np.zeros_like(d)
    pos = d > 0
    xlx[pos] = d[pos] * np.log(d[pos])
    total = np.asarray(sp.csr_matrix((xlx, x.indices, x.indptr), shape=x.shape).sum(axis=1)).ravel()
    safe = np.where(lib > 0, lib, 1.0)
    return np.where(lib > 0, (np.log(safe) - total / safe) / np.log(2.0), 0.0)


def degree_correlation(expression: Any, degree: Sequence[float]) -> np.ndarray:
    """Per cell, the Pearson correlation of expression (cells x network genes) with node degree."""
    x = sp.csr_matrix(expression)
    deg = np.asarray(degree, dtype=np.float64)
    if x.shape[1] != len(deg):
        raise ValueError(f"expression has {x.shape[1]} genes and degree {len(deg)}")
    m = x.shape[1]
    dc = deg - deg.mean()
    numer = np.asarray(x @ dc).ravel()
    sx = np.asarray(x.sum(axis=1)).ravel()
    sxx = np.asarray(x.multiply(x).sum(axis=1)).ravel()
    den = np.sqrt(np.maximum(sxx - sx * sx / m, 0.0)) * np.sqrt((dc * dc).sum())
    return np.divide(numer, den, out=np.zeros_like(numer), where=den > 0)


# ---------------------------------------------------------------- 1. random gene sets

def gene_universe(counts: Any, min_cells: int = MIN_CELLS) -> np.ndarray:
    """Column indices of the genes detected in at least `min_cells` cells, the pool a random set is drawn from."""
    return np.flatnonzero(np.asarray((sp.csr_matrix(counts) > 0).sum(axis=0)).ravel() >= min_cells)


def draw_gene_sets(universe: Sequence[int], n_genes: int = GENES_PER_SET, n_sets: int = N_SETS,
                   *, seed: Seed = (SEED, _SETS)) -> np.ndarray:
    """(n_sets, n_genes) gene indices. Set j is a uniform draw without replacement from the stream [*seed, j]."""
    universe = np.asarray(universe)
    if n_genes > len(universe):
        raise ValueError(f"a set of {n_genes} genes cannot be drawn from {len(universe)} detected genes; "
                         "ask for fewer genes per set")
    return np.stack([rng_for(seed, j).choice(universe, n_genes, replace=False) for j in range(n_sets)])


def score_gene_sets(expression: Any, gene_sets: np.ndarray) -> np.ndarray:
    """
    (cells, sets) float32: the mean expression over each set's genes, on log-normalised counts.

    This is the control score. Nothing in it is fitted and no stage is read.
    """
    x = sp.csr_matrix(expression)
    m, g = gene_sets.shape
    w = sp.csr_matrix((np.full(m * g, 1.0 / g), (gene_sets.ravel(), np.repeat(np.arange(m), g))),
                      shape=(x.shape[1], m))
    out = np.empty((x.shape[0], m), dtype=np.float32)
    for lo in range(0, x.shape[0], _ROWS):
        out[lo:lo + _ROWS] = (x[lo:lo + _ROWS] @ w).toarray()
    return out


def conditional_skill(score: np.ndarray, ordinal: np.ndarray, covariates: Sequence[np.ndarray]) -> float:
    """
    Kendall tau_b between the ordinal and the rank residual of the aligned score.

    The score is signed so that its Spearman correlation with the ordinal is positive, its
    ranks are fitted by least squares on the covariates' ranks, and the residual is scored.
    A value near rank identity with a covariate is rounding debris (defect F-2);
    run_requirements refuses it, this function does not look.
    """
    return kang_taub(rank_resid_multi(align(score, ordinal), list(covariates)), ordinal)


def control_skill(control_scores: np.ndarray, ordinal: np.ndarray, covariates: Sequence[np.ndarray],
                  *, on_step: Optional[Callable[[int, int], None]] = None) -> np.ndarray:
    """conditional_skill of every column of control_scores, over the same covariates."""
    k = control_scores.shape[1]
    out = np.empty(k)
    for j in range(k):
        out[j] = conditional_skill(control_scores[:, j].astype(np.float64), ordinal, covariates)
        if on_step is not None:
            on_step(j + 1, k)
    return out


def percentile(value: float, controls: np.ndarray) -> float:
    """The share of controls strictly below the value, from 0 to 1."""
    return float(np.mean(np.asarray(controls) < value))


def place_among_controls(value: float, controls: np.ndarray) -> Dict[str, Any]:
    """
    Where a conditional skill sits among the controls' values over the same covariates.

    exceeds_p975 is the registered reading: the value is above the controls' 97.5th
    percentile. Genes are correlated, so the controls describe this transcriptome on this
    ordinal, and the percentile is no p-value.
    """
    q = np.quantile(controls, [0.025, 0.5, 0.975])
    return {"percentile": percentile(value, controls), "controls": int(len(controls)),
            "control_p025": float(q[0]), "control_median": float(q[1]), "control_p975": float(q[2]),
            "exceeds_p975": bool(value > q[2])}


def permutation_floors(scores: np.ndarray, ordinal: np.ndarray, primitive: np.ndarray, *,
                       n_draws: int = N_DRAWS, cells_per_stratum: Optional[int] = None,
                       strata_seed: Seed = (SEED, _FLOOR_STRATA), seed: Seed = (SEED, _FLOOR_DRAWS),
                       on_step: Optional[Callable[[int, int], None]] = None) -> Union[float, np.ndarray]:
    """
    The 97.5th percentile of conditional skill when the score is permuted among cells of
    nearly equal primitive value: one floor for a vector, one per column for a matrix.

    The null is that of conditional_null.permutation_floor. Here the strata are cut once and
    shared by all columns, and the two random streams are named, so that a floor of the
    registered runs can be returned. Draw i of a vector opens [*seed, i]. Column j of a
    matrix opens [*seed, j - j % 2, j % 2, i]: the registered runs handed the sets to their
    workers in pairs and keyed a draw by the pair's first set and the place in the pair.
    """
    mat = np.asarray(scores)
    primitive = np.asarray(primitive, dtype=np.float64)
    labels = strata_1d(primitive, cells_per_stratum or m_for(len(primitive)), rng_for(strata_seed))
    if labels.max() < 1:
        raise ValueError(f"{len(primitive)} cells make a single stratum, so nothing would be conditioned on; "
                         "use a smaller cells_per_stratum or more cells")

    def one(column: np.ndarray, key: Tuple[int, ...]) -> float:
        s = column.astype(np.float64)
        draws = [cs_value(permute_within(s, labels, rng_for(seed, *key, i)), [primitive], labels, ordinal, "linear")
                 for i in range(n_draws)]
        return float(np.quantile(np.array(draws), 0.975))

    if mat.ndim == 1:
        return one(mat, ())
    out = np.empty(mat.shape[1])
    for j in range(mat.shape[1]):
        out[j] = one(mat[:, j], (j - j % 2, j % 2))
        if on_step is not None:
            on_step(j + 1, mat.shape[1])
    return out


# -------------------------------------------------------- 2. the sample as the unit

def stratum_residual(score: np.ndarray, ordinal: np.ndarray, primitive: np.ndarray, *,
                     cells_per_stratum: Optional[int] = None, seed: Seed = (SEED, _SAMPLE_STRATA)) -> np.ndarray:
    """
    The aligned score's rank minus its mean rank among cells of nearly equal primitive value.

    The sample test reads this residual and not the least-squares one. Where a score is a
    curve of its primitive, a straight line on ranks leaves the curve in the residual, the
    sample means inherit it, and the trend test rejects for a score that carries nothing.
    """
    primitive = np.asarray(primitive, dtype=np.float64)
    labels = strata_1d(primitive, cells_per_stratum or m_for(len(primitive)), rng_for(seed))
    return resid_stratum_mean(align(score, ordinal), labels)


def _kendall_s(r: np.ndarray, o: np.ndarray) -> float:
    return float((np.sign(r[:, None] - r[None, :]) * np.sign(o[:, None] - o[None, :])).sum()) / 2.0


def _arrangements(groups: Sequence[np.ndarray]) -> int:
    total = 1
    for st in groups:
        total *= math.factorial(len(st))
        for c in np.unique(st, return_counts=True)[1]:
            total //= math.factorial(int(c))
    return total


def sample_trend_test(residual: np.ndarray, sample: Sequence[Any], ordinal: np.ndarray,
                      batch: Optional[Sequence[Any]] = None, *, n_perm: int = N_PERM,
                      min_cells: int = MIN_CELLS_PER_SAMPLE, seed: Seed = (SEED, _SAMPLE_PERM)) -> Dict[str, Any]:
    """
    Trend of the per-sample mean residual over the samples' stages, the sample as the unit.

    Parameters
    ----------
    residual : (n,) per-cell residual, from stratum_residual
    sample : (n,) the biological sample of each cell: an embryo, a pool, a donor
    ordinal : (n,) stage of each cell, constant within a sample
    batch : (n,) batch of each cell, constant within a sample, or None for one batch
    n_perm : permutations of the stage labels between the samples of a batch
    min_cells : a sample with fewer cells is left out

    The statistic is Kendall's S between sample means and sample stages, summed over
    batches. Stages are permuted inside a batch only, so a difference between batches makes
    no trend. The p-value is two-sided Monte Carlo with the +1 correction.

    Returns S, tau (S over the pairs whose stages differ), p_two_sided, the sample and batch
    counts, and arrangements, the number of distinct stage assignments the design allows. The
    reverse of an assignment is as extreme as the assignment, so the exact p is at least
    2 / arrangements, and a design with few of them cannot return a small p.
    """
    residual = np.asarray(residual, dtype=np.float64)
    ordinal = np.asarray(ordinal, dtype=np.float64)
    ids, first, inv, counts = np.unique(np.asarray(sample), return_index=True, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    st = ordinal[first]
    if np.any(ordinal != st[inv]):
        bad = ids[np.unique(inv[ordinal != st[inv]])]
        raise ValueError(f"{len(bad)} of {len(ids)} samples hold cells of more than one stage, {bad[0]!s} among them; "
                         "the stage must be a property of the sample")
    if batch is None:
        bt = np.zeros(len(ids), dtype=int)
    else:
        codes = np.unique(np.asarray(batch), return_inverse=True)[1].ravel()
        bt = codes[first]
        if np.any(codes != bt[inv]):
            raise ValueError("a sample spans more than one batch; the batch must be a property of the sample")
    means = np.bincount(inv, residual) / counts
    keep = counts >= min_cells
    means, st, bt = means[keep], st[keep], bt[keep]
    groups = [g for g in (np.flatnonzero(bt == b) for b in np.unique(bt)) if len(np.unique(st[g])) > 1]
    if not groups:
        raise ValueError("no batch holds samples of two stages, so there is no stage label to permute")
    s_obs = sum(_kendall_s(means[g], st[g]) for g in groups)
    pairs = sum(float(np.abs(np.sign(st[g][:, None] - st[g][None, :])).sum()) / 2.0 for g in groups)
    rng = rng_for(seed)
    s_null = np.zeros(n_perm)
    for g in groups:
        a = np.sign(means[g][:, None] - means[g][None, :]).astype(np.float32)
        step = max(1, min(10_000, int(2e7 // len(g) ** 2)))     # the stream is read in order, so the block size changes nothing
        for lo in range(0, n_perm, step):
            hi = min(lo + step, n_perm)
            op = st[g][np.argsort(rng.random((hi - lo, len(g))), axis=1)].astype(np.float32)
            b = np.sign(op[:, :, None] - op[:, None, :])
            s_null[lo:hi] += np.einsum("ij,kij->k", a, b) / 2.0
    p = float((1 + np.sum(np.abs(s_null) >= abs(s_obs) - 1e-9)) / (n_perm + 1))
    return {"S": s_obs, "tau": s_obs / pairs, "p_two_sided": p, "samples": int(keep.sum()),
            "samples_dropped": int((~keep).sum()), "batches": len(groups),
            "samples_in_tested_batches": int(sum(len(g) for g in groups)), "pairs": pairs, "n_perm": n_perm,
            "arrangements": _arrangements([st[g] for g in groups])}


# ------------------------------------------------------------------- 3. equal depth

def thin_counts(counts: Any, depth: int = DEPTH, *, seed: Seed = (SEED, _THIN)) -> Tuple[np.ndarray, sp.csr_matrix]:
    """
    Every cell with at least `depth` counts drawn down to exactly `depth`, without replacement.

    The draw is multivariate hypergeometric: the cell's counts are the urn. Returns the
    indices of the cells that reach the depth and their thinned counts, in that order. One
    stream runs through the cells in row order.
    """
    x = as_counts(counts)
    keep = np.flatnonzero(_library_size(x) >= depth)
    if depth < 1 or not len(keep):
        raise ValueError(f"no cell holds {depth:,} counts; choose a smaller depth")
    rng = rng_for(seed)
    indptr, indices, data = [0], [], []
    for c in keep:
        seg = slice(x.indptr[c], x.indptr[c + 1])
        drawn = rng.multivariate_hypergeometric(x.data[seg].astype(np.int64), depth)
        nz = drawn > 0
        indices.append(x.indices[seg][nz])
        data.append(drawn[nz])
        indptr.append(indptr[-1] + int(nz.sum()))
    thinned = sp.csr_matrix((np.concatenate(data).astype(np.float64), np.concatenate(indices), np.array(indptr)),
                            shape=(len(keep), x.shape[1]))
    return keep, thinned


# ----------------------------------------------------------------- the three together

def _rho(a: np.ndarray, b: np.ndarray) -> float:
    return float(spearmanr(a, b).statistic)


def run_requirements(counts: Any, score: Sequence[float], ordinal: Sequence[float],
                     primitives: Mapping[str, Sequence[float]], *,
                     sample: Optional[Sequence[Any]] = None, batch: Optional[Sequence[Any]] = None,
                     rescore: Optional[Callable[[np.ndarray, sp.csr_matrix], Optional[Sequence[float]]]] = None,
                     n_sets: int = N_SETS, genes_per_set: int = GENES_PER_SET, min_cells: int = MIN_CELLS,
                     depth: int = DEPTH, n_draws: int = N_DRAWS, n_perm: int = N_PERM,
                     floor_sets: int = 0, seed: int = 42,
                     on_step: Optional[Callable[[str, int, int], None]] = None) -> Dict[str, Any]:
    """
    The three requirements on one score.

    Parameters
    ----------
    counts : cells x genes, raw integer counts
    score, ordinal : (n,) finite. The ordinal is a stage fixed before sequencing.
    primitives : name to (n,) vector, the low-order statistics to remove, one at a time and
        jointly
    sample, batch : (n,) labels. Without `sample` the second requirement is not run.
    rescore : called with the kept cells and their thinned counts, returns the score
        recomputed on them. Without it, or when it returns None, the third requirement reads
        the gene count only, because a stored score keeps the depth it was computed at.
    floor_sets : also measure the permutation floor of the first so many random sets on each
        primitive, and report the share above it. It costs n_draws evaluations per set.

    Returns a dict with random_gene_sets, sample_level and equal_depth. Each holds `ran` and,
    where it did not, `reason`. The decisions are the registered ones: a conditional skill
    above the 97.5th percentile of the random sets; a two-sided p below 0.05 over the samples
    with the sign of the conditional skill. No threshold was registered for depth, so the
    third entry reports correlations and signs. score_changes_direction compares the cells that
    reach the depth with themselves, before and after thinning. A sign that differs between all
    cells and those cells, at raw depth, comes from the cells left out and is
    reported as dropped_cells_change_direction.
    """
    from .cli import DEBRIS_RATIO, residual_scale    # not at the top: cli reads the terminal on import
    x = as_counts(counts)
    s, o = np.asarray(score, dtype=np.float64), np.asarray(ordinal, dtype=np.float64)
    prims = {k: np.asarray(v, dtype=np.float64) for k, v in primitives.items()}
    n = x.shape[0]
    for name, v in {"score": s, "ordinal": o, **prims}.items():
        if v.shape != (n,):
            raise ValueError(f"{name} holds {v.shape} values for {n} cells")
        if not np.all(np.isfinite(v)):
            raise ValueError(f"{name} holds a value that is not finite; drop those cells first")
    if not prims:
        raise ValueError("no primitive given")
    if s.min() == s.max():
        raise ValueError("the score is the same in every cell, so it has no order to test")
    for name, labels in (("sample", sample), ("batch", batch)):
        if labels is not None and len(labels) != n:
            raise ValueError(f"{name} holds {len(labels)} labels for {n} cells")

    def step(label: str) -> Optional[Callable[[int, int], None]]:
        return None if on_step is None else (lambda j, k: on_step(label, j, k))

    aligned = align(s, o)
    debris = {k: float(residual_scale(aligned, [p])[0]) for k, p in prims.items()}
    refused = {k for k, r in debris.items() if r < DEBRIS_RATIO}

    # ---- 1
    expression, _ = log_normalise(x)
    universe = gene_universe(x, min_cells)
    sets = draw_gene_sets(universe, genes_per_set, n_sets, seed=(seed, _SETS))
    control = score_gene_sets(expression, sets)
    conditions: Dict[str, List[np.ndarray]] = {k: [p] for k, p in prims.items()}
    if len(prims) > 1:
        conditions["JOINT"] = list(prims.values())
    rows: Dict[str, Any] = {}
    for i, (name, covs) in enumerate(conditions.items()):
        null = control_skill(control, o, covs, on_step=step(f"random sets, {name}"))
        row: Dict[str, Any] = {}
        if name in refused or (name == "JOINT" and refused):
            row.update(conditional_skill=None, refused="the score is a rank-preserving function of "
                       + (name if name != "JOINT" else " and ".join(sorted(refused)))
                       + ", so its conditional skill is zero by construction", percentile=None, exceeds_p975=False,
                       controls=int(n_sets), control_p975=float(np.quantile(null, 0.975)))
        else:
            value = conditional_skill(s, o, covs)
            row.update(conditional_skill=value, **place_among_controls(value, null))
        if name != "JOINT":
            p = covs[0]
            row["spearman_with_score"] = _rho(s, p)
            if row["conditional_skill"] is not None:
                fl = permutation_floors(s, o, p, n_draws=n_draws, strata_seed=(seed, _FLOOR_STRATA, i),
                                        seed=(seed, _ROW_FLOOR, i))
                row["permutation_floor"], row["clears_permutation_floor"] = fl, bool(row["conditional_skill"] > fl)
            if floor_sets:
                k = min(floor_sets, n_sets)
                fl = permutation_floors(control[:, :k], o, p, n_draws=n_draws, strata_seed=(seed, _FLOOR_STRATA, i),
                                        seed=(seed, _FLOOR_DRAWS, i), on_step=step(f"floors of random sets, {name}"))
                row["random_sets_above_their_floor"] = {"sets": k, "share": float(np.mean(null[:k] > fl))}
        rows[name] = row
    out: Dict[str, Any] = {
        "n": n, "genes": int(x.shape[1]), "primitives": list(prims),
        "spearman_score_with_ordinal": _rho(s, o),
        "random_gene_sets": {"ran": True, "sets": n_sets, "genes_per_set": genes_per_set,
                             "universe": int(len(universe)), "min_cells": min_cells, "by_primitive": rows}}

    # ---- 2
    unit: Dict[str, Any] = {"ran": False}
    if sample is None:
        unit["reason"] = "no sample label was given, so the cells were the only unit"
    else:
        unit.update(ran=True, alpha=ALPHA, batches_given=batch is not None, by_primitive={})
        for i, (name, p) in enumerate(prims.items()):
            if name in refused:
                unit["by_primitive"][name] = {"refused": rows[name]["refused"], "supported": False}
                continue
            r = stratum_residual(s, o, p, seed=(seed, _SAMPLE_STRATA, i))
            try:
                t = sample_trend_test(r, sample, o, batch, n_perm=n_perm, seed=(seed, _SAMPLE_PERM, i))
            except ValueError as e:
                unit = {"ran": False, "reason": str(e)}
                break
            cs = rows[name]["conditional_skill"]
            t["supported"] = bool(t["p_two_sided"] < ALPHA and np.sign(t["S"]) == np.sign(cs))
            unit["by_primitive"][name] = t
            if on_step is not None:
                on_step("sample test", i + 1, len(prims))
    out["sample_level"] = unit

    # ---- 3
    lib = _library_size(x)
    genes = detected_genes(x)
    dep: Dict[str, Any] = {"depth": int(depth), "cells_at_depth": int((lib >= depth).sum()),
                           "spearman_library_size_with_ordinal": _rho(lib, o)}
    if dep["cells_at_depth"] < 3 or len(np.unique(o[lib >= depth])) < 2:
        dep.update(ran=False, reason=f"{dep['cells_at_depth']} cells hold {depth:,} counts, too few to order by stage; "
                                     "choose a smaller depth")
    else:
        keep, xt = thin_counts(x, depth, seed=(seed, _THIN, depth))
        gt, ok = detected_genes(xt), o[keep]
        dep["detected_genes"] = {"raw": _rho(genes, o), "raw_on_kept_cells": _rho(genes[keep], ok), "equal_depth": _rho(gt, ok)}
        new = None if rescore is None else rescore(keep, xt)
        dep["score_recomputed"] = new is not None
        if new is None:
            dep.update(ran=False, reason="the score was not recomputed on the thinned counts, and a stored score keeps the depth "
                                         "it was computed at")
        else:
            st = np.asarray(new, dtype=np.float64)
            if st.shape != (len(keep),) or not np.all(np.isfinite(st)):
                raise ValueError(f"the recomputed score must hold one finite value for each of the {len(keep):,} cells that "
                                 f"reach {depth:,} counts; it holds {st.shape}")
            flat = [what for what, v in (("score", s[keep]), ("recomputed score", st)) if v.min() == v.max()]
            if flat:
                dep.update(ran=False, reason=f"the {flat[0]} is the same in every cell that reaches {depth:,} counts, so it has no "
                                             "direction there")
                out["equal_depth"] = dep
                return out
            dep["score"] = {"raw": _rho(s, o), "raw_on_kept_cells": _rho(s[keep], ok), "equal_depth": _rho(st, ok)}
            dep["ran"] = True
            full, kept, thin = (np.sign(dep["score"][k]) for k in ("raw", "raw_on_kept_cells", "equal_depth"))
            dep["score_changes_direction"] = bool(kept != thin)
            dep["dropped_cells_change_direction"] = bool(full != kept)
            ratio = float(residual_scale(align(st, ok), [gt])[0])
            if ratio < DEBRIS_RATIO:
                dep["refused"] = "the recomputed score is a rank-preserving function of the gene count at this depth"
            else:
                dep["conditional_skill_on_gene_count"] = conditional_skill(st, ok, [gt])
                dep["permutation_floor"] = permutation_floors(st, ok, gt, n_draws=n_draws, strata_seed=(seed, _FLOOR_STRATA, 99),
                                                              seed=(seed, _ROW_FLOOR, 99))
                dep["clears_permutation_floor"] = bool(dep["conditional_skill_on_gene_count"] > dep["permutation_floor"])
    out["equal_depth"] = dep
    return out
