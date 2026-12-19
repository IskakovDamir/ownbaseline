"""
cytotrace_full.py: CytoTRACE v1 (Gulati et al. 2020, Science, doi 10.1126/science.aax0249) in numpy.

The steps are those of the authors' R function, `CytoTRACE()` of version 0.3.3 (cytotrace.stanford.edu; the function is
the same in version 0.3.1 on GitHub). experiments/cytotrace_r_check compares the two on 30 chunks of 1,000 cells from six
data sets: the scores have the same order in every chunk.

Until 20 December 2026 this file held a port that missed the second step below and differed in the first, the third and the
last. It agreed with the R function at a Spearman of 0.80 to 0.97. It is kept, with its results, in
experiments/cytotrace_v1/cytotrace_full.py.

For cells by genes of raw counts:

  1. genes whose name holds "ERCC-" are dropped;
  2. counts are scaled so that a cell sums to the number of genes it expresses (the Census step), then log2(1 + value);
  3. the gene-count signature of a cell is its mean over the 200 genes most correlated with the number of expressed genes;
  4. in random chunks of about 1,000 cells: the 1,000 most variable genes (variance over mean, expressed in 5 percent of the
     cells) give a correlation matrix between cells; its diagonal, its negative entries and whatever is not above its mean
     are set to zero and its rows are scaled to one;
  5. the signature is regressed on that matrix with non-negative least squares, and the fit is diffused over it;
  6. cells are ranked inside their chunk, and the joined ranks are scaled to 0 to 1. A higher score means less differentiated.

The R function draws its chunks at random without a seed; here the split has the fixed seed the paper uses.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.optimize import nnls
from scipy.stats import rankdata

GCS_TOP_N = 200
MVG_TOP_N = 1000
MVG_MIN_EXPR_FRAC = 0.05
DIFF_ALPHA, DIFF_MAX_ITER, DIFF_TOL = 0.9, 10000, 1e-6
SUBSAMPLE_SIZE, SUBSAMPLE_SEED = 1000, 42
MIN_GENES = 10                      # R leaves out cells with 10 expressed genes or fewer


def census(x, genes=None):
    """
    Steps 1 and 2. Returns the log2 matrix (CSR, the columns of x) and the number of expressed genes per cell.
    With gene names, the counts of spike-ins are set to zero, which keeps the column numbers and drops them from every later step.
    """
    x = sp.csr_matrix(x)
    if genes is not None:
        spikes = np.array(["ERCC-" in str(g) for g in genes])
        if len(spikes) != x.shape[1]:
            raise ValueError(f"{len(spikes)} gene names for {x.shape[1]} columns")
        if spikes.any():
            x = x @ sp.diags((~spikes).astype(x.dtype), format="csr")
    if x.nnz and not (x.data > 0).all():
        x = x.copy()
        x.eliminate_zeros()
        if (x.data < 0).any():
            raise ValueError("raw counts are expected, and some are negative")
    expressed = np.diff(x.indptr).astype(np.float64)
    if (expressed <= MIN_GENES).any():
        raise ValueError(f"{int((expressed <= MIN_GENES).sum())} cells express {MIN_GENES} genes or fewer; the R function leaves them out")
    v = np.repeat(expressed / np.asarray(x.sum(axis=1, dtype=np.float64)).ravel(), np.diff(x.indptr))
    v *= x.data
    v += 1
    np.log2(v, out=v)
    return sp.csr_matrix((v, x.indices, x.indptr), shape=x.shape), expressed


def gene_count_signature(a, expressed, top_n=GCS_TOP_N):
    """Step 3, on the matrix of census(). Returns the signature per cell and the columns of its genes."""
    n, g = a.shape
    sx, sxx, sxy = np.bincount(a.indices, a.data, g), np.bincount(a.indices, a.data ** 2, g), a.T @ expressed
    spread = np.sqrt(np.maximum(n * sxx - sx ** 2, 0) * (n * (expressed ** 2).sum() - expressed.sum() ** 2))
    r = np.divide(n * sxy - sx * expressed.sum(), spread, out=np.full(g, -np.inf), where=spread > 0)
    top = np.argsort(r, kind="stable")[-top_n:]
    return gene_set_mean(a, [top])[:, 0], top


def gene_set_mean(a, sets):
    """The mean over each gene set, cells by sets: what takes the place of the signature in the paper's controls."""
    sets = [np.asarray(s) for s in sets]
    pick = sp.csc_matrix((np.concatenate([np.full(len(s), 1.0 / len(s)) for s in sets]), np.concatenate(sets),
                          np.cumsum([0] + [len(s) for s in sets])), shape=(a.shape[1], len(sets)))
    return (a @ pick).toarray()


def most_variable_genes(b, top_n=MVG_TOP_N, min_expr_frac=MVG_MIN_EXPR_FRAC):
    """The columns of the dense chunk b (cells by genes) whose variance over mean is among the top_n largest; ties at the line stay."""
    keep = np.flatnonzero((b > 0).sum(axis=0) >= min_expr_frac * b.shape[0])
    c = b[:, keep]
    disp = c.var(axis=0, ddof=1) / c.mean(axis=0)
    return keep[disp >= np.sort(disp)[-top_n:][0]]


def similarity_matrix_cleaned(b):
    """Pearson correlation between the cells (rows) of b, cut at its own mean, rows scaled to one."""
    z = b - b.mean(axis=1, keepdims=True)
    size = np.sqrt((z * z).sum(axis=1, keepdims=True))
    if (size == 0).any():
        raise ValueError("a cell expresses none of the most variable genes; the R function leaves it out")
    z /= size
    d = z @ z.T
    cut = d.mean()
    np.fill_diagonal(d, 0.0)
    d[(d < 0) | (d <= cut)] = 0.0
    s = d.sum(axis=1, keepdims=True)
    return np.divide(d, s, out=np.zeros_like(d), where=s > 0)


def nnls_regression(d, y, gram=None, tol=1e-10):
    """
    The fitted values of y on the columns of d with non-negative coefficients.

    Block principal pivoting (Portugal, Judice and Vicente 1994) on the normal equations, about ten times as fast here as
    the active-set solver of scipy. The fit of this convex problem is unique, and the solution is accepted only if it meets
    the optimality conditions on the residual; otherwise scipy solves it.
    """
    gram = d.T @ d if gram is None else gram
    c, n = d.T @ y, d.shape[1]
    scale = max(float(np.abs(c).max()), np.finfo(float).tiny)
    inside, x, w = np.zeros(n, bool), np.zeros(n), -c
    best, spare = n + 1, 3
    for _ in range(300):
        wrong = np.where(inside, x < -tol, w < -tol * scale)
        bad = int(wrong.sum())
        if bad == 0:
            break
        if bad < best:
            best, spare = bad, 3
        elif spare > 0:
            spare -= 1
        else:                                               # Murty's rule, which cannot cycle
            last = np.flatnonzero(wrong)[-1]
            wrong = np.zeros(n, bool)
            wrong[last] = True
        inside ^= wrong
        at, x = np.flatnonzero(inside), np.zeros(n)
        try:
            x[at] = np.linalg.solve(gram[np.ix_(at, at)], c[at])
        except np.linalg.LinAlgError:
            break
        w = gram @ x - c
        w[at] = 0.0
    x = np.maximum(x, 0.0)
    fit = d @ x
    pull = d.T @ (y - fit)
    if not (np.isfinite(fit).all() and pull.max() <= 1e-9 * scale and np.abs(pull[x > 0]).max(initial=0.0) <= 1e-9 * scale):
        fit = d @ nnls(d, y, maxiter=30 * n)[0]
    return fit


def diffusion_smooth(d, start, alpha=DIFF_ALPHA, max_iter=DIFF_MAX_ITER, tol=DIFF_TOL):
    """v <- alpha d v + (1 - alpha) start, until the mean absolute step is at most tol, for every column of start on its own."""
    one = start.ndim == 1
    start = start[:, None] if one else start
    v, going = start.copy(), np.arange(start.shape[1])
    for _ in range(max_iter):
        now = alpha * (d @ v[:, going]) + (1 - alpha) * start[:, going]
        step = np.abs(now - v[:, going]).mean(axis=0)
        v[:, going] = now
        going = going[step > tol]
        if not len(going):
            break
    return v[:, 0] if one else v


def chunks_of(n, size=SUBSAMPLE_SIZE, seed=SUBSAMPLE_SEED):
    """The cells of each chunk; their number is n / size, rounded, as in the R function."""
    return np.array_split(np.random.default_rng(seed).permutation(n), max(1, int(round(n / size))))


def smooth_chunk(job):
    """Steps 4 and 5 for one chunk and every column of its values."""
    idx, part, vals, mvg_top_n = job
    b = part.toarray()
    d = similarity_matrix_cleaned(b[:, most_variable_genes(b, mvg_top_n)])
    del b
    gram = d.T @ d
    return idx, diffusion_smooth(d, np.column_stack([nnls_regression(d, y, gram) for y in vals.T]))


def cytotrace_pipeline(a, vals, procs=1, tag=None, size=SUBSAMPLE_SIZE, mvg_top_n=MVG_TOP_N):
    """
    Steps 4 to 6 for each column of vals (cells by columns), on the matrix of census(). With the signature as the column
    this is CytoTRACE; with another gene set in its place it is that set smoothed as CytoTRACE is.
    """
    vals = vals[:, None] if vals.ndim == 1 else vals
    chunks, ranks = chunks_of(a.shape[0], size), np.full(vals.shape, np.nan)
    if procs > 1:
        from multiprocessing import get_context
        from threading import Semaphore
        room = Semaphore(2 * procs)                         # chunks in memory at one time

        def jobs():
            for i in chunks:
                room.acquire()
                yield i, a[i], vals[i], mvg_top_n
        with get_context("spawn").Pool(procs) as pool:
            for done, (idx, v) in enumerate(pool.imap_unordered(smooth_chunk, jobs(), chunksize=1), 1):
                room.release()
                ranks[idx] = rankdata(v, axis=0)
                if tag and done % 10 == 0:
                    print(f"  {tag}: chunk {done}/{len(chunks)}", flush=True)
    else:
        for i in chunks:
            idx, v = smooth_chunk((i, a[i], vals[i], mvg_top_n))
            ranks[idx] = rankdata(v, axis=0)
    low, high = ranks.min(axis=0), ranks.max(axis=0)
    return (ranks - low) / np.where(high > low, high - low, 1.0)


def cytotrace_v1(x, genes=None, procs=1, gcs_top_n=GCS_TOP_N, mvg_top_n=MVG_TOP_N, tag=None):
    """CytoTRACE of raw counts, cells by genes. Returns the score, the signature, the gene count and the signature's columns."""
    a, expressed = census(x, genes)
    gcs, top = gene_count_signature(a, expressed, gcs_top_n)
    return {"ct_v1": cytotrace_pipeline(a, gcs, procs, tag, mvg_top_n=mvg_top_n)[:, 0], "gcs": gcs, "gene_counts": expressed, "gcs_top_gene_idx": top}
