"""
scores/cytotrace_full.py on made-up counts. The comparison with the authors' R function is experiments/cytotrace_r_check; it
needs R and the data, so here the module is held against a plain dense transcription of the R code.

    python3 -m pytest tests/test_cytotrace.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import nnls
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scores"))
import cytotrace_full as m  # noqa: E402


def counts(cells=160, genes=700, seed=1):
    rng = np.random.default_rng(seed)
    return rng.poisson(rng.gamma(0.4, 3, genes) * rng.uniform(0.3, 2, (cells, 1))).astype(np.float64)


def as_in_r(x, top=200, variable=1000):
    """CytoTRACE() of the R package for one chunk, written with dense matrices and loops, genes by cells as there."""
    mat = x.T
    mat = mat[(mat > 0).any(1)]
    mat = np.log2(mat / mat.sum(0) * 1e6 + 1)
    n = (mat > 0).sum(0)
    xnl = 2 ** mat - 1
    mat2 = np.log2(xnl * n / xnl.sum(0) + 1)
    a = mat2[(mat2 > 0).sum(1) >= 0.05 * mat2.shape[1]]
    disp = a.var(1, ddof=1) / a.mean(1)
    d = np.corrcoef(a[disp >= np.sort(disp)[-variable:][0]].T)
    cut = d.mean()
    np.fill_diagonal(d, 0)
    d[d < 0] = 0
    d[d <= cut] = 0
    with np.errstate(invalid="ignore"):
        rows = d.sum(1, keepdims=True)
        d = np.where(rows == 0, 0, d / rows)
        r = np.array([np.corrcoef(g, n)[0, 1] for g in mat2])
    gcs = mat2[np.argsort(np.nan_to_num(r, nan=-2), kind="stable")[-top:]].mean(0)
    vals = d @ nnls(d, gcs)[0]
    v = vals
    for _ in range(10000):
        w = 0.9 * (d @ v) + 0.1 * vals
        step, v = np.abs(w - v).mean(), w
        if step <= 1e-6:
            break
    return rankdata(v), gcs, n


def test_the_steps_are_those_of_the_r_function():
    x = counts()
    r = m.cytotrace_v1(sp.csr_matrix(x))
    rank, gcs, n = as_in_r(x)
    assert np.array_equal(rankdata(r["ct_v1"]), rank) and np.allclose(r["gcs"], gcs, atol=1e-12) and np.array_equal(r["gene_counts"], n)
    assert r["ct_v1"].min() == 0 and r["ct_v1"].max() == 1


def test_the_census_step_makes_a_cell_sum_to_its_number_of_genes():
    a, expressed = m.census(counts())
    back = a.copy()
    back.data = 2 ** back.data - 1
    assert np.allclose(np.asarray(back.sum(1)).ravel(), expressed, rtol=1e-12)


def test_spike_ins_are_dropped_before_the_normalization():
    x = counts()
    names = [f"g{j}" for j in range(x.shape[1])]
    spiked = np.column_stack([x, counts(genes=20, seed=2) * 30])
    with_spikes = m.cytotrace_v1(spiked, names + [f"ERCC-{j:05d}" for j in range(20)])
    without = m.cytotrace_v1(x, names)
    assert np.array_equal(with_spikes["ct_v1"], without["ct_v1"]) and all(np.allclose(with_spikes[k], without[k], atol=1e-12) for k in without)
    assert not np.allclose(m.cytotrace_v1(spiked)["gcs"], without["gcs"])


def test_the_fast_regression_is_the_one_of_scipy():
    rng = np.random.default_rng(3)
    for k in range(20):
        d = m.similarity_matrix_cleaned(rng.gamma(1, 1, (60, 80)) + rng.gamma(1, 2, (1, 80)))
        y = rng.random(60) + (k % 3) * d @ rng.random(60)
        assert np.allclose(m.nnls_regression(d, y), d @ nnls(d, y, maxiter=6000)[0], atol=1e-10)


def test_columns_chunks_and_workers_change_nothing():
    a, expressed = m.census(counts(cells=330))
    vals = np.column_stack([m.gene_count_signature(a, expressed)[0], m.gene_set_mean(a, [np.arange(5, 60), np.arange(300, 420)])])
    whole = m.cytotrace_pipeline(a, vals, procs=1, size=100)
    assert np.array_equal(whole, m.cytotrace_pipeline(a, vals, procs=2, size=100))
    assert np.array_equal(whole[:, 1], m.cytotrace_pipeline(a, vals[:, 1], size=100)[:, 0])
    ranks = [np.sort(rankdata(whole[i, 0])) for i in m.chunks_of(330, 100)]
    assert [len(r) for r in ranks] == [110, 110, 110] and sum(whole[:, 0] == 1) == 3           # ranked inside each chunk


def test_a_set_mean_is_the_mean():
    a, _ = m.census(counts())
    sets = [np.array([3, 9, 11]), np.array([500])]
    assert np.allclose(m.gene_set_mean(a, sets), np.column_stack([a.toarray()[:, s].mean(1) for s in sets]), atol=1e-14)


def test_cells_that_r_leaves_out_are_refused():
    x = counts()
    x[4, 12:] = 0
    for bad in (x, -counts()):
        try:
            m.census(bad)
        except ValueError:
            continue
        raise AssertionError("accepted")


def test_the_committed_comparison_with_r():
    d = json.loads((REPO / "experiments" / "cytotrace_r_check" / "results" / "compare.json").read_text())
    assert len(d["rows"]) == 30 and d["lowest"]["corrected"] > 0.999999 and d["lowest"]["port"] < 0.99 and not d["passes"]
