#!/usr/bin/env python3
"""The CytoTRACE port against the authors' R function on the same cells. See PLAN.md.

  python3 compare.py prepare <folder>     write the 30 chunks of raw counts
  python3 compare.py compare <folder>     read R's output, run the port and the transcription, write results/compare.json
"""
import json, sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.optimize import nnls
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO), str(REPO / "experiments"), str(REPO / "experiments" / "specificity"), str(REPO / "scores")]
CHUNKS, CELLS, SEED = 5, 1000, 20261220


def names():
    from sprint12_common import GEOS
    return [(g, k) for g in GEOS for k in range(CHUNKS)]


def prepare(out):
    from sprint12_common import GEOS, counts
    out.mkdir(parents=True, exist_ok=True)
    for s, geo in enumerate(GEOS):
        x, genes = counts(geo)
        genes = [str(g) for g in genes if str(g)][:x.shape[1]]
        seen, unique = {}, []
        for g in genes:                                       # R selects genes by name, so names have to be unique
            seen[g] = seen.get(g, 0) + 1
            unique.append(g if seen[g] == 1 else f"{g}.{seen[g] - 1}")
        assert len(unique) == x.shape[1]
        pick = np.random.default_rng(SEED + s).permutation(x.shape[0])[:CHUNKS * CELLS].reshape(CHUNKS, CELLS)
        for k, idx in enumerate(pick):
            m = x[idx].astype(np.float64).tocsr()
            m.sort_indices()
            f = out / f"{geo}_{k}"
            np.array([m.shape[1], m.shape[0], m.nnz], np.int32).tofile(f"{f}.dim")
            m.indices.astype(np.int32).tofile(f"{f}.i")       # cells are the rows here and the columns in R
            m.indptr.astype(np.int32).tofile(f"{f}.p")
            m.data.tofile(f"{f}.x")
            Path(f"{f}.genes").write_text("\n".join(unique) + "\n")
            sp.save_npz(f"{f}.npz", m)
        print(geo, x.shape, "ERCC names:", sum("ERCC-" in g for g in unique), "repeated names:", len(genes) - len(set(genes)), flush=True)


def most_variable(a, top=1000):
    """mvg() of the R function. a: cells by genes, dense."""
    keep = np.flatnonzero((a > 0).sum(0) >= 0.05 * a.shape[0])
    b = a[:, keep]
    disp = b.var(0, ddof=1) / b.mean(0)
    return keep[disp >= np.sort(disp)[-top:][0]]


def transition(a):
    """similarity_matrix_cleaned(fastCor(.)) of the R function, double precision."""
    z = a - a.mean(1, keepdims=True)
    z /= np.sqrt((z * z).sum(1, keepdims=True))
    d = z @ z.T
    cut = d.mean()
    np.fill_diagonal(d, 0)
    d[(d < 0) | (d <= cut)] = 0
    s = d.sum(1, keepdims=True)
    return np.divide(d, s, out=np.zeros_like(d), where=s > 0)


def smooth(d, score, alpha=0.9):
    fit = d @ nnls(d, score, maxiter=30 * d.shape[1])[0]
    v = fit.copy()
    for _ in range(10000):
        w = alpha * (d @ v) + (1 - alpha) * fit
        step, v = np.abs(w - v).mean(), w
        if step <= 1e-6:
            break
    return v


def without_spikes(x, genes):
    """R drops every gene whose name holds "ERCC-" before it normalizes. The genes that stay, and their columns."""
    keep = np.array(["ERCC-" not in g for g in genes])
    return x[:, np.flatnonzero(keep)], np.asarray(genes)[keep]


def r_steps(x, chunks, census=True, log_mean=True, rank_in_chunk=True):
    """The R function on sparse raw counts (cells by genes), with the cells split as `chunks` says.

    The three switches put one step back to what the port does: no rescaling to the number of detected genes,
    the exponential of the mean logarithm, one rank over all cells.
    """
    x = x.tocsr().astype(np.float64)
    lib = np.asarray(x.sum(1)).ravel()
    n_genes = np.diff(x.indptr).astype(float) if (x.data > 0).all() else np.asarray((x > 0).sum(1)).ravel().astype(float)
    assert (n_genes > 10).all(), "R would drop these cells"
    scale = n_genes / lib if census else np.median(lib) / lib
    a = x.copy()
    a.data = np.log2(x.data * np.repeat(scale, np.diff(x.indptr)) + 1)
    n = a.shape[0]
    sx, sxx, sxy = np.asarray(a.sum(0)).ravel(), np.asarray(a.multiply(a).sum(0)).ravel(), a.T @ n_genes
    den = np.sqrt(np.maximum(n * sxx - sx ** 2, 0) * (n * (n_genes ** 2).sum() - n_genes.sum() ** 2))
    r = np.divide(n * sxy - sx * n_genes.sum(), den, out=np.full(len(den), -np.inf), where=den > 0)
    top = np.argsort(r, kind="stable")[-200:]
    gcs = np.asarray(a[:, top].mean(1)).ravel()
    if not log_mean:
        gcs = np.exp(gcs * np.log(2))
    out, plain = np.empty(n), np.empty(n)
    for idx in chunks:
        b = a[idx].toarray()
        v = smooth(transition(b[:, most_variable(b)]), gcs[idx])
        plain[idx], out[idx] = v, rankdata(v)
    return {"score": out if rank_in_chunk else plain, "gcs": gcs, "top": top}


def one_chunk(job):
    folder, geo, k = job
    from cytotrace_full import cytotrace_v1_full
    rho = lambda a, b: float(spearmanr(a, b).statistic)
    f = folder / f"{geo}_{k}"
    x = sp.load_npz(f"{f}.npz")
    t = np.genfromtxt(f"{f}.r.csv", delimiter=",", names=True)
    assert len(t) == x.shape[0] and np.isfinite(t["cytotrace"]).all(), f"{f}: R dropped cells"
    genes = np.array(Path(f"{f}.genes").read_text().split("\n")[:-1])
    one = [np.arange(x.shape[0])]
    port = cytotrace_v1_full(SimpleNamespace(X=x.toarray(), layers={}))
    row = {"series": geo, "chunk": k, "port": rho(port["ct_v1"], t["cytotrace"]), "port_gcs": rho(port["gcs"], t["gcs"]),
           "gene_count_equal": bool(np.array_equal(port["gene_counts"], t["counts"]))}
    y, kept = without_spikes(x, genes)
    row["port_without_spikes"] = rho(cytotrace_v1_full(SimpleNamespace(X=y.toarray(), layers={}))["ct_v1"], t["cytotrace"])
    for name, kw in {"transcription": {}, "without_census": {"census": False}, "exponential_mean": {"log_mean": False},
                     "both": {"census": False, "log_mean": False}}.items():
        s = r_steps(y, one, **kw)
        row[name] = rho(s["score"], t["cytotrace"])
        if not kw:
            row["transcription_gcs"] = rho(s["gcs"], t["gcs"])
            row["same_signature_genes"] = len(set(kept[s["top"]]) & set(Path(f"{f}.r.genes").read_text().split()))
    row["port_vs_both"] = rho(port["ct_v1"], r_steps(x, one, census=False, log_mean=False)["score"])
    print(" ".join(f"{a}={b:.5f}" if isinstance(b, float) else f"{a}={b}" for a, b in row.items()), flush=True)
    return row


def compare(folder):
    from multiprocessing import get_context
    with get_context("spawn").Pool(4) as pool:              # one thread each; the order of the rows is kept
        rows = pool.map(one_chunk, [(folder, g, k) for g, k in names()], chunksize=1)
    low = {c: min(r[c] for r in rows) for c in ("port", "port_without_spikes", "port_gcs", "transcription", "transcription_gcs", "without_census", "exponential_mean", "both", "port_vs_both")}
    out = {"plan": "PLAN.md", "line": 0.99, "passes": low["port"] >= 0.99, "transcription_faithful": low["transcription"] >= 0.9999,
           "lowest": low, "median": {c: float(np.median([r[c] for r in rows])) for c in low}, "rows": rows}
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "compare.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("passes", "transcription_faithful", "lowest", "median")}, indent=1))


if __name__ == "__main__":
    {"prepare": prepare, "compare": compare}[sys.argv[1]](Path(sys.argv[2]).resolve())
