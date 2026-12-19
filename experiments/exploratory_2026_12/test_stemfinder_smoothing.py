"""
Tests of stemfinder_smoothing.py on small made-up data. No data set and no label is opened.

    python3 -m pytest experiments/exploratory_2026_12/test_stemfinder_smoothing.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stemfinder_smoothing as s  # noqa: E402  (before numpy: it sets one BLAS thread)
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402


def made_up(cells=60, genes=40, k=7, seed=1):
    """Counts, positions in space and the dense neighbour lists found by sorting every distance."""
    rng = np.random.default_rng(seed)
    x = sp.csr_matrix(rng.poisson(rng.gamma(1, 1.5, genes), (cells, genes)).astype(np.float32))
    p = rng.normal(size=(cells, 3)).astype(np.float32)
    near = [sorted(np.argsort(((p - v) ** 2).sum(axis=1))[:k]) for v in p]
    return x, p, near


def test_the_graph_holds_the_nearest_cells_and_the_cell_itself():
    _, p, near = made_up()
    g = s.neighbours(p, 7, step=13)
    assert g.indices.reshape(-1, 7).tolist() == near and all(i in row for i, row in enumerate(near))


def test_averaging_is_the_plain_mean_over_the_neighbours():
    x, p, near = made_up()
    g, v = s.neighbours(p, 7), x.toarray()
    want = np.array([v[row].mean(axis=0) for row in near])
    assert np.allclose(s.averaged(g, v), want, atol=1e-5) and np.allclose(s.averaged(g, v[:, 0]), want[:, 0], atol=1e-5)
    assert np.allclose(s.averaged(g[:30][:, :30].tocsr(), np.ones(30, np.float32)), 1)        # a cut graph divides by what is left


def test_the_formula_on_sets_is_stemfinder_gene_by_gene():
    x, p, near = made_up()
    g, sets = s.neighbours(p, 7), np.array([[0, 5, 9, 11], [3, 3, 20, 39], [8, 1, 0, 30]])     # gene 3 is listed twice
    v = x.toarray()
    r = np.zeros((len(v), len(sets)))
    for i, row in enumerate(near):
        for j, genes in enumerate(sets):
            for q in (np.mean([v[n, gene] > v[:, gene].mean() for n in row if n != i]) for gene in genes):
                r[i, j] += q * (1 - q)
    want, got = 1 - r / r.max(axis=0), s.formula_on_sets(g, x.tocsc(), sets)
    assert np.allclose(got, want, atol=1e-5)
    assert np.allclose(s.stemfinder(g, s.above_mean(x, sets[1])), want[:, 1], atol=1e-5)


def test_normalising_leaves_unusable_genes_out_of_the_library():
    x, _, _ = made_up()
    v, usable = x.toarray().astype(float), np.arange(40) > 3
    s.log_normalise(x, usable, rows=11)
    assert np.allclose(x.toarray(), np.log1p(v * 1e4 / v[:, usable].sum(axis=1, keepdims=True)), atol=1e-5)


def test_variable_genes_and_components():
    rng = np.random.default_rng(2)
    level = np.geomspace(0.5, 20, 120)
    v = rng.poisson(level, (400, 120)).astype(np.float32)
    v[:200, 60] += 40                                                                         # one gene far above the trend
    x = sp.csr_matrix(v)
    assert s.variable_genes(x, np.ones(120, bool), top=5, step=999)[0] == 60
    assert 60 not in s.variable_genes(x, np.arange(120) != 60, top=50)
    p, sd = s.components(x, np.arange(40, 80), n_pc=3)
    z = (v[:, 40:80] - v[:, 40:80].mean(axis=0)) / v[:, 40:80].std(axis=0, ddof=1)
    assert np.allclose(sd, np.linalg.svd(z, compute_uv=False)[:3] / np.sqrt(399), atol=1e-4) and np.allclose(p.std(axis=0, ddof=1), sd, atol=1e-4)
    assert s.elbow(np.array([10, 6, 3, 1, 0.9, 0.8, 0.7])) == 4


def test_counting_the_wilson_interval_and_the_boundary():
    sets = np.arange(1000) / 1000
    r = s.c.against(0.983, sets)
    assert r["at_or_above_the_score"] == 17 and np.allclose(r["wilson95"], [0.0106, 0.0271], atol=1e-4)
    assert r["exceeds"] and r["label"] == "at the boundary"
    r = s.c.against(0.864, sets)
    assert r["at_or_above_the_score"] == 136 and not r["exceeds"] and r["label"] is None


def test_sets_that_pass_over_samples():
    rng = np.random.default_rng(3)
    sample = np.repeat(np.arange(24), 30)
    stage, batch, p = (sample // 2).astype(float), sample % 2, rng.normal(size=720)
    sets = np.column_stack([stage + rng.normal(size=720), rng.normal(size=720)])
    _, skill = s.among(stage, sets, {"p": [p]}, stage, "made up")
    strata = s.strata_1d(p, 25, np.random.default_rng(0))
    got = s.over_samples(sets, skill["p"], p, stage, sample, batch, strata, (1, 2))
    assert got == {"sets": 2, "supported": 1, "pass": 1}


def test_the_committed_result_says_that_it_is_not_registered_and_names_no_absolute_path():
    text = (HERE / "results" / "stemfinder_smoothing.json").read_text()
    d = json.loads(text)
    assert d["registered"] is False and "after the registered result" in d["status"] and "NOT REGISTERED" in s.__doc__
    home = "/Us" + "ers/"                                         # in two parts: tests/test_estimator.py bans the whole word from source files
    assert home not in text and "/Volumes/" not in text and not any(k.startswith(("/", "..")) for k in d["read"])


def test_the_committed_result_lists_every_data_file_the_script_opens():
    read = set(json.loads((HERE / "results" / "stemfinder_smoothing.json").read_text())["read"])
    deposit, work, sprint = "data/deposit/ownbaseline-data-v1/datasets/GSE106474", "data/scratch/specificity/GSE106474", "data/scratch/sprint12/equal_depth"
    assert read == {f"{deposit}/cells.csv.gz", f"{deposit}/features.tsv.gz", f"{work}_counts_csr.npz", f"{work}_signatures.npz", f"{work}_thinned.npz",
                    *(f"{sprint}_scores_2/{f}.npz" for f in ("GSE106474_stemfinder", "GSE106474_origins", "GSE113074_origins")),
                    *(f"{sprint}_controls/GSE106474_{arm}.npz" for arm in ("thinned", "raw")),
                    *(f"data/runs/w5_new_rows/src/stemfinder/data/{f}_genes_human.rda" for f in ("s", "g2m"))}
