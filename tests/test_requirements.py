"""
Tests of own_baseline.requirements: the three requirements as library functions.

The registered numbers were computed by the scripts of experiments/specificity. The first
group calls script and library with the same key on the same small data and asks for the
same bits, so the promise that the library returns the registered numbers is checked in CI,
where the deposit is absent. experiments/specificity/library_check.py checks it on
GSE106474 against the stored files. The second group tests the functions against answers
known in advance.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "specificity"))

import analyse  # noqa: E402
import breadth_analyse  # noqa: E402
import common  # noqa: E402
import controls  # noqa: E402
import stats  # noqa: E402

from own_baseline import example, potency_metrics  # noqa: E402
from own_baseline import requirements as rq  # noqa: E402
from own_baseline.conditional_null import strata_1d  # noqa: E402

SEED = 20261219


def _counts(cells=400, genes=300, seed=SEED):
    rng = np.random.default_rng(seed)
    return sp.csr_matrix(rng.poisson(np.exp(rng.normal(0.2, 1.0, genes)), size=(cells, genes)).astype(np.float32))


def _cells(n, seed=SEED + 1):
    rng = np.random.default_rng(seed)
    p = rng.standard_normal(n)
    o = np.clip(np.round(4 + 1.5 * p + rng.standard_normal(n)), 1, 7)
    return p, o, p + 0.4 * o + rng.standard_normal(n)


def _refuses(call, *words):
    try:
        call()
    except ValueError as e:
        for w in words:
            assert w in str(e), f"{w!r} is not in {e}"
        return
    raise AssertionError("nothing was raised")


# ------------------------------------------- the library against the registered scripts

def test_the_seed_is_the_registered_one():
    assert rq.SEED == common.SEED
    assert rq.rng_for((common.SEED, 4, 2), 7).random() == common.rng_for(4, 2, 7).random()


def test_gene_sets_and_their_scores_are_those_of_the_registered_script():
    x = _counts()
    xn, target = common.lognorm(x)
    mine, size = rq.log_normalise(x)
    assert size == target and np.array_equal(mine.toarray(), xn.toarray())
    universe = np.flatnonzero(np.asarray((x > 0).sum(axis=0)).ravel() >= controls.MIN_CELLS)
    assert np.array_equal(rq.gene_universe(x), universe)
    scores, sets = controls.gene_set_scores(xn, universe, 20, 30, (1, 0, 20))
    drawn = rq.draw_gene_sets(universe, 20, 30, seed=(rq.SEED, 1, 0, 20))
    assert np.array_equal(drawn, sets)
    assert np.array_equal(rq.score_gene_sets(mine, drawn), scores)


def test_conditional_skill_of_the_controls_is_that_of_the_registered_script():
    p, o, _ = _cells(400)
    block = np.random.default_rng(SEED).normal(size=(400, 6)).astype(np.float32) + (0.3 * o)[:, None].astype(np.float32)
    cs, _, _ = analyse.cs_block((block, [p, p ** 2 + o], o, False))
    got = rq.control_skill(block, o, [p, p ** 2 + o])
    assert np.array_equal(got, cs)
    place = rq.place_among_controls(got[0], got)
    assert place["percentile"] == analyse.percentile(cs[0], cs)
    assert place["control_p975"] == np.quantile(cs, 0.975)


def test_permutation_floors_are_those_of_the_registered_script():
    p, o, s = _cells(500)
    block = np.column_stack([s, s ** 2, p + o, -s]).astype(np.float32)
    labels = strata_1d(p, 25, common.rng_for(5, 3, 1))
    ref = np.concatenate([analyse.perm_floor_block((block[:, sl], p, o, labels, (6, 3, 1, sl.start), 15))
                          for sl in analyse.chunks(4, 2)])
    got = rq.permutation_floors(block, o, p, n_draws=15, cells_per_stratum=25, strata_seed=(rq.SEED, 5, 3, 1),
                                seed=(rq.SEED, 6, 3, 1))
    assert np.array_equal(got, ref)
    # a single row was keyed (14, series, row, 0, draw)
    row = analyse.perm_floor_block((s[:, None], p, o, labels, (14, 3, 1), 15))[0]
    assert rq.permutation_floors(s, o, p, n_draws=15, cells_per_stratum=25, strata_seed=(rq.SEED, 5, 3, 1),
                                 seed=(rq.SEED, 14, 3, 1, 0)) == row


def test_the_sample_test_is_that_of_both_registered_scripts():
    rng = np.random.default_rng(SEED + 2)
    stage_of = np.array([1, 2, 3, 4, 5, 1, 2, 3, 4, 5, 2, 4], dtype=float)
    batch_of = np.array(list("aaaaabbbbbcc"))
    sample = np.repeat(np.arange(12), [30] * 10 + [4, 30])          # one sample is too small to be read
    o, batch = stage_of[sample], batch_of[sample]
    p, s = rng.standard_normal(len(o)), 0.2 * o + rng.standard_normal(len(o))
    labels = strata_1d(p, 25, common.rng_for(7, 0, 0, 1))
    r = stats.residual(s, [p], o, labels, "stratum_mean")
    assert np.array_equal(rq.stratum_residual(s, o, p, cells_per_stratum=25, seed=(rq.SEED, 7, 0, 0, 1)), r)
    first = stats.sample_level_test(r, sample, o, batch, n_perm=3000, rng=common.rng_for(8, 0, 0, 1))
    second = breadth_analyse.sample_trend_test(r, sample, o, batch, n_perm=3000, rng=common.rng_for(8, 0, 0, 1))
    got = rq.sample_trend_test(r, sample, o, batch, n_perm=3000, seed=(rq.SEED, 8, 0, 0, 1))
    assert got["samples_dropped"] == 1
    for ref in (first, second):
        assert {k: got[k] for k in ref} == ref


def test_thinning_is_that_of_the_registered_script():
    x = _counts()
    keep, xt = controls.thin_counts(x, 300, (4, 1, 300))
    kept, got = rq.thin_counts(x, 300, seed=(rq.SEED, 4, 1, 300))
    assert np.array_equal(kept, keep) and np.array_equal(got.toarray(), xt.toarray())


# --------------------------------------------------------- answers known in advance

def test_sparse_primitives_equal_the_dense_ones_of_potency_metrics():
    x = _counts(60, 120)
    view = SimpleNamespace(X=x)
    assert np.allclose(rq.shannon_entropy(x), potency_metrics.stemid_entropy(view), atol=1e-12)
    cols, deg = np.arange(0, 120, 3), np.random.default_rng(1).integers(1, 90, 40)
    got = rq.degree_correlation(rq.log_normalise(x)[0][:, cols], deg)
    assert np.allclose(got, potency_metrics.ccat(view, cols, deg), atol=1e-12)


def test_thinning_reads_the_same_counts_whatever_the_storage():
    x = _counts(50, 80)
    doubled = sp.coo_matrix(x)                       # every entry split in two stored parts, and a stored zero
    parts = sp.coo_matrix((np.concatenate([doubled.data - 1, np.ones(doubled.nnz), [0.0]]),
                           (np.concatenate([doubled.row, doubled.row, [0]]), np.concatenate([doubled.col, doubled.col, [0]]))), shape=x.shape)
    a, b = rq.thin_counts(x, 60, seed=3), rq.thin_counts(parts, 60, seed=3)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1].toarray(), b[1].toarray())
    assert np.all(np.asarray(a[1].sum(axis=1)).ravel() == 60)
    assert np.all(a[1].toarray() <= x.toarray()[a[0]])


def test_values_that_are_not_counts_are_refused():
    x = _counts(20, 30)
    _refuses(lambda: rq.thin_counts(rq.log_normalise(x)[0], 5), "raw integer counts")
    _refuses(lambda: rq.as_counts(-x), "raw integer counts")
    _refuses(lambda: rq.thin_counts(x, 10 ** 6), "no cell holds 1,000,000 counts")
    _refuses(lambda: rq.draw_gene_sets(np.arange(30), 200), "30 detected genes")


def test_the_sample_test_refuses_labels_that_are_not_properties_of_the_sample():
    r, sample = np.arange(40.0), np.repeat(np.arange(4), 10)
    _refuses(lambda: rq.sample_trend_test(r, sample, np.tile([1.0, 2.0], 20)), "more than one stage")
    _refuses(lambda: rq.sample_trend_test(r, sample, sample.astype(float), np.tile([0, 1], 20)), "more than one batch")
    _refuses(lambda: rq.sample_trend_test(r, sample, sample.astype(float), sample), "no stage label to permute")


def test_arrangements_count_the_distinct_stage_assignments():
    stage_of, batch_of = np.array([1, 1, 2, 3, 1, 2, 2.0]), np.array([0, 0, 0, 0, 1, 1, 1])
    sample = np.repeat(np.arange(7), 6)
    t = rq.sample_trend_test(np.random.default_rng(0).random(42), sample, stage_of[sample], batch_of[sample], n_perm=50)
    brute = len(set(itertools.permutations(stage_of[:4]))) * len(set(itertools.permutations(stage_of[4:])))
    assert t["arrangements"] == brute == 36


def _run(score, **kw):
    d = example.make_series()
    x = rq.as_counts(d["counts"])
    data = SimpleNamespace(X=x, var_names=d["genes"])
    prims = {"gene_count": rq.detected_genes(x), "Shannon_H": rq.shannon_entropy(x)}
    opts = dict(sample=d["embryo"], batch=d["batch"], n_sets=60, n_draws=40, n_perm=2000,
                rescore=lambda keep, xt: score(SimpleNamespace(X=xt, var_names=d["genes"])))
    opts.update(kw)
    return rq.run_requirements(x, score(data), d["stage"], prims, **opts)


def test_the_example_separates_its_two_scores():
    good, bad = _run(example.potency), _run(example.diversity)
    rows = good["random_gene_sets"]["by_primitive"]
    assert all(r["exceeds_p975"] for r in rows.values()) and "JOINT" in rows
    assert all(t["supported"] for t in good["sample_level"]["by_primitive"].values())
    assert good["equal_depth"]["ran"] and not good["equal_depth"]["score_changes_direction"]
    assert not bad["random_gene_sets"]["by_primitive"]["gene_count"]["exceeds_p975"]
    assert not bad["sample_level"]["by_primitive"]["gene_count"]["supported"]
    assert bad["equal_depth"]["score_changes_direction"]
    # the gene count itself runs with stage at raw depth and against it at equal depth
    genes = good["equal_depth"]["detected_genes"]
    assert genes["raw"] > 0.1 and genes["equal_depth"] < -0.5


def test_the_smallest_exact_p_is_two_over_the_arrangements():
    for stages in ([1, 2, 3, 4], [1, 1, 2, 2, 3], [1, 1, 1, 2, 2, 2]):          # 24, 30 and 20 assignments, a perfect trend in each
        sample = np.repeat(np.arange(len(stages)), 10)
        t = rq.sample_trend_test(sample.astype(float), sample, np.array(stages, dtype=float)[sample], n_perm=20_000)
        assert t["tau"] == 1.0
        assert abs(t["p_two_sided"] - 2 / t["arrangements"]) < 0.01
        assert t["p_two_sided"] > 1.5 / t["arrangements"]


def shallow_cells_against_the_trend():
    """Counts, stage and a score that thinning leaves alone; its trend on all cells is made by the cells below 1,000 counts."""
    rng = np.random.default_rng(SEED + 3)
    stage = np.repeat(np.arange(1.0, 7.0), 60)
    deep = np.tile([True, False, False], 120)
    x = np.stack([rng.multinomial(3000 if d else 600, q) for d, q in zip(deep, rng.dirichlet(np.full(300, 0.6), 360))])
    return x, stage, np.where(deep, stage, -12 * stage) + rng.normal(0, 0.3, 360), deep


def test_a_sign_changed_by_the_cells_left_out_is_not_put_down_to_depth():
    x, stage, score, deep = shallow_cells_against_the_trend()
    prims = {"gene_count": rq.detected_genes(x)}
    r = rq.run_requirements(x, score, stage, prims, rescore=lambda keep, xt: score[keep], n_sets=10, genes_per_set=20, n_draws=10)
    d = r["equal_depth"]
    assert d["cells_at_depth"] == deep.sum() == 120
    assert d["score"]["raw"] < -0.1 and d["score"]["raw_on_kept_cells"] == d["score"]["equal_depth"] > 0.9
    assert not d["score_changes_direction"] and d["dropped_cells_change_direction"]
    # and a score that thinning turns round is reported as changed, with the cells left out playing no part
    r = rq.run_requirements(x, stage + score / 100, stage, prims, rescore=lambda keep, xt: -stage[keep], n_sets=10, genes_per_set=20, n_draws=10)
    assert r["equal_depth"]["score_changes_direction"] and not r["equal_depth"]["dropped_cells_change_direction"]


def test_one_seed_gives_one_answer_and_another_seed_other_sets():
    a, b, c = _run(example.potency, floor_sets=3), _run(example.potency, floor_sets=3), _run(example.potency, seed=43)
    assert a == b
    key = ("random_gene_sets", "by_primitive", "gene_count", "control_median")
    pick = lambda r: r[key[0]][key[1]][key[2]][key[3]]  # noqa: E731
    assert pick(a) != pick(c)


def test_what_cannot_be_decided_is_said_and_not_filled_in():
    r = _run(example.potency, sample=None, batch=None, rescore=None)
    assert r["random_gene_sets"]["ran"]
    assert not r["sample_level"]["ran"] and "no sample label" in r["sample_level"]["reason"]
    assert not r["equal_depth"]["ran"] and "not recomputed" in r["equal_depth"]["reason"]
    assert "score" not in r["equal_depth"] and "detected_genes" in r["equal_depth"]


def test_a_score_in_rank_agreement_with_a_primitive_gets_no_value():
    r = _run(lambda d: np.sqrt(rq.detected_genes(d.X)))
    row = r["random_gene_sets"]["by_primitive"]["gene_count"]
    assert row["conditional_skill"] is None and not row["exceeds_p975"] and "zero by construction" in row["refused"]
    assert r["random_gene_sets"]["by_primitive"]["JOINT"]["conditional_skill"] is None
    assert "refused" in r["sample_level"]["by_primitive"]["gene_count"]
    assert "refused" in r["equal_depth"]


def test_a_score_without_an_order_gets_no_direction():
    r = _run(example.potency, rescore=lambda keep, xt: np.zeros(len(keep)))["equal_depth"]
    assert not r["ran"] and "the recomputed score is the same in every cell" in r["reason"]
    assert r["score_recomputed"] and "score" not in r and "score_changes_direction" not in r
    _refuses(lambda: _run(lambda d: np.ones(d.X.shape[0])), "the score is the same in every cell")


def test_a_value_that_is_not_finite_is_refused():
    d = example.make_series()
    x = rq.as_counts(d["counts"])
    s = example.potency(SimpleNamespace(X=x, var_names=d["genes"]))
    s[3] = np.nan
    _refuses(lambda: rq.run_requirements(x, s, d["stage"], {"gene_count": rq.detected_genes(x)}), "not finite")
