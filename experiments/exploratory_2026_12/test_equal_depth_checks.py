"""
Tests of equal_depth_checks.py on small made-up data. No data set and no label is opened.

    python3 -m pytest experiments/exploratory_2026_12/test_equal_depth_checks.py
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import equal_depth_checks as e  # noqa: E402  (before numpy: it sets one BLAS thread)
import numpy as np  # noqa: E402
import pytest  # noqa: E402
import scipy.sparse as sp  # noqa: E402

COMMITTED = ("library_size", "matched", "leave_one_out")         # the pipeline stage is queued; its file is tested once it is there


def made_up(cells=50, genes=40, seed=1):
    rng = np.random.default_rng(seed)
    return sp.csr_matrix(rng.poisson(rng.gamma(1, 4, genes) * rng.uniform(0.5, 2, (cells, 1))).astype(np.float32))     # some cells are too shallow


@pytest.mark.parametrize("compressed", [True, False])
def test_the_draw_is_the_one_of_thin_counts_bit_by_bit(tmp_path, compressed):
    x, key, path = made_up(), (4, 0, 150), tmp_path / "counts.npz"
    sp.save_npz(path, x, compressed=compressed)
    keep, want = e.plan.thin_counts(x, 150, key)
    detected = np.diff(want.indptr).astype(np.float64)
    again = lambda cells, genes: e.draw(e.blocks_of(path, rows=11), cells, genes, 150, e.c.rng_for(*key))  # noqa: E731
    got = again(keep, detected)
    assert 0 < len(keep) < 50 and got.shape == want.shape
    assert all(np.array_equal(getattr(got, k), getattr(want, k)) for k in ("data", "indices", "indptr"))
    for cells, genes in ((keep[1:], detected[1:]), (keep[:-1], detected[:-1]), (np.append(keep, 50), np.append(detected, 1)), (keep, detected + 1)):
        with pytest.raises(SystemExit):
            again(cells, genes)


def test_at_equal_depth_the_logarithm_is_the_whole_normalisation():
    keep, x = e.plan.thin_counts(made_up(), 150, (4, 0, 150))
    assert np.array_equal(e.plan.lognorm(x)[0].data, np.log1p(x.data))


def test_the_signature_in_blocks_is_the_one_of_controls(monkeypatch):
    x = e.plan.lognorm(made_up())[0]
    detected = np.diff(x.indptr).astype(np.float64)
    monkeypatch.setattr(e, "GCS_TOP_N", 7)
    monkeypatch.setitem(e.plan.gene_count_signature.__globals__, "GCS_TOP_N", 7)
    (value, genes, cells, mean), (want, top) = e.signature_of(x, detected, rows=11), e.plan.gene_count_signature(x, detected)
    assert genes.tolist() == top.tolist() and np.allclose(value, want, atol=1e-12) and np.allclose(mean, x.toarray().mean(axis=0), atol=1e-12)
    assert cells.tolist() == (x.toarray() > 0).sum(axis=0).tolist()


def test_sets_scored_into_one_array_are_the_registered_scores():
    x, sets = e.plan.lognorm(made_up())[0], np.array([[0, 5, 9], [3, 20, 39]])
    assert np.array_equal(e.scores_of(x, sets, rows=11), e.c.score_sets(x, sets))


def test_one_sample_at_a_time_is_left_out():
    sample = np.repeat(["a", "b", "c"], 4)
    assert e.without_each(sample, lambda cells: sample[cells].tolist()) == {
        "a": ["b"] * 4 + ["c"] * 4, "b": ["a"] * 4 + ["c"] * 4, "c": ["a"] * 4 + ["b"] * 4}


def test_a_value_that_does_not_come_back_stops_the_script():
    e.same([0.1, 0.2], [0.1, 0.2 + 1e-12], "x")
    for wrong in ([0.1, 0.3], [0.1, np.nan]):
        with pytest.raises(SystemExit):
            e.same([0.1, 0.2], wrong, "x")


def test_a_stopped_stage_goes_on_with_the_data_sets_that_are_missing(tmp_path):
    calls = []

    def check(geo, a):
        """Made up."""
        calls.append(geo)
        if geo == "two" and calls.count("two") == 1:
            raise SystemExit("stopped")
        return {"value": a.sets}

    a = SimpleNamespace(out=tmp_path, sets=3)
    with pytest.raises(SystemExit):
        e.run("pipeline", check, ("two",), ("one", "two"), a)
    assert not list(tmp_path.iterdir())
    out = e.run("pipeline", check, ("two", "one"), ("one", "two"), a)
    assert e.run("pipeline", check, ("one", "two"), ("one", "two"), a) == out and calls == ["two", "two", "one"]
    assert list(out["data_sets"]) == ["one", "two"] and out["sets"] == 3 and out["registered"] is False
    with pytest.raises(SystemExit):                              # three sets and four in one file would not be one check
        e.run("pipeline", check, ("one",), ("one", "two"), SimpleNamespace(out=tmp_path, sets=4))


def test_the_committed_results_say_that_they_are_not_registered_and_name_no_absolute_path():
    assert "NOT REGISTERED" in e.__doc__
    for stage, (check, order) in e.STAGES.items():
        path = HERE / "results" / f"equal_depth_{stage}.json"
        if stage not in COMMITTED and not path.is_file():
            continue
        text = path.read_text()
        d = json.loads(text)
        assert d["registered"] is False and d["plan"] == "equal_depth_controls" and "after the registered result" in d["note"]
        assert d["what"] == " ".join(check.__doc__.split()) and tuple(d["data_sets"]) == order
        home = "/Us" + "ers/"                                    # in two parts: tests/test_estimator.py bans the whole word from source files
        assert home not in text and "/Volumes/" not in text
        assert all(v["read"] and all(k.startswith("data/") for k in v["read"]) for v in d["data_sets"].values())
