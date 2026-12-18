"""
Tests of the code of the December 2026 plans on synthetic cells. No data set and no label is opened.

    python3 experiments/test_sprint12.py              # all, several minutes on a busy machine
    python3 experiments/test_sprint12.py floor lock   # those with one of the words in their name
"""
import importlib.util
import json
import subprocess
import sys
import tempfile
from argparse import Namespace
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "tests")]
import _harness  # noqa: E402
import sprint12_common as c  # noqa: E402
from analyse import perm_floor_block, summarise  # noqa: E402
from common import lognorm  # noqa: E402
from controls import cytotrace_pipeline, gene_count_signature, gene_set_scores, pcc_degree, thin_counts  # noqa: E402
from own_baseline.conditional_null import m_for, strata_1d  # noqa: E402
from stats import conditional_skill  # noqa: E402


def plan(name):
    spec = importlib.util.spec_from_file_location(name, HERE / name / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


floor, equal, matched = plan("floor_all_sets"), plan("equal_depth_controls"), plan("matched_controls")


def stops(text, f, *a, **kw):
    """f(*a, **kw) must end in a SystemExit that says text."""
    try:
        f(*a, **kw)
    except SystemExit as e:
        assert text in str(e), e
    else:
        raise AssertionError(f"no stop: {text}")


GENES = 4000


@lru_cache
def tmp():                                         # made on first use: the workers import this file too
    return tempfile.TemporaryDirectory(prefix="sprint12_test_")


def scratch():
    return Path(tempfile.mkdtemp(dir=tmp().name))


@lru_cache
def cells():
    """700 cells, 24 float32 controls that lean on a primitive and on a stage with ties."""
    rng = np.random.default_rng(1)
    p = np.round(rng.gamma(4, 200, 700))
    o = rng.integers(1, 8, 700).astype(float)
    sets = (0.002 * p[:, None] + 0.1 * o[:, None] + rng.standard_normal((700, 24))).astype(np.float32)
    return sets, p, o, strata_1d(p, 25, rng)


@lru_cache
def pool():
    return Pool(2)


def test_floors_in_blocks_are_the_floors_of_one_pass_over_the_same_slices():
    sets, p, o, labels = cells()
    key, draws = (6, 0, 1), 12
    whole = np.concatenate([perm_floor_block((sets[:, sl], p, o, labels, (*key, sl.start), draws)) for sl in c.chunks(24, 2)])
    at = scratch() / "f.npz"
    ckpt = c.Checkpoint(at, (24,))
    c.perm_floors(pool(), ckpt, sets, p, o, labels, key, draws, "new first", 14, 24)
    assert np.isnan(ckpt.v[:14]).all()
    again = c.Checkpoint(at, (24,))                # a new process would start here
    c.perm_floors(pool(), again, sets, p, o, labels, key, draws, "then the rest")
    assert np.array_equal(again.v, whole)
    # one call over a wider block has other streams: the pair is part of the procedure
    assert not np.array_equal(perm_floor_block((sets[:, :4], p, o, labels, (*key, 0), draws))[2:], whole[2:4])


def out_of_time(f, *a):
    try:
        f(*a)
    except c.OutOfTime:
        return True
    return False


def test_a_stop_keeps_the_finished_blocks_and_the_rerun_completes_them():
    sets, p, o, labels = cells()
    args = (sets, p, o, labels, (6, 0, 2), 12)
    over, at = datetime.now(timezone.utc) - timedelta(seconds=1), scratch() / "s.npz"
    ckpt = c.Checkpoint(at, (24,), over)
    assert out_of_time(c.perm_floors, pool(), ckpt, *args, "past the deadline") and np.isnan(ckpt.v).all()
    ckpt.v[:6] = 9.0                                              # blocks of an earlier call
    ckpt.save()
    soon = c.Checkpoint(at, (24,), datetime.now(timezone.utc) + timedelta(seconds=0.05))
    assert out_of_time(c.perm_floors, pool(), soon, *args, "the deadline falls inside")
    again = c.Checkpoint(at, (24,))
    assert (again.v[:6] == 9.0).all() and np.isnan(again.v).any()
    v = c.perm_floors(pool(), again, *args, "rest")
    assert (v[:6] == 9.0).all() and np.isfinite(v).all()
    late = c.Checkpoint(at, (24,), over)
    assert not out_of_time(c.perm_floors, pool(), late, *args, "nothing left")      # finished sets stay finished after the deadline


KILLED = """
import os, signal, sys, time
from multiprocessing import Pool
from pathlib import Path
sys.path.insert(0, {here!r})
import numpy as np
import sprint12_common as c

def job(k):
    if k == 5:
        os.kill(os.getpid(), signal.SIGKILL)
    time.sleep(0.05)
    return float(k)

if __name__ == "__main__":
    c.POLL = 1
    ckpt = c.Checkpoint(Path({out!r}), (20,))
    with Pool(2) as pool:
        if sys.argv[1] == "idle":                       # both workers die between two loops, one of them with the lock of the queue
            c.fill(pool, job, ckpt, [slice(0, 1)], iter([1]), "first")
            for w in list(pool._pool):
                w.kill()
            time.sleep(1)
        todo = c.chunks(20, 2)
        c.fill(pool, job, ckpt, todo, iter(range(10) if sys.argv[1] == "busy" else [0] * 10), "second")
"""


def test_a_killed_worker_ends_the_run_with_its_blocks_saved():
    for case in ("busy", "idle"):
        d = scratch()
        (d / "killed.py").write_text(KILLED.format(here=str(HERE), out=str(d / "k.npz")))
        r = subprocess.run([sys.executable, str(d / "killed.py"), case], capture_output=True, text=True, timeout=60)
        v = np.load(d / "k.npz")["v"]
        if case == "busy":
            assert r.returncode == 1 and "a worker was killed" in r.stdout, r
            assert np.array_equal(v[:10], np.repeat(np.arange(5.0), 2)) and np.isnan(v[10:12]).all()
        else:                                            # the new workers either finish the work or the run ends; it never hangs
            assert (r.returncode == 0 and np.isfinite(v).all()) or (r.returncode == 1 and "a worker was killed" in r.stdout), r


def test_skills_in_blocks_equal_the_direct_call():
    sets, p, o, _ = cells()
    covs = [p, np.log1p(p) + o]
    v = c.skills(pool(), c.Checkpoint(scratch() / "k.npz", (24,)), sets, covs, o, "skills")
    assert np.array_equal(v, [conditional_skill(sets[:, j].astype(float), covs, o) for j in range(24)])


@lru_cache
def counts():
    rng = np.random.default_rng(2)
    rate = rng.gamma(0.3, 5, GENES) * (rng.random((1300, 1)) + 0.5)
    return sp.csr_matrix(rng.poisson(rate).astype(np.float32))


def test_rescoring_given_sets_equals_the_november_function():
    xn, _ = lognorm(counts())
    want, sets = gene_set_scores(xn, np.arange(GENES), 50, 30, (1, 0, 50))
    assert np.array_equal(c.score_sets(xn, sets, rows=301), want)


def test_the_pipeline_by_columns_is_the_pipeline_at_once():
    xn, _ = lognorm(counts())
    vals = np.random.default_rng(3).random((1300, 5)) + 1
    ckpt = c.Checkpoint(scratch() / "p.npz", vals.shape)
    assert np.array_equal(matched.through_pipeline(xn, vals, 2, ckpt, "test", size=2), cytotrace_pipeline(xn, vals, 2))


def test_shannon_entropy_is_the_per_cell_formula():
    want = [-np.sum(p * np.log(p)) for p in (r.data / r.data.sum() for r in (counts()[i].astype(np.float64) for i in range(40)))]
    assert np.allclose(equal.shannon(counts()[:40].astype(np.float64)), want, rtol=1e-12)


def test_the_gate_takes_the_same_draw_and_refuses_another():
    keep, xt = thin_counts(counts(), 1000, (4, 0, 1000))
    genes = np.asarray((xt > 0).sum(axis=1)).ravel()
    nov = {"keep_1000": keep, "genes_1000": genes.astype(float)}
    equal.gate(keep, genes, nov, 1300)
    keep2, xt2 = thin_counts(counts()[:600], 1000, (4, 0, 1000))     # the draw of the first cells is a prefix of the draw
    equal.gate(keep2, np.asarray((xt2 > 0).sum(axis=1)).ravel(), nov, 600)
    other = np.asarray((thin_counts(counts(), 1000, (4, 1, 1000))[1] > 0).sum(axis=1)).ravel()
    try:
        equal.gate(keep, other, nov, 1300)
    except equal.GateFailed:
        return
    raise AssertionError("another draw passed the gate")


def test_the_two_halves_are_disjoint_draws():
    x = counts()[:60]
    one, two = equal.two_halves(x, (1, 4))
    assert (np.asarray(one.sum(axis=1)) == 1000).all() and (np.asarray(two.sum(axis=1)) == 1000).all()
    assert (x.astype(float) - one - two).min() >= 0 and (one != two).nnz > 0


def test_split_half_correlations_by_column_are_spearmans():
    rng = np.random.default_rng(8)
    a = np.round(rng.random((90, 5)), 1).astype(np.float32)
    b = np.round(a + rng.random((90, 5)), 1)
    assert np.allclose(equal.by_column(a, b), [spearmanr(a[:, j], b[:, j]).statistic for j in range(5)], atol=1e-14)


def test_neighbours_are_the_closest_free_genes_on_the_scaled_coordinates():
    rng = np.random.default_rng(4)
    det, expr = rng.random(1500), 40 * rng.random(1500)                    # the second axis is 40 times wider: the scaling matters
    universe = np.flatnonzero(rng.random(1500) < 0.9)
    signature = rng.choice(universe, 200, replace=False)
    near = matched.neighbours(det, expr, universe, signature)
    assert near.shape == (200, 209) and not np.isin(near, signature).any() and np.isin(near, universe).all()
    free = np.setdiff1d(universe, signature)
    for i in (0, 77):
        gap = np.hypot((det[free] - det[signature[i]]) / det[universe].std(), (expr[free] - expr[signature[i]]) / expr[universe].std())
        assert set(near[i, :10]) == set(free[np.argsort(gap)[:10]])


def test_matched_sets_take_one_of_the_ten_closest_genes_left():
    near = np.tile(np.arange(100, 130), (20, 1))                            # 20 signature genes that all have the same neighbours
    genes = matched.matched_sets(near, 300, (1, 2))
    assert genes.shape == (300, 20) and all(len(set(g)) == 20 for g in genes) and genes.max() <= 128      # the last draw reads 10 of the 11 left
    assert np.array_equal(matched.matched_sets(near, 300, (1, 2)), genes)
    single = matched.matched_sets(near[:1], 3000, (1, 3))[:, 0]             # one gene: uniform over its ten neighbours
    n = np.bincount(single - 100)
    assert len(n) == 10 and n.min() > 230 and n.max() < 370


def test_balance_measures_the_difference_and_the_pool():
    det, expr = np.linspace(0.1, 1, 10), np.full(10, 2.0)
    near = np.array([[2, 3, 4], [4, 5, 6]])
    b = matched.balance(det, expr, np.array([8, 9]), np.array([[2, 4], [3, 4], [2, 5]]), near)
    assert (b["distinct_candidates"], b["distinct_genes_drawn"], b["adequate"]) == (5, 4, False)
    assert b["median_share_of_genes_two_sets_have_in_common"] == 0.5 and abs(b["mean_expression"]["difference_percent"]) < 1e-9
    assert matched.balance(det, expr, np.array([4, 5]), np.array([[4, 5], [4, 5]]), near)["adequate"]


def test_ratification_needs_a_time():
    for line, want in (("PENDING", None), ("", None), ("yes", None), ("2026-12-19", None), ("2026-12-19 14:05, from the summary", "2026-12-19 14:05, from the summary"),
                       ("2026-12-19 14:05 PENDING", None)):
        assert c.ratification(f"# Plan\n\nRatified by the author: {line}\n\n## Text 10:00") == want


def test_the_plans_as_drafted_do_not_run():
    for mod in (floor, equal, matched):
        run = c.Run(mod.HERE, Namespace(dry_run=False, procs=1, series=None))
        if c.ratification((mod.HERE / f"PREREG_{run.name}.md").read_text()) is None:
            stops("ratification", run.lock, False)


def test_the_lock_wants_commits_and_hashes():
    """A ratified plan in a throwaway git repository: uncommitted, committed, code changed, blind file changed."""
    root = scratch().resolve()
    git = lambda *a: subprocess.run(["git", "-C", str(root), "-c", "user.name=t", "-c", "user.email=t@t", *a], check=True, capture_output=True)  # noqa: E731
    d, shared, blind = root / "experiments" / "toy", root / "experiments" / "shared.py", root / "blind.bin"
    d.mkdir(parents=True)
    for f, text in ((shared, "s"), (d / "toy.py", "code"), (d / "PREREG_toy.md", "Ratified by the author: 2026-12-19 14:05"), (blind, "b")):
        f.write_text(text)
    (root / "experiments" / c.RULES).write_text("rules")
    (d / "blind_manifest.json").write_text(json.dumps({"files": {"blind.bin": {"path": "blind.bin", "sha256": c.sha256(blind)}}, "reads": {}}))
    was = c.REPO, c.__file__, c.wait_for_mount
    c.REPO, c.__file__, c.wait_for_mount = root, str(shared), lambda: None
    try:
        git("init", "-q")
        run = c.Run(d, Namespace(dry_run=False, procs=1, series=None))
        stops("commit these first", run.lock, True)
        git("add", "-A")
        git("commit", "-qm", "lock")
        run.lock(True)
        assert len(run.locked["locked_at_commit"]) == 40 and run.locked["ratified"] == "2026-12-19 14:05"
        assert run.locked["blind_stage"]["plan_or_code_changed_since"] == []
        (d / "toy.py").write_text("code, changed")
        stops("uncommitted", run.lock, True)
        manifest = json.loads((d / "blind_manifest.json").read_text())                # the blind stage as it records itself, then a committed change
        (d / "blind_manifest.json").write_text(json.dumps(manifest | {"plan_and_code": {k: v for k, v in run.own.items() if "manifest" not in k} | {
            "experiments/toy/toy.py": "the hash it had"}, "locked": {"head": "abc"}}))
        git("commit", "-qam", "changed after the blind stage")
        run.lock(True)
        assert run.locked["blind_stage"] == {"head": "abc", "plan_or_code_changed_since": ["experiments/toy/toy.py"]}
        (d / "toy.py").write_text("code")
        git("commit", "-qam", "back")
        (d / "toy.py").write_text("code")
        (root / "experiments" / c.RULES).write_text("other rules")
        stops("uncommitted", run.lock, True)
        (root / "experiments" / c.RULES).write_text("rules")
        blind.write_text("c")
        stops("not the file hashed", run.lock, True)
        run.out.mkdir()
        (run.out / "toy.json").write_text("{}")
        stops("not overwritten", run.refuse_overwrite)
    finally:
        c.REPO, c.__file__, c.wait_for_mount = was


def test_the_readings_of_the_shared_rules():
    assert [c.share(k, 1000)["reading"] for k in (540, 520, 500, 480, 460)] == ["above one half", "undecided", "undecided", "undecided", "below one half"]
    controls = np.arange(1000.0)
    for value, reach, exceeds, open_ in ((2000, 0, True, False), (989.5, 10, True, False), (976, 24, True, True), (970, 30, False, True), (900, 100, False, False)):
        a = c.against(value, controls)
        assert a["label"] == ("at the boundary" if open_ else None)
        assert (a["at_or_above_the_score"], a["exceeds"], a["depends_on_the_sets_drawn"]) == (reach, exceeds, open_), (value, a)
    assert c.direction(0.4) == {"authors": "falls with stage", "observed": "rises with stage", "an_exceedance_is_support": False}
    assert c.direction(-0.1)["an_exceedance_is_support"] and not c.direction(-0.09)["an_exceedance_is_support"] and c.direction(0.2, 1)["an_exceedance_is_support"]
    v = c.score_rows("X", "", {"a": True, "b": True, "c": False, "d": True}, {"a": True, "b": False, "c": False}, {"c": "gate"})
    assert [(x["verdict"], x.get("reason")) for x in v] == [("held", None), ("failed", None), ("void", "gate"), ("void", "not finished by the stopping time")]


def test_floor_verdicts():
    s = lambda k, n=800: {"new": c.share(k, n), "all": c.share(k, n)}  # noqa: E731
    d = {g: {"by_primitive": {q: s(500) for q in c.JOINT}} for g in floor.ORDER}
    d["GSE106474"]["by_primitive"][floor.SHANNON] = s(405)
    verdict = lambda: [(p["verdict"], p["held_on"], p["void"]) for p in floor.predictions(d)]  # noqa: E731
    assert verdict() == [("held", "15 of 15", 0), ("held", "4 of 4", 0), ("held", "1 of 1", 0), ("held", "4 of 4", 0)]
    k = floor.kinds(d)
    assert (k["cells"], k["number above one half"], k["undecided"]) == (24, 23, ["GSE106474|shannon_entropy"])
    d["GSE106474"]["by_primitive"][floor.SHANNON] = s(500)                      # the interval no longer holds one half
    d["GSE113074"] = {"by_primitive": {q: {"all": c.share(15, 20)} for q in c.JOINT}}      # the machine ran out of time: November only
    assert verdict()[2:] == [("failed", "0 of 1", 0), ("void", "0 of 4", 4)]
    del d["GSE223922b"]
    assert verdict()[:2] == [("held", "12 of 15", 3), ("held", "3 of 4", 1)]
    d["GSE112294"]["by_primitive"][floor.COUNT] = s(400)                        # one half is not above one half
    assert verdict()[0][0] == "failed"


def test_old_and_new_counts_are_pooled_only_after_the_first_sets_return():
    rng = np.random.default_rng(5)
    skill, fl = ({q: rng.random(20) for q in c.JOINT} for _ in range(2))
    stored = {q: {"sets": 4, "share": float(np.mean(skill[q][:4] > fl[q][:4])), "above": 5, "of": 8,
                  "quantiles": {str(x): float(np.quantile(fl[q][:4], x)) for x in (0.025, 0.5, 0.975)}} for q in c.JOINT}
    new = {q: int(np.sum(skill[q][8:] > fl[q][8:])) for q in c.JOINT}
    d = floor.read(skill, fl, stored, 4, 8, True)
    assert d["pooled_with_november"] and all(r["check"]["agrees"] for r in d["by_primitive"].values())
    assert all((r["all"]["above"], r["all"]["sets"]) == (5 + new[q], 20) for q, r in d["by_primitive"].items())
    stored[c.JOINT[2]]["quantiles"]["0.5"] += 1e-6                              # one primitive off: nothing of the data set is pooled
    d = floor.read(skill, fl, stored, 4, 8, True)
    assert not d["pooled_with_november"] and all((r["all"]["above"], r["all"]["sets"]) == (new[q], 12) for q, r in d["by_primitive"].items())
    d = floor.read(skill, fl, stored, 4, 8, False)                              # not finished: the November value stays
    assert all("new" not in r and r["all"]["sets"] == 8 for r in d["by_primitive"].values())


def rows_of(d, pid):
    return {r["data_set"]: (r["predicted"], r["verdict"]) for r in d if r["id"] == pid}


def test_equal_depth_verdicts_and_changes():
    hit = lambda a, b: {"on_primitive": {"exceeds": a}, "jointly": {"exceeds": b}}  # noqa: E731
    d = {}
    for g in c.GEOS:
        rows = {"CytoTRACE": hit(g in ("GSE106474", "GSE112294", "GSE169210"), g in c.SERIES), "SR": hit(False, g in c.SERIES), "CCAT": hit(True, False)}
        if g in ("GSE106474", "GSE112294"):
            rows["MCE"] = hit(True, False)
        if g != "GSE113074":
            rows["CytoTRACE"]["trend_over_units"] = {"supported": g != "GSE169210"}
        d[g] = {"thinned": {"above_floor": {q: c.share(150, 200) for q in equal.PRIMS}, "rows": rows}}
        if g != "GSE113074":
            d[g]["thinned"]["over_units"] = {"scores": {"CytoTRACE": {"exceeds": g in ("GSE106474", "GSE112294")}}}
    p = equal.predictions(d)
    assert [len(rows_of(p, f"E{i}")) for i in range(1, 9)] == [6, 6, 6, 6, 6, 2, 5, 5] and {r["verdict"] for r in p} == {"held"}
    d["GSE223922"]["thinned"]["rows"]["CytoTRACE"]["on_primitive"]["exceeds"] = True
    d["GSE169210"]["thinned"]["above_floor"]["shannon_entropy"] = c.share(100, 200)
    del d["GSE112294"]["thinned"]["above_floor"]["shannon_entropy"]             # stopped in the floors, none failed so far: void
    d["GSE106474"]["thinned"]["above_floor"] = {"detected_genes": c.share(100, 200)}      # stopped after a share of one half: failed
    del d["GSE106474"]["thinned"]["rows"]["SR"]["jointly"]                      # stopped in the joint skills
    d["GSE113074"] = {"void": "the thinned matrix is not the November draw"}
    p = equal.predictions(d)
    assert rows_of(p, "E2")["GSE223922"] == (False, "failed") and rows_of(p, "E1")["GSE169210"] == (True, "failed")
    assert rows_of(p, "E1")["GSE112294"][1] == "void" and rows_of(p, "E2")["GSE112294"][1] == "held"
    assert rows_of(p, "E1")["GSE106474"][1] == "failed" and rows_of(p, "E4")["GSE106474"][1] == "void" and rows_of(p, "E3")["GSE106474"][1] == "held"
    assert all(rows_of(p, f"E{i}")["GSE113074"][1] == "void" for i in range(1, 6)) and sum(r["verdict"] == "failed" for r in p) == 3
    arms = {"november": {"rows": {"CytoTRACE": hit(True, True), "SR": hit(True, True), "CCAT": hit(False, True)}},
            "raw": {"rows": {"CytoTRACE": hit(True, False), "SR": hit(True, True), "CCAT": hit(False, False)}},
            "thinned": {"rows": {"CytoTRACE": hit(False, False), "SR": hit(True, True), "CCAT": hit(False, True)}}}
    want = {"CytoTRACE|on_primitive": "depth", "CytoTRACE|jointly": "the cell filter or the missing fourth primitive",
            "SR|on_primitive": "none", "SR|jointly": "none", "CCAT|on_primitive": "none", "CCAT|jointly": "none"}
    assert equal.changes(arms) == want
    for arm, share, over, trend in (("november", 150, True, True), ("raw", 140, True, False), ("thinned", 90, False, False)):      # E1, E8 and E7
        arms[arm] |= {"above_floor": {"detected_genes": c.share(share, 200)}, "over_units": {"scores": {"CytoTRACE": {"exceeds": over}}}}
        arms[arm]["rows"]["CytoTRACE"]["trend_over_units"] = {"supported": trend}
    want |= {"random sets|detected_genes|more than half above the floor": "depth", "CytoTRACE|over_units": "depth",
             "CytoTRACE|trend_over_units": "the cell filter or the missing fourth primitive"}
    assert equal.changes(arms) == want
    del arms["raw"]["above_floor"]
    assert "not finished" in equal.changes(arms)["random sets|detected_genes|more than half above the floor"]
    arms["raw"]["against_november"] = {"returns_november": False}
    assert {v for v in equal.changes(arms).values()} == {"none", "not attributed: the raw arm does not return the November values"}


def test_matched_verdicts():
    sig = lambda a, b: {"gene_count": {"exceeds": a}, "joint": {"exceeds": b}}  # noqa: E731
    top = lambda a, b: {"gene_count": {"exceeds": True, "above_every_set": a}, "joint": {"exceeds": True, "above_every_set": b}}  # noqa: E731
    d = {g: {"above_floor": c.share(150, 200), "balance": {"adequate": g != "GSE169210"},
             "rows": {"signature": sig(g in ("GSE106474", "GSE112294"), g in c.SERIES),
                      "CytoTRACE": top(True, g != "GSE223922") if g in matched.PIPELINE else {}}} for g in c.GEOS}
    p = matched.predictions(d)
    assert [len(rows_of(p, f"K{i}")) for i in range(1, 6)] == [6, 6, 6, 3, 3]
    assert {r["data_set"] for r in p if r["verdict"] == "void"} == {"GSE169210"} and {r["verdict"] for r in p} == {"held", "void"}
    d["GSE223922"]["rows"]["CytoTRACE"]["gene_count"]["above_every_set"] = False            # one of the 150 reaches it: above their 97.5th percentile is not enough
    del d["GSE223922b"]["above_floor"]
    p = matched.predictions(d)
    assert rows_of(p, "K4")["GSE223922"] == (True, "failed") and rows_of(p, "K1")["GSE223922b"][1] == "void"


# ---------------------------------------------------------------------------------------
# The real path, not the dry one, on one synthetic data set in a throwaway folder. The files of
# November are made by the functions of November.
# ---------------------------------------------------------------------------------------
GEO = "GSE106474"


@contextmanager
def patched(*changes):
    old = [(m, k, getattr(m, k)) for m, kw in changes for k in kw]
    for m, kw in changes:
        for k, v in kw.items():
            setattr(m, k, v)
    try:
        yield
    finally:
        for m, k, v in old:
            setattr(m, k, v)


@lru_cache
def world():
    """Counts, a stage by unit, the four primitives and 30 gene sets, at raw depth."""
    rng, x = np.random.default_rng(6), counts()
    unit = rng.integers(0, 30, x.shape[0])
    stage = rng.integers(1, 8, 30)[unit].astype(float)
    degree = rng.gamma(2, 20, 600)
    xn, _ = lognorm(x)
    d = np.asarray((x > 0).sum(axis=1)).ravel().astype(float)
    frame = {"detected_genes": d, "pcc_x_degree": pcc_degree(xn[:, :600].tocsr(), degree[:, None])[:, 0],
             "shannon_entropy": equal.shannon(x.astype(np.float64)), "log10_library_size": np.log10(np.asarray(x.sum(axis=1)).ravel().astype(float))}
    a1, sets = gene_set_scores(xn, np.arange(GENES), 200, 30, (1, 0, 200))
    return x, xn, stage, unit, degree, frame, a1, sets


def rehearse(mod, files, extra=(), again=(), **scores):
    """blind, then analyse, with the lock left out, and the analysis again under each patch of `again`. Returns the result, its arrays, the manifest and the further results."""
    x, _, stage, unit, _, frame, _, _ = world()
    root = scratch()
    src = {}
    for k in ("counts", "cells", "labels", "scores", "thinned", "signatures", "control_values", "november", "pcc_depth2", "scores_depth3"):
        src[k] = root / (f"{k}.json" if k == "november" else f"{k}.npz")
        if k == "november":
            src[k].write_text(json.dumps(files.get(k, {})))
        else:
            np.savez(src[k], **files.get(k, {"nothing": 0}))
    (root / "floor_extended.json").write_text(json.dumps(files.get("extended", {})))
    (root / "plan").mkdir()
    run = c.Run(root / "plan", Namespace(dry_run=False, procs=2, series=GEO))
    run.work, run.code = root / "work", "code"
    with patched((c, {"sources": lambda g: src, "counts": lambda g, n=None: (x, [str(j) for j in range(GENES)]), "primitives": lambda g, n=None: frame,
                      "raw_scores": lambda g: scores, "read_stage": lambda g: (stage, unit, unit % 3), "wait_for_mount": lambda: None,
                      "recorded_hashes": dict, "NOVEMBER": root}), *extra):
        mod.blind(run)
        stops("not overwritten", mod.blind, run)                    # every blind file is kept, and the manifest stays
        mod.analyse(run)
        stops("not overwritten", run.refuse_overwrite)
        out, more = run.out, []
        for k, patch in enumerate(again):
            run.out = root / f"again{k}"
            with patched(patch):
                mod.analyse(run)
            more.append(json.loads((run.out / "plan.json").read_text()))
    return json.loads((out / "plan.json").read_text()), np.load(out / "plan_values.npz"), json.loads(run.manifest.read_text()), more


def test_rehearsal_of_the_floor_plan_returns_one_pass_over_all_sets():
    _, _, stage, _, _, frame, a1, _ = world()
    cs, cs_of_new, fl, first, ext, draws = {}, {}, {}, {}, {}, 200
    for pi, q in enumerate(c.JOINT):                                 # what floor_extend.py would give on all 24 sets in one go
        labels = strata_1d(frame[q], m_for(1300), c.rng_for(5, 0, pi))
        fl[q] = np.concatenate(pool().map(perm_floor_block, [(a1[:, sl], frame[q], stage, labels, (6, 0, pi, sl.start), draws) for sl in c.chunks(24, 2)]))
        cs[q] = np.array([conditional_skill(a1[:, j].astype(float), [frame[q]], stage) for j in range(30)])
        first[q] = {"fraction_above": float(np.mean(cs[q][:6] > fl[q][:6])), "floor_quantiles": {str(x): float(np.quantile(fl[q][:6], x)) for x in (0.025, 0.5, 0.975)}}
        ext[q] = {"sets": 10, "above": int((cs[q][:10] > fl[q][:10]).sum())}
        cs_of_new[q] = cs[q][:24]
    files = {"signatures": {"a1_g200": a1}, "control_values": {f"full|a1_g200|{q}": v for q, v in cs.items()}, "extended": {GEO: ext},
             "november": {"controls_permutation_floor": {"controls": 6, "by_primitive": first},
                          "controls": {"a1_g200": {q: {"conditional_skill": summarise(v)} for q, v in cs.items()}}}}
    short = [(floor, {"spans": lambda g, dry: (6, 10, 24)})]
    res, values, manifest, _ = rehearse(floor, files, short)
    d = res["data_sets"][GEO]
    assert d["finished"] and d["pooled_with_november"]
    for q in c.JOINT:
        got = values[f"{GEO}|{q}|floor"]
        assert np.array_equal(got[10:], fl[q][10:]) and np.array_equal(got[:6], fl[q][:6]) and np.isnan(got[6:10]).all()
        assert (d["by_primitive"][q]["all"]["above"], d["by_primitive"][q]["all"]["sets"]) == (int((cs_of_new[q] > fl[q]).sum()), 24)
    assert len(manifest["reads"]) == 6 and list(manifest["files"]) == [f"{GEO}_strata.npz"]
    assert [p["verdict"] for p in res["predictions"]][3] == "void" and res["versions"]["numpy"] == np.__version__
    assert all(d["conditional_skill_of_the_sets"][q]["largest_difference"] < 1e-12 for q in c.JOINT) and len(manifest["not_recorded_in_november"]) == 6
    wrong = files["control_values"][f"full|a1_g200|{c.JOINT[2]}"] * np.where(np.arange(30) < 24, 1, 0)        # the last sets set to zero, the first ones right
    stops("not those of November's sets", rehearse, floor, files | {"control_values": files["control_values"] | {f"full|a1_g200|{c.JOINT[2]}": wrong}}, short)


def equal_files():
    x, xn, stage, _, degree, frame, a1, sets = world()
    keep, xt = thin_counts(x, 1000, (4, 0, 1000))
    tn, _ = lognorm(xt)
    genes = np.asarray((xt > 0).sum(axis=1)).ravel().astype(float)
    gcs, raw = gene_count_signature(tn, genes)[0], gene_count_signature(xn, frame["detected_genes"])[0]
    ct = cytotrace_pipeline(tn, gcs[:, None], 2)[:, 0]
    rng = np.random.default_rng(7)
    noise = {k: rng.standard_normal(1300) for k in ("SR", "CCAT", "MCE", "CytoTRACE")} | {"GCS": raw}
    row = lambda s, q: {"conditional_skill": conditional_skill(s, [frame[q]], stage), "conditional_skill_joint": 0.0, "vs_controls": {"a1_g200": {  # noqa: E731
        "control_p975": 0.0, "exceeds_p975": True, "joint_control_p975": 0.0, "joint_exceeds_p975": False}}}
    files = {"signatures": {"a1_g200_sets": sets}, "pcc_depth2": {"pcc_1000": pcc_degree(tn[:, :600].tocsr(), degree[:, None])[:, 0]},
             "thinned": {"keep_1000": keep, "genes_1000": genes, "gcs_thinned": gcs, "cytotrace_thinned": ct, "gcs_kept_raw": raw, "cytotrace_kept_raw": noise["CytoTRACE"]},
             "scores_depth3": {"keep_1000": keep, "sr_1000": noise["SR"], "ccat_1000": noise["CCAT"], "mce_1000": noise["MCE"]},
             "control_values": {f"full|a1_g200|{q}": [conditional_skill(a1[:, j].astype(float), [frame[q]], stage) for j in range(30)] for q in c.JOINT},
             "extended": {GEO: {q: {"sets": 10, "above": 9} for q in c.JOINT}},
             "november": {"controls_permutation_floor": {"controls": 6, "by_primitive": {q: {"fraction_above": 1.0, "floor_quantiles": {}} for q in c.JOINT}},
                          "rows": {s: row(noise[s], equal.SCORES[s]) | ({"sample_test": {"p_two_sided": 0.01, "S": 5.0, "tau": 0.1}} if s == "CytoTRACE" else {})
                                   for s in noise}, "depth": {"thinned": {"1000": {
                 "cytotrace_conditional_skill_on_thinned_gene_count": conditional_skill(ct, [genes], stage[keep])}}}}}
    return files, noise, degree


def test_rehearsal_of_the_equal_depth_plan_returns_the_november_values_where_it_must():
    files, noise, degree = equal_files()
    part = lambda x, cells, a: np.asarray(x[cells][:, a::3].sum(axis=1)).ravel().astype(float)  # noqa: E731
    units = scratch() / "units.json"
    units.write_text(json.dumps({"data_sets": {GEO: {"by_primitive": {"detected_genes": {"scores": {"CytoTRACE": {
        "tau": 0.1, "p": 0.5, "controls_p975": 0.2, "exceeds": False, "at_or_above_the_score": 9, "controls": 30}}}}}}}))
    net = [(equal, {"load_degree": dict, "scaffold_columns": lambda *a: (np.arange(600), degree), "network": lambda *a: (0, 1), "UNIT_RESULT": units,      # toy network scores
                    "scent": lambda x, cells, *a: (part(x, cells, 0), part(x, cells, 1)), "mce_scores": lambda x, cells, *a, procs: part(x, cells, 2)})]
    seen, skills = [], c.skills

    def stop_in_the_second_floor(pool, ckpt, sets, p, o, labels, key, n_draws, tag, *a):
        seen.append(tag)
        if "detected_genes" not in tag:
            raise c.OutOfTime(tag)
        return np.full(sets.shape[1], 10.0)                                   # no set is above: a share of 0

    def stop_in_the_joint_skills(pool, ckpt, sets, covs, o, tag):
        if len(covs) == 3:
            raise c.OutOfTime(tag)
        return skills(pool, ckpt, sets, covs, o, tag)

    def no_floor(pool, ckpt, sets, p, o, labels, key, n_draws, tag, *a):
        raise c.OutOfTime(tag)
    res, values, manifest, (cut, joint, other) = rehearse(equal, files, net, [(c, {"perm_floors": stop_in_the_second_floor}), (c, {
        "skills": stop_in_the_joint_skills, "perm_floors": no_floor}), (equal, {"SAME": -1.0, "read_floors": lambda *a: None})], **noise)
    d = res["data_sets"][GEO]
    back = d["raw"]["against_november"]
    assert back["returns_november"] and set(back["largest_difference"]) == set(equal.PRIMS) and set(back["largest_difference"]["detected_genes"]) == {"random sets", "CytoTRACE", "GCS"}
    assert set(back["largest_difference"]["pcc_x_degree"]) == {"random sets", "SR", "CCAT", "MCE"} and max(max(g.values()) for g in back["largest_difference"].values()) < 1e-9
    assert manifest["checks"][GEO]["pcc_max_abs_diff_vs_november"] == 0
    assert d["thinned"]["rows"]["CytoTRACE"]["on_primitive"]["conditional_skill"] == d["november"]["cytotrace_at_1000_counts"]
    assert d["raw"]["rows"]["SR"]["on_primitive"]["conditional_skill"] == d["november"]["rows"]["SR"]["on_primitive"]["conditional_skill"]
    thin = np.load(c.REPO / manifest["files"][f"{GEO}_thinned.npz"]["path"])
    for arm in equal.ARMS:                                                    # both arms carry every row of the plan
        assert set(d[arm]["above_floor"]) == set(equal.PRIMS) and "trend_over_units" in d[arm]["rows"]["CytoTRACE"] and set(d[arm]["over_units"]["scores"]) == set(equal.SCORES)
        for s, r in d[arm]["rows"].items():
            assert set(r["on_the_other_primitives"]) == set(equal.PRIMS) - {equal.SCORES[s]} and {"on_primitive", "jointly"} <= set(r)
    stage = world()[2][thin["keep"]]
    got = d["thinned"]["rows"]["SR"]["on_the_other_primitives"]["shannon_entropy"]
    assert got["conditional_skill"] == conditional_skill(thin["SR"], [thin["shannon_entropy"]], stage) and got["controls"] == 30
    assert got["controls_p975"] == np.quantile(values[f"{GEO}|thinned|shannon_entropy|skill"], 0.975)
    assert set(manifest["files"][f"{GEO}_thinned.npz"]["shapes"]) >= {"keep", "a1_g200", "detected_genes", "pcc_x_degree", "shannon_entropy"}
    assert manifest["files"][f"{GEO}_thinned.npz"]["shapes"]["a1_g200"] == [1300, 30] and len(values.files) == 2 * (4 + 3 + 5)
    assert len(d["changes"]) == 10 + 3 + 1 + 1                                # five scores twice, E1 on three primitives, E7, E8
    over, row = d["thinned"]["over_units"], d["thinned"]["rows"]["CytoTRACE"]["trend_over_units"]        # the two unit tests share the statistic
    assert over["scores"]["CytoTRACE"]["tau"] == row["tau"] and over["scores"]["CytoTRACE"]["S"] == row["S"] and over["sets"]["pass_over_units"]["sets"] == 30
    half = d["split_half_reliability"]
    assert set(half) >= {"cells", *equal.PRIMS, *equal.SCORES, "random_sets"} and all(-1 <= half[k] <= 1 for k in (*equal.PRIMS, *equal.SCORES))
    assert 0 < d["fraction_of_counts_kept"]["of_the_kept_cells"] < 1 and set(d["thinned"]["spearman_among_primitives"]) == set(d["raw"]["spearman_among_primitives"])
    assert list(manifest["files"]) == [f"{GEO}_{k}.npz" for k in ("thinned", "raw", "reliability")]

    verdict = lambda res: {i: rows_of(res["predictions"], f"E{i}")[GEO][1] for i in range(1, 9)}  # noqa: E731
    x = cut["data_sets"][GEO]                                                 # stopped in the second floor
    assert x["thinned"]["above_floor"]["detected_genes"]["above"] == 0 and len(x["thinned"]["above_floor"]) == 1 and verdict(cut)[1] == "failed"
    assert {k: v for k, v in verdict(cut).items() if k > 1} == {k: v for k, v in verdict(res).items() if k > 1} and x["raw"]["rows"] == d["raw"]["rows"]
    assert [s.split()[1] for s in seen] == ["thinned", "thinned", "raw", "raw"] and len(x["stopped_at"]) == 2
    v = verdict(joint)                                                        # stopped in the joint skills: what needs one primitive counts
    assert [i for i in v if v[i] == "void"] == [1, 3, 4, 5, 6] and all(v[i] == verdict(res)[i] for i in (2, 7, 8))
    assert joint["data_sets"][GEO]["raw"]["against_november"]["returns_november"]
    x = other["data_sets"][GEO]                                               # a raw arm that does not return November explains nothing
    assert not x["raw"]["against_november"]["returns_november"] and not {"depth", "the cell filter or the missing fourth primitive"} & set(x["changes"].values())

    files["thinned"]["genes_1000"] = files["thinned"]["genes_1000"] + (np.arange(1300) == 700)      # one cell off by one gene
    res, _, manifest, _ = rehearse(equal, files, net, **noise)
    assert manifest["files"] == {} and all(r["verdict"] == "void" for r in res["predictions"])
    assert "not the November draw" in [r["reason"] for r in res["predictions"] if r["data_set"] == GEO][0]


def test_rehearsal_of_the_matched_plan():
    _, xn, stage, _, _, frame, _, _ = world()
    gcs, _ = gene_count_signature(xn, frame["detected_genes"])
    ct = cytotrace_pipeline(xn, gcs[:, None], 2)[:, 0]
    files = {"november": {"rows": {"GCS": {"conditional_skill": conditional_skill(gcs, [frame["detected_genes"]], stage), "conditional_skill_joint": 0.0},
                                   "CytoTRACE": {"conditional_skill": 0.0, "conditional_skill_joint": 0.0}}}}
    small = [(matched, {"SETS": 30, "PIPELINE_SETS": 4})]
    res, values, manifest, _ = rehearse(matched, files, small, CytoTRACE=ct, GCS=gcs)
    d, chk = res["data_sets"][GEO], manifest["checks"][GEO]
    assert chk["signature_max_abs_diff_vs_november"] == 0 and chk["cytotrace_max_abs_diff_vs_november"] == 0
    sig = d["rows"]["signature"]["gene_count"]
    assert sig["conditional_skill"] == sig["november"] and sig["controls"] == 30 and d["rows"]["CytoTRACE"]["joint"]["controls"] == 4
    assert len(values[f"{GEO}|floor"]) == 30 and set(d["direction"]) == {"signature", "CytoTRACE"}
    assert d["signature_max_abs_diff_vs_november"] == 0 and d["cytotrace_max_abs_diff_vs_november"] == 0 and len(manifest["not_recorded_in_november"]) == 5
    off = np.arange(1300) == 3
    stops("the rerun signature differs", rehearse, matched, files, small, CytoTRACE=ct, GCS=gcs + 1e-3 * off)
    stops("the rerun CytoTRACE differs", rehearse, matched, files, small, CytoTRACE=ct + 1e-3 * off, GCS=gcs)
    assert res["question_stays_open"] and res["adequately_matched"] == int(d["balance"]["adequate"])


def test_random_stage_is_constant_within_a_unit():
    o, unit, batch = c.random_stage("GSE106474", 1500)
    assert all(len(np.unique(o[unit == u])) == 1 and len(np.unique(batch[unit == u])) == 1 for u in np.unique(unit))


if __name__ == "__main__":
    for name in [k for k in globals() if k.startswith("test_") and sys.argv[1:] and not any(word in k for word in sys.argv[1:])]:
        del globals()[name]
    code = _harness.run([sys.modules[__name__]])
    pool().terminate()
    sys.exit(code)
