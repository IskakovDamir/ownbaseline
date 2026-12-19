"""
Tests of unit_stats.py and unit_level_controls.py on synthetic cells. No data set and no label is opened.

    python3 experiments/unit_level_controls/test_unit_level_controls.py
"""
import contextlib
import functools
import io
import json
import os
import signal
import subprocess
import sys
import tempfile
import time
from argparse import Namespace
from datetime import datetime, timedelta, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parents[1] / "tests")]
import _harness  # noqa: E402
import unit_level_controls as u  # noqa: E402  (before numpy: one BLAS thread)
import numpy as np  # noqa: E402
import unit_stats  # noqa: E402
from analyse import summarise  # noqa: E402
from breadth_analyse import sample_trend_test  # noqa: E402
from breadth_analyse import supported as supported_in_november  # noqa: E402
from own_baseline.conditional_null import strata_1d  # noqa: E402
from own_baseline.conditional_skill import align  # noqa: E402
from stats import conditional_skill, residual, sample_level_test  # noqa: E402

c = u.c


def stops(text, f, *a, kind=SystemExit):
    """f(*a) must end in an error of this kind that says text."""
    try:
        f(*a)
    except kind as e:
        assert text in str(e), e
    else:
        raise AssertionError(f"no stop: {text}")


def scratch():
    return Path(tempfile.mkdtemp(prefix="unit_level_test_"))


def cells(rng, units, batches, levels, per_unit, k, effect=0.3, trend=0.0, coupling=0.55):
    """
    Cells in units in batches, a primitive that tracks stage by `coupling`, and k scores: a line, a cube or a square of the
    primitive, noise, an effect per unit that knows nothing of stage, and `trend` per standard deviation of stage.
    """
    stage_of = np.round(rng.random(units) * levels, 0 if levels < 50 else 6)
    batch_of = np.arange(units) % batches
    unit = rng.permutation(np.repeat(np.arange(units), rng.poisson(per_unit, units) + 1))
    z = (stage_of - stage_of.mean()) / stage_of.std()
    p = np.round(1000 + 200 * (coupling * z[unit] + rng.standard_normal(len(unit))))         # with ties, as gene counts
    q = (p - p.mean()) / p.std()
    shape = np.stack([q, q ** 3 / 3, q ** 2], axis=1)[:, rng.integers(0, 3, k)] * rng.choice([-1, 1], k)
    s = shape + rng.standard_normal((len(unit), k)) + effect * rng.standard_normal((units, k))[unit] + trend * z[unit][:, None]
    return s.astype(np.float32), p, stage_of[unit], np.array([f"u{i:03d}" for i in range(units)])[unit], batch_of[unit]


DESIGNS = {"28 samples in 4 batches": (28, 4, 12, 40), "32 libraries, no batch": (32, 1, 7, 40), "units of 1 to 12 cells": (40, 5, 6, 5),
           "153 embryos, 18 sessions": (153, 18, 1000, 12), "one batch of 60": (60, 1, 12, 20), "lanes of one or two pools": (40, 25, 8, 30)}


def test_s_tau_and_p_are_those_of_the_november_tests():
    """Bit by bit, on six designs. With the same generator the permutations agree as well, so p does too."""
    dropped = untested = 0
    for d, (name, shape) in enumerate(DESIGNS.items()):
        s, p, o, unit, batch = cells(np.random.default_rng(d), *shape, k=9, trend=0.1)
        s[:, 0] = np.round(s[:, 0])                                                      # a score with many ties
        batch = None if shape[1] == 1 else batch
        strata = strata_1d(p, 25, np.random.default_rng(d))
        t = unit_stats.unit_table(s, p, o, unit, batch, strata, 2000, np.random.default_rng([7, d]))
        for j in range(s.shape[1]):
            r = residual(s[:, j].astype(float), [p], o, strata, "stratum_mean")
            for november in (sample_level_test, sample_trend_test):
                want = november(r, unit, o, batch, n_perm=2000, rng=np.random.default_rng([7, d]))
                assert (t["S"][j], t["tau"][j], t["p"][j]) == (want["S"], want["tau"], want["p_two_sided"]), (name, j)
            assert (t["design"]["pairs"], t["design"]["units"], t["design"]["units_dropped"], t["design"]["batches_tested"],
                    t["design"]["units_in_tested_batches"]) == tuple(want[k] for k in ("pairs", "samples", "samples_dropped", "batches", "samples_in_tested_batches"))
        dropped += t["design"]["units_dropped"]
        untested += t["design"]["units"] - t["design"]["units_in_tested_batches"]
    assert dropped and untested, "no design drops a small unit or a batch of one stage"


def test_p_agrees_with_independent_permutations():
    s, p, o, unit, batch = cells(np.random.default_rng(10), 28, 4, 12, 40, k=24, trend=0.05)
    strata = strata_1d(p, 25, np.random.default_rng(0))
    _, got, _, _ = unit_stats.unit_trend(s, p, o, unit, batch, strata, 10_000, np.random.default_rng(1))
    want = np.array([sample_trend_test(residual(s[:, j].astype(float), [p], o, strata, "stratum_mean"), unit, o, batch, n_perm=20_000,
                                       rng=np.random.default_rng([2, j]))["p_two_sided"] for j in range(24)])
    z = (got - want) / np.sqrt(np.maximum(want * (1 - want), 1e-4) * (1 / 10_000 + 1 / 20_000))
    print(f"  p against independent draws: 24 scores, p from {want.min():.4f} to {want.max():.4f}, largest |z| {np.abs(z).max():.2f}")
    assert np.abs(z).max() < 4 and want.min() < 0.05 < want.max()


def test_sign_skill_and_support_are_those_of_november():
    s, p, o, unit, batch = cells(np.random.default_rng(11), 28, 4, 12, 40, k=60, trend=0.1)
    s += (6 * (p - p.mean()) / p.std() * np.random.default_rng(1).choice([-1, 1], 60)[:, None]).T.astype(np.float32)      # the primitive sets the sign
    s[:, 1] = -s[:, 0]
    strata = strata_1d(p, 25, np.random.default_rng(0))
    args = (s, p, o, unit, batch, strata, 1000)
    t = unit_stats.unit_table(*args, np.random.default_rng(1))
    assert set(t["sign"]) == {-1.0, 1.0} and t["sign"][0] == -t["sign"][1]
    for j in range(60):
        x = s[:, j].astype(float)
        assert np.array_equal(t["sign"][j] * x, align(x, o))
        assert t["conditional_skill"][j] == conditional_skill(x, [p], o)
        row = {"sample_test": {"p_two_sided": t["p"][j], "S": t["S"][j]}, "conditional_skill": t["conditional_skill"][j]}
        assert t["supported"][j] == supported_in_november(row)
        assert t["passes"][j] == (t["supported"][j] and t["conditional_skill"][j] > 0)
    print(f"  60 scores: {t['supported'].sum()} supported, {t['passes'].sum()} of them pass, the rest run against the aligned direction")
    assert 0 < t["passes"].sum() < t["supported"].sum() < 60
    given = unit_stats.unit_table(*args, np.random.default_rng(1), skill=t["conditional_skill"])             # a stored skill changes nothing
    assert all(np.array_equal(given[k], t[k]) for k in ("tau", "p", "supported", "passes", "conditional_skill"))
    p, s, skill = np.array([0.01, 0.01, 0.05, 0.01, 0.01]), np.array([5.0, -5.0, 5.0, 0.0, -5.0]), np.array([0.1, 0.1, 0.1, 0.1, -0.1])
    assert unit_stats.supported(p, s, skill).tolist() == [True, False, False, False, True]
    assert unit_stats.passes(p, s, skill).tolist() == [True, False, False, False, False]


def test_columns_split_over_calls_share_the_permutations():
    s, p, o, unit, batch = cells(np.random.default_rng(12), 30, 3, 12, 30, k=70)
    strata = strata_1d(p, 25, np.random.default_rng(0))
    call = lambda sl: np.stack(unit_stats.unit_trend(s[:, sl], p, o, unit, batch, strata, 500, np.random.default_rng(3)))  # noqa: E731
    whole = call(slice(None))
    assert np.array_equal(np.concatenate([call(sl) for sl in c.chunks(70, 9)], axis=1), whole)
    assert np.array_equal(call(4)[:, 0], whole[:, 4])                                    # one score as a vector


def test_wrong_inputs_are_refused():
    s, p, o, unit, batch = cells(np.random.default_rng(13), 30, 3, 12, 30, k=2)
    strata = strata_1d(p, 25, np.random.default_rng(0))
    run = lambda **w: unit_stats.unit_table(*({"s": s, "p": p, "o": o, "u": unit, "b": batch, "l": strata} | w).values(), 10, np.random.default_rng(0))  # noqa: E731
    stops("another primitive", lambda: run(p=np.random.default_rng(1).permutation(p)), kind=ValueError)
    stops("the same cells", lambda: run(o=o[1:]), kind=ValueError)
    stops("one conditional skill per column", lambda: unit_stats.unit_table(s, p, o, unit, batch, strata, 10, np.random.default_rng(0), skill=np.zeros(3)), kind=ValueError)
    stops("not finite", lambda: run(s=np.where(s == s[0, 0], np.nan, s)), kind=ValueError)
    assert run()["design"]["units_of_several_stages"] == 0
    mixed = o.copy()
    mixed[np.flatnonzero(unit == unit[0])[-1]] += 1
    assert run(o=mixed)["design"]["units_of_several_stages"] == 1


def test_the_level_of_the_test_without_a_stage_signal():
    """
    Curved functions of the primitive with a large effect per unit and no signal. Supported, either direction: nominal,
    5 percent, when the primitive is unrelated to stage; conservative when it tracks stage, because the strata then hold
    units of like stage and their means take part of the unit effects away (calibration_cluster.json, November: 1 to 4).
    Passing: half of that, 2.5 percent, where the primitive decides the sign of the alignment, so that the residual may
    run either way. Where the residual itself decides it, alignment points the residual up and all supported sets pass.
    """
    def shares(k, lean=0, **kw):
        s, p, *rest = cells(np.random.default_rng(14), 28, 4, 12, 60, k=k, **kw)
        s = s + lean * ((p - p.mean()) / p.std())[:, None]
        t = unit_stats.unit_table(s, p, *rest, strata_1d(p, 25, np.random.default_rng(0)), 10_000, np.random.default_rng(1))
        return [c.share(int(t[f].sum()), k) for f in ("supported", "passes")]
    case = {"primitive unrelated to stage": shares(2000, effect=0.5, coupling=0.0),
            "primitive sets the alignment, tracks stage weakly": shares(2000, lean=5, effect=0.5, coupling=0.15),
            "primitive tracks stage": shares(2000, effect=0.5), "planted trend": shares(200, effect=0.1, trend=0.3)}
    for name, (yes, over) in case.items():
        print(f"  {name}: supported {yes['share']:.3f} {np.round(yes['wilson95'], 3).tolist()}, pass {over['share']:.3f} {np.round(over['wilson95'], 3).tolist()}")
    (free, free_pass), (lean, lean_pass), (tied, tied_pass), (found, found_pass) = case.values()
    assert 0.035 < free["share"] < 0.065 and free_pass["share"] > 0.8 * free["share"]
    assert 0.03 < lean["share"] < 0.06 and 0.015 < lean_pass["share"] < 0.035
    assert 0.005 < tied["share"] < 0.05 and tied_pass["share"] < 0.035
    # a trend that runs against what the primitive does to the score is supported and does not pass
    assert found["share"] > 0.9 and 0.5 < found_pass["share"] < 0.9


# ---------------------------------------------------------------------------------------
# The whole analysis on a synthetic world of five data sets
# ---------------------------------------------------------------------------------------
def make_world(root):
    """Five synthetic data sets on disk, with a November result file computed by the November functions."""
    for g, geo in enumerate(u.ORDER):
        s, p, o, unit, batch = cells(np.random.default_rng([20, g]), 30, 1 if geo == u.Z2 else 3, 12, 110, k=65, trend=0.15 if geo != u.MM else 0.0)
        s = s.astype(float)
        sc = {k: s[:, 60 + i] for i, k in enumerate(u.SCORES) if k != "ORIGINS" or geo == u.Z1}
        pcc = np.random.default_rng([21, g]).standard_normal(len(p)) + 0.001 * p
        np.savez(root / f"{geo}.npz", a1_g200=s[:, :60].astype(np.float32), count=p, pcc=pcc, o=o, unit=unit, batch=batch, **sc)
        rows, stored, controls = {}, {}, {}
        for q, v in ((u.COUNT, p), (u.PCC, pcc)):
            stored[f"full|a1_g200|{q}"] = np.array([conditional_skill(s[:, j].astype(np.float32).astype(float), [v], o) for j in range(60)])
            controls[q] = {"conditional_skill": summarise(stored[f"full|a1_g200|{q}"])}
        np.savez(root / f"{geo}_control_values.npz", **stored)
        for k, v in sc.items():
            q = p if u.SCORES[k] == u.COUNT else pcc
            strata = strata_1d(q, 100, np.random.default_rng(0))
            rows[k] = {"sample_test": sample_trend_test(residual(v, [q], o, strata, "stratum_mean"), unit, o, None if geo == u.Z2 else batch, n_perm=500,
                                                       rng=np.random.default_rng(0)),
                       "conditional_skill": conditional_skill(v, [q], o)}
        (root / f"{geo}.json").write_text(json.dumps({"rows": rows, "controls": {"a1_g200": controls}}))


def make_floors(root):
    """What floor_all_sets would leave: a floor per set, none for sets 11 to 20, and one data set that did not finish."""
    (root / "floors").mkdir()
    z, d = {}, {}
    for g, geo in enumerate(u.ORDER):
        v = np.load(root / f"{geo}_control_values.npz")
        for q in u.PRIMS:
            floor = v[f"full|a1_g200|{q}"] - np.random.default_rng([22, g]).choice([-0.01, 0.01], 60)
            floor[10:20] = np.nan
            z |= {f"{geo}|{q}|floor": floor, f"{geo}|{q}|skill": v[f"full|a1_g200|{q}"]}
        d[geo] = {"finished": geo != u.S2, "by_primitive": {q: {"all": c.share(31, 60)} for q in u.PRIMS}}
    np.savez(root / "floors" / "floor_all_sets_values.npz", **z)
    (root / "floors" / "floor_all_sets.json").write_text(json.dumps({"dry_run": False, "head": "abc", "data_sets": d}))


def world_run(root, out):
    """A run on the world, with the loaders of sprint12_common replaced."""
    load = functools.lru_cache(lambda geo: dict(np.load(root / f"{geo}.npz")))
    c.sources = lambda geo: {"signatures": root / f"{geo}.npz", "november": root / f"{geo}.json", "scores": geo,
                             "control_values": root / f"{geo}_control_values.npz"}
    c.primitives = lambda geo, n=None: {u.COUNT: load(geo)["count"], u.PCC: load(geo)["pcc"]}
    c.raw_scores = lambda geo: {k: v for k, v in load(geo).items() if k in u.SCORES and k != "ORIGINS"}
    c.columns = lambda geo, names: {"origins": load(geo)["ORIGINS"]}
    c.read_stage = lambda geo: (load(geo)["o"], load(geo)["unit"], None if geo == u.Z2 else load(geo)["batch"])
    c.wait_for_mount, c.STOP, u.BLOCK, u.FLOORS = lambda: None, datetime.now(timezone.utc) + timedelta(hours=1), 5, root / "floors"
    run = c.Run(HERE, Namespace(dry_run=False, procs=2, series=None))
    run.out, run.code = out, "test"
    return run


def finished_blocks(out):
    """Finished sets per checkpoint file."""
    return {f.stem: int(np.isfinite(np.load(f)["v"]).all(axis=0).sum()) for f in (out / "checkpoints" / "test").glob("*.npz") if ".tmp" not in f.name}


def test_a_killed_run_resumes_to_the_same_numbers():
    root = scratch()
    make_world(root)
    child = [sys.executable, __file__, "--child", str(root)]
    whole = subprocess.run([*child, str(root / "whole")], capture_output=True, text=True)
    assert whole.returncode == 0, whole.stderr
    p = subprocess.Popen([*child, str(root / "killed")], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
    while sum(finished_blocks(root / "killed").values()) < 80:                             # in the second of ten checkpoints
        assert p.poll() is None, "the run ended before it could be killed"
        time.sleep(0.01)
    os.killpg(p.pid, signal.SIGKILL)
    p.wait()
    left = finished_blocks(root / "killed")
    assert not (root / "killed" / "unit_level_controls.json").exists() and 80 <= sum(left.values()) < 600
    again = subprocess.run([*child, str(root / "killed")], capture_output=True, text=True)
    assert again.returncode == 0, again.stderr
    blocks = lambda text: sum(int(line.split("/")[1].split(",")[0]) for line in text.splitlines() if ": block " in line)  # noqa: E731
    print(f"  killed after {sum(left.values())} of 600 sets; the rerun computed {blocks(again.stdout)} blocks, an unbroken run {blocks(whole.stdout)}")
    assert blocks(whole.stdout) == 120 and blocks(again.stdout) == (600 - sum(left.values())) / 5
    a, b = ({**np.load(root / d / "unit_level_controls_values.npz")} for d in ("whole", "killed"))
    assert a.keys() == b.keys() and len(a) == 5 * 2 * 5 and all(np.array_equal(a[k], b[k]) for k in a)
    ja, jb = (json.loads((root / d / "unit_level_controls.json").read_text()) for d in ("whole", "killed"))
    for d in (ja, jb):
        for v in d["data_sets"].values():
            del v["seconds"]
    assert all(ja[k] == jb[k] for k in ("data_sets", "predictions", "verdicts", "for_the_paper", "cell_floor"))
    check_world(root, ja, a)
    check_cell_floor(root, ja, a)
    check_other_skills_are_refused(root)


def check_cell_floor(root, res, values):
    """The table is absent at first; the later command writes it to its own file, once, and an analysis that finds the floors holds the same."""
    out = root / "whole"
    assert not res["cell_floor"]["available"] and "does not exist" in res["cell_floor"]["reason"]
    was = {k: getattr(c, k) for k in ("sources", "primitives", "raw_scores", "columns", "read_stage", "wait_for_mount", "STOP")} | {"BLOCK": u.BLOCK, "FLOORS": u.FLOORS}
    try:
        run = world_run(root, out)
        stops("does not exist", u.add_cell_floor, run)                                     # no floors yet, and nothing is written
        assert not (out / "unit_level_controls_cell_floor.json").exists()
        make_floors(root)
        before = [c.sha256(out / f) for f in ("unit_level_controls.json", "unit_level_controls_values.npz")]
        with contextlib.redirect_stdout(io.StringIO()):
            u.add_cell_floor(run)
        stops("not overwritten", u.add_cell_floor, run)
        assert before == [c.sha256(out / f) for f in ("unit_level_controls.json", "unit_level_controls_values.npz")]
        late = json.loads((out / "unit_level_controls_cell_floor.json").read_text())
        rows, z = late["by_data_set_and_primitive"], np.load(root / "floors" / "floor_all_sets_values.npz")
        assert late["available"] and len(rows) == 10 and [k for k, r in rows.items() if not r["available"]] == [f"{u.S2}|{q}" for q in u.PRIMS]
        for key, r in rows.items():
            if r["available"]:
                p, s, skill = (values[f"{key}|{f}"] for f in ("p", "S", "conditional_skill"))
                over, has = (p < 0.05) & (s > 0) & (skill > 0), np.isfinite(z[f"{key}|floor"])
                want = [int(((skill > z[f"{key}|floor"]) == a)[has & (over == b)].sum()) for a, b in ((True, True), (True, False), (False, True), (False, False))]
                assert [r[k] for k in ("above_the_floor_and_pass", "above_the_floor_only", "pass_only", "neither")] == want
                assert sum(want) == r["sets_with_a_stored_floor"] == 50 and r["above_the_floor_on_all_sets"]["above"] == 31
        assert u.cell_floor(run, values) == {k: late[k] for k in ("available", "floor_all_sets", "sha256", "by_data_set_and_primitive")}
        other = values | {f"{u.Z1}|{u.COUNT}|conditional_skill": values[f"{u.Z1}|{u.COUNT}|conditional_skill"] + 1e-6}
        assert "other conditional skills" in u.cell_floor(run, other)["by_data_set_and_primitive"][f"{u.Z1}|{u.COUNT}"]["reason"]
    finally:
        for k, v in was.items():
            setattr(u if k in ("BLOCK", "FLOORS") else c, k, v)


def check_other_skills_are_refused(root):
    """Stored conditional skills count only if they give November's summary and return for the sets computed again."""
    z, was = np.load(root / f"{u.Z1}.npz"), c.sources
    november, path = json.loads((root / f"{u.Z1}.json").read_text()), root / "other.npz"
    good = np.load(root / f"{u.Z1}_control_values.npz")[f"full|a1_g200|{u.COUNT}"]
    call = lambda v: (np.savez(path, **{f"full|a1_g200|{u.COUNT}": v}), u.stored_skill(u.Z1, u.COUNT, z["a1_g200"], z["count"], z["o"], november))[1]  # noqa: E731
    c.sources = lambda geo: {"control_values": path}
    try:
        v, record = call(good)
        assert np.array_equal(v, good) and record["sets_computed_again"] == 2 and record["largest_difference"] == 0
        stops("not those of November", call, good + 1e-6)                                  # the summary differs
        stops("not those of November", call, np.roll(good, 1))                             # the same summary, other sets
    finally:
        c.sources = was


def check_world(root, res, values):
    """The numbers of the result file, recomputed here from the November functions and by hand."""
    z = np.load(root / f"{u.Z1}.npz")
    strata = strata_1d(z["count"], 100, c.rng_for(5, 0, 0))
    for j in (0, 33, 59):
        want = sample_trend_test(residual(z["a1_g200"][:, j].astype(float), [z["count"]], z["o"], strata, "stratum_mean"), z["unit"], z["o"], z["batch"],
                                 n_perm=10_000, rng=c.rng_for(u.K_UNITS, 0))
        assert [values[f"{u.Z1}|{u.COUNT}|{f}"][j] for f in ("S", "tau", "p")] == [want["S"], want["tau"], want["p_two_sided"]]
    for geo, v in res["data_sets"].items():
        for q, r in v["by_primitive"].items():
            tau = values[f"{geo}|{q}|tau"]
            p, s, skill = (values[f"{geo}|{q}|{f}"] for f in ("p", "S", "conditional_skill"))
            assert np.array_equal(skill, np.load(root / f"{geo}_control_values.npz")[f"full|a1_g200|{q}"])
            assert r["sets"]["supported_in_either_direction"]["count"] == ((p < 0.05) & (np.sign(s) == np.sign(skill))).sum()
            assert r["sets"]["pass_over_units"]["count"] == ((p < 0.05) & (s > 0) & (skill > 0)).sum() and r["sets"]["pass_over_units"]["sets"] == 60
            assert set(r["scores"]) == set(u.SCORES) - (set() if geo == u.Z1 else {"ORIGINS"})
            for name, t in r["scores"].items():
                assert t["at_or_above_the_score"] == (tau >= t["tau"]).sum() and t["exceeds"] == (t["tau"] > np.quantile(tau, 0.975))
                assert (t["november"] is not None) == (u.SCORES[name] == q)
                assert t["november"] is None or abs(t["november"]["tau"] - t["tau"]) < 0.1            # other strata, the same cells
    assert [r["id"] for r in res["predictions"]] == ["U1"] * 5 + ["U2"] * 5 + ["U3"] * 6


# ---------------------------------------------------------------------------------------
# Readings, lock
# ---------------------------------------------------------------------------------------
def result(share, cytotrace, sr, origins=None):
    row = lambda yes: {"exceeds": yes}  # noqa: E731
    sets = lambda: {"pass_over_units": {"count": round(10_000 * share), "sets": 10_000, "share": share}}  # noqa: E731
    return {"by_primitive": {u.COUNT: {"sets": sets(), "scores": {"CytoTRACE": row(cytotrace), "SR": row(True)}},
                             u.PCC: {"sets": sets(), "scores": {"SR": row(sr)} | ({} if origins is None else {"ORIGINS": row(origins)})}}}


def test_verdicts_are_those_of_the_plan():
    d = {g: result(0.4 if g == u.MM else 0.6, g != u.MM, False, False if g == u.Z1 else None) for g in u.ORDER}
    read = lambda: {k: v["verdict"] for k, v in u.verdicts(u.predictions(d)).items()}  # noqa: E731
    assert read() == {"U1": "held", "U2": "held", "U3": "held"}
    d[u.MM]["by_primitive"][u.COUNT]["sets"]["pass_over_units"]["share"] = 0.5                                # fewer than half is not half
    d[u.S2]["by_primitive"][u.COUNT]["scores"]["CytoTRACE"]["exceeds"] = False
    d[u.Z1]["by_primitive"][u.PCC]["scores"]["ORIGINS"]["exceeds"] = True
    v = u.verdicts(u.predictions(d))
    assert [(x["verdict"], x["held"], x["failed"]) for x in v.values()] == [("failed", 4, 1), ("failed", 4, 1), ("failed", 5, 1)]
    assert [x["GSE223922_held_on_both_draws"] for x in v.values()] == [True, False, True]
    d = {u.Z1: result(0.6, True, False, False), u.Z2: result(0.5001, True, False)}         # the machine stopped after two
    assert read() == {"U1": "held on 2 of 5, the rest void", "U2": "held on 2 of 5, the rest void", "U3": "held on 3 of 6, the rest void"}
    assert u.for_the_paper(d)["elsewhere_pass"] == {} and len(u.for_the_paper(d)["more_than_half_pass"]) == 4
    d = {u.Z2: result(0.4, True, False)}
    assert read()["U1"] == "failed" and u.for_the_paper(d)["elsewhere_pass"][f"{u.Z2}|{u.COUNT}"] == "4000 of 10000"
    screened = lambda: u.for_the_paper(d)["at_most_5_percent_pass_on_every_data_set"]  # noqa: E731
    assert screened() == {u.COUNT: None, u.PCC: None}                                      # it speaks of all five data sets
    d = {g: result(0.05, True, False) for g in u.ORDER}
    assert screened() == {u.COUNT: True, u.PCC: True}
    d[u.S1]["by_primitive"][u.PCC]["sets"]["pass_over_units"]["share"] = 0.0501
    assert screened() == {u.COUNT: True, u.PCC: False}


def test_a_score_is_read_by_the_shared_rules():
    tau = np.arange(1000) / 1000
    t = {"tau": 0.974, "p": 0.001, "S": 5.0, "conditional_skill": 0.1, "sign": -1.0}
    r = u.score_row(t, tau, -0.3, None)
    assert r["at_or_above_the_score"] == 26 and not r["exceeds"] and r["depends_on_the_sets_drawn"] and r["supported"] and r["passes_over_units"]
    r = u.score_row(t | {"S": -5.0, "conditional_skill": -0.1}, tau, -0.3, None)
    assert r["supported"] and not r["passes_over_units"]                                   # a negative trend that holds over units
    stored = {"sample_test": {"tau": 0.9, "p_two_sided": 0.2, "S": 4.0}, "conditional_skill": 0.1}
    assert u.score_row(t, tau, -0.3, stored)["november"]["supported"] is False
    stops("not those of November", u.score_row, t, tau, -0.3, stored | {"conditional_skill": 0.1001})
    r = u.score_row(t | {"tau": 2.0}, tau, -0.3, None)
    assert r["exceeds"] and r["exceeds_in_the_authors_direction"] and not r["depends_on_the_sets_drawn"]
    for spearman in (-0.05, 0.3):
        assert not u.score_row(t | {"tau": 2.0}, tau, spearman, None)["exceeds_in_the_authors_direction"]
    json.dumps(r)


def test_the_plan_as_drafted_does_not_run():
    run = c.Run(HERE, Namespace(dry_run=False, procs=1, series=None))
    if c.ratification((HERE / "PREREG_unit_level_controls.md").read_text()) is None:
        stops("ratification", u.lock, run)


def test_the_lock_wants_commits_and_the_november_files():
    """A ratified copy of the plan in a throwaway git repository, broken in one place at a time."""
    root = scratch().resolve()
    git = lambda *a: subprocess.run(["git", "-C", str(root), "-c", "user.name=t", "-c", "user.email=t@t", *a], check=True, capture_output=True)  # noqa: E731
    d = root / "experiments" / "unit_level_controls"
    d.mkdir(parents=True)
    plan, rules, shared, stats, data, november = (d / "PREREG_unit_level_controls.md", d.parent / c.RULES, d.parent / "sprint12_common.py",
                                                  d / "unit_stats.py", root / "data.bin", root / "november.json")
    text = {plan: "Ratified by the author: 2026-12-19 14:05", rules: "rules", shared: "shared", d / "unit_level_controls.py": "code", stats: "stats",
            data: "data", november: "{}"}
    for f, body in text.items():
        f.write_text(body)
    known = {"data.bin": c.sha256(data)}
    patched = {(c, "REPO"): root, (c, "__file__"): str(shared), (c, "wait_for_mount"): lambda: None, (c, "recorded_hashes"): lambda: known, (u, "HERE"): d,
               (c, "sources"): lambda geo: {k: data for k in ("signatures", "scores", "cells", "labels")} | {"november": november}}
    was = {k: getattr(*k) for k in patched}
    for k, v in patched.items():
        setattr(*k, v)
    try:
        run = c.Run(d, Namespace(dry_run=False, procs=1, series=None))
        git("init", "-q")
        stops("commit these first", u.lock, run)
        git("add", ".")
        git("reset", "-q", "experiments/unit_level_controls/unit_stats.py")
        git("commit", "-qm", "all but the statistic")
        stops("commit these first", u.lock, run)
        git("add", ".")
        git("commit", "-qm", "lock")
        u.lock(run)
        assert run.locked["ratified"] == "2026-12-19 14:05" and run.locked["november_files"] == known
        code = run.code
        for f in (plan, rules, shared, d / "unit_level_controls.py", stats, november):
            f.write_text(text[f] + " ")
            stops("uncommitted changes", u.lock, run)
            f.write_text(text[f])
        data.write_text("other data")
        stops("not the file hashed in November", u.lock, run)
        data.write_text("data")
        stats.write_text("stats, changed")
        git("commit", "-qam", "another statistic")
        u.lock(run)
        assert run.code != code                                                            # so its checkpoints are not those of the old one
        plan.write_text("Ratified by the author: PENDING")
        stops("ratification", u.lock, run)
        run.out.mkdir()
        (run.out / "unit_level_controls.json").write_text("{}")
        stops("not overwritten", run.refuse_overwrite)
    finally:
        for k, v in was.items():
            setattr(*k, v)


if __name__ == "__main__":
    if "--child" in sys.argv:
        c.fill = functools.partial(c.fill, every=-1)                                       # every block goes to disk
        u.analyse(world_run(Path(sys.argv[2]), Path(sys.argv[3])))
    else:
        sys.exit(_harness.run([sys.modules[__name__]]))
