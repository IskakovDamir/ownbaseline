#!/usr/bin/env python3
"""
test_equal_depth_scores_2.py: self-tests on synthetic numbers.

    python3 experiments/equal_depth_scores_2/test_equal_depth_scores_2.py

No count matrix, score or label file is opened. The one data file read is the network ORIGINS
ships. Plain asserts: no interpreter here has pytest.
"""
import io
import json
import tempfile
from contextlib import redirect_stdout
from datetime import datetime, timedelta, timezone
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

import equal_depth_scores_2 as e  # first: it puts experiments/ on the path
import numpy as np
import scipy.sparse as sp
import sprint12_common as c


def refuses(fn, *args):
    try:
        fn(*args)
    except SystemExit:
        return True
    return False


def activity_as_in_r(expr, names, edges):
    """ORIGINS::activity (R/activity.R), loop for loop: for each node2, its expression times the sum over its node1 list."""
    pos, nodes1, adj = {g: i for i, g in enumerate(names)}, {a for a, _ in edges}, {}
    for a, b in edges:
        if a in pos and b in pos and b in nodes1:
            adj.setdefault(b, []).append(pos[a])
    act = np.array([sum(v[pos[g]] * v[nb].sum() for g, nb in adj.items()) for v in expr])
    return (act - act.min()) / (act.max() - act.min())


def test_network_file():
    edges = e.read_network()
    both = set(edges)
    assert len(edges) == len(both) == 191_072 and all((b, a) in both for a, b in edges)      # every edge in both directions
    assert len({g for p in edges for g in p}) == 3386


def test_origins_is_the_authors_activity():
    rng = np.random.default_rng(1)
    edges = e.read_network()
    names = sorted({g for p in edges for g in p})[::9] + ["NOT_IN_NETWORK", "NOR_THIS"]
    x = sp.csr_matrix(rng.poisson(rng.lognormal(0, 1, (40, len(names)))), dtype=np.float32)
    a, cols = e.origins_network(edges, names, upper=False)
    assert a.nnz > 500 and (a != a.T).nnz == 0 and a.diagonal().sum() == 0
    dense = x.toarray().astype(float)
    lib = dense.sum(axis=1)
    assert np.allclose(e.origins(x, a, cols, 1), activity_as_in_r(dense / lib[:, None] * np.median(lib), names, edges), atol=1e-12)


def test_gene_matching():
    edges = [("AB", "CD"), ("CD", "AB"), ("CD", "EF"), ("EF", "CD")]
    assert list(e.origins_network(edges, ["ab", "CD", "AB", "EF"], upper=False)[1]) == [2, 1, 3]
    assert list(e.origins_network(edges, ["ab", "CD", "AB", "EF"], upper=True)[1]) == [0, 1, 3]       # first per upper-case symbol


def test_controls_loader():
    with tempfile.TemporaryDirectory() as d:
        new = lambda: SimpleNamespace(dry=True, work=Path(d), code="the plan's code")  # noqa: E731
        folder, manifest = e.controls_at(new())
        path = folder / f"{e.Z}_thinned.npz"
        arrays = {"keep": np.arange(30), **{q: np.ones(30) for q in e.JOINT3}, "a1_g200": np.zeros((30, 12))}

        def publish(**changed):
            c.save(path, **{**arrays, **changed})
            manifest.write_text(json.dumps({"files": {path.name: {"sha256": c.sha256(path)}, f"{e.Z}_raw.npz": {"sha256": "0"}}}))
        assert refuses(e.lock_controls, new())                        # no manifest yet
        publish()
        one, again = new(), new()
        controls = e.lock_controls(one)
        assert set(e.thinned_controls(one, e.Z, controls)) == set(arrays)
        assert controls["files"] == {path.name: c.sha256(path)} and controls["manifest_sha256"] == c.sha256(manifest)
        assert refuses(e.thinned_controls, one, e.X, controls)        # a series the manifest does not list
        assert e.lock_controls(again) == controls and again.code == one.code != "the plan's code"
        publish(a1_g200=np.ones((30, 12)))
        assert refuses(e.thinned_controls, one, e.Z, controls)        # another file under the same name
        two = new()
        e.lock_controls(two)
        assert two.code != one.code                                   # other sets, other checkpoints
    real = e.controls_at(SimpleNamespace(dry=False, work=c.scratch_root() / "sprint12" / "equal_depth_scores_2"))
    assert c.key_of(real[0]) == "data/scratch/sprint12/equal_depth_controls"


def test_gate_and_constants():
    xt = sp.csr_matrix(np.array([[1, 2, 0], [0, 3, 0], [1, 1, 1]]))
    november = {"keep_1000": np.array([0, 2, 5, 9]), "genes_1000": np.array([2.0, 1, 3, 8])}
    assert e.is_november_draw(np.array([0, 2, 5]), xt, november, 9)              # cell 9 is beyond the first nine
    assert not e.is_november_draw(np.array([0, 2, 5]), xt, november, 10)
    assert not e.is_november_draw(np.array([0, 2, 5]), xt, {**november, "genes_1000": np.array([2.0, 1, 2, 8])}, 9)
    assert e.MIN_FIDELITY == {"origins": 0.999, "stemfinder": 0.99} and all(p.is_file() for p in e.BORROWED)


def test_void_reasons():
    ok = np.array([1.0, 2])
    assert e.unusable(np.ones(4)) and e.unusable(np.array([1, np.nan])) and e.unusable(ok) is None
    assert e.unusable(ok, 41) is None and e.unusable(ok, 40) == "40 markers used, fewer than 41"


class FakeRun:
    """Keeps what a blind step writes in a folder, as sprint12_common.Run does."""

    def __init__(self, folder):
        self.work, self.n, self.dry, self.procs = Path(folder), 60, False, 1

    def kept(self, geo, part):
        path = self.work / f"{geo}_{part}.npz"
        return path if path.is_file() else None

    def write_blind(self, geo, part, arrays):
        np.savez(self.work / f"{geo}_{part}.npz", **arrays)

    def series(self, order):
        return list(order)

    def write_manifest(self, outputs, reads, inputs, checks):
        self.listed = [p.stem for p in outputs]


def test_a_failed_check_stops_the_runner():
    """Below the fidelity, or with another draw, nothing is scored at 1,000 counts and the reason is kept."""
    edges = e.read_network()
    genes = sorted({g for p in edges for g in p})[:200]
    x = sp.csr_matrix(np.random.default_rng(5).poisson(10, (60, 200)), dtype=np.float32)
    info = {"n_markers": "82"}
    real = c.counts, e.fidelity, e.thinned, e.stemfinder, e.stemfinder_inputs
    ran = []
    try:
        c.counts = lambda geo, n: (x, genes)
        e.stemfinder_inputs = lambda *a: None
        e.stemfinder = lambda root, name, n: (ran.append(name) or {"stemfinder": np.arange(n) / n, "cc_gene_set_score": np.ones(n)}, info)
        for reached, passed, why in ((False, True, e.UNFAITHFUL), (True, False, e.OTHER_DRAW), (True, True, None)):
            e.fidelity = lambda *a: {"reached": reached}
            e.thinned = lambda geo, x: (np.arange(60), x, passed)
            with tempfile.TemporaryDirectory() as d:
                run = FakeRun(d)
                e.blind_origins(run, e.Z)
                e.blind_stemfinder(run, e.Z)
                for part in ("origins", "stemfinder"):
                    path = run.kept(e.Z, part)
                    assert e.checks_of(path)["void"] == why and ("score" in np.load(path)) == (why is None) and "raw" in np.load(path)
        assert [n.rsplit("_", 1)[1] for n in ran] == ["raw", "raw", "raw", "thin"]
    finally:
        c.counts, e.fidelity, e.thinned, e.stemfinder, e.stemfinder_inputs = real


def test_a_finished_score_is_not_called_late():
    """After the stopping time a resumed blind stage keeps what is finished, says so, and starts nothing."""
    real = c.STOP, c.wait_for_mount, e.blind_origins, e.blind_stemfinder
    try:
        c.STOP, c.wait_for_mount = datetime.now(timezone.utc) - timedelta(hours=1), lambda: None
        e.blind_origins = e.blind_stemfinder = lambda *a: 1 / 0
        with tempfile.TemporaryDirectory() as d, redirect_stdout(io.StringIO()) as said:
            run = FakeRun(d)
            run.write_blind(e.Z, "origins", {"checks": json.dumps({"void": None})})
            e.blind(run)
    finally:
        c.STOP, c.wait_for_mount, e.blind_origins, e.blind_stemfinder = real
    assert said.getvalue().splitlines() == [f"origins {e.Z}: finished by an earlier call", f"origins {e.X}: {e.LATE}, its rows are void",
                                            f"stemfinder {e.Z}: {e.LATE}, its rows are void"]
    assert run.listed == [f"{e.Z}_origins"]


def test_direction():
    assert e.direction("origins", 0.7) == {"authors": "falls with stage", "observed": "rises with stage", "an_exceedance_is_support": False}
    assert e.direction("origins", -0.2)["an_exceedance_is_support"] and not e.direction("origins", -0.05)["an_exceedance_is_support"]
    assert e.direction("stemfinder", 0.4)["an_exceedance_is_support"]


def rows_for(rise=(0.2, 0.2), clears=(True, True), joint=(True, False), trend=True, sf=(True, True, False), void=()):
    row = lambda r, cl, ex, su: {"void": None, "spearman_with_stage": r, "clears": cl, "jointly": {"exceeds": ex},  # noqa: E731
                                 "trend_over_units": {"supported": su}}
    rows = {f"{e.Z}|origins": row(rise[0], clears[0], joint[0], trend), f"{e.X}|origins": row(rise[1], clears[1], joint[1], None),
            f"{e.Z}|stemfinder": row(0.3, *sf)}
    return rows | {k: {"void": "a reason"} for k in void}


def test_predictions():
    out = lambda **k: {p["id"]: p["verdict"] for p in e.predictions(rows_for(**k))}  # noqa: E731
    assert list(out().values()) == ["held"] * 6
    assert out(rise=(0.1, 0.0999))["L1"] == "failed" and out(clears=(True, False))["L2"] == "failed"
    assert out(joint=(True, True))["L3"] == "failed" and out(joint=(False, False))["L3"] == "failed"
    assert [out(sf=(False, False, True))[k] for k in ("L4", "L5", "L6")] == ["failed"] * 3
    half = "held on 1 of 2, the rest void"
    assert list(out(void=[f"{e.Z}|stemfinder"]).values()) == ["held"] * 3 + ["void", "void", half]
    assert list(out(void=[f"{e.X}|origins"]).values()) == [half] * 3 + ["held"] * 3
    assert out(void=[f"{e.Z}|stemfinder"], trend=False)["L6"] == "failed"         # a void part does not hide a failed one


def test_row_on_a_planted_signal():
    """A score that carries stage beyond its primitive clears, exceeds and is supported. The primitive plus noise has no skill."""
    rng = np.random.default_rng(3)
    n = 3000
    unit = rng.integers(0, 16, n)
    o, batch = (unit % 8).astype(float), unit // 8
    p = o + rng.normal(0, 3, n)
    covs = {"on_primitive": [p], "jointly": [p, rng.normal(size=n), rng.normal(size=n)]}
    sets = p[:, None] + rng.normal(0, 3, (n, 40))
    with Pool(2) as pool, tempfile.TemporaryDirectory() as d:
        dist = {k: c.skills(pool, c.Checkpoint(Path(d) / f"{k}.npz", (40,)), sets, v, o, k) for k, v in covs.items()}
        good, draws = e.read_score(pool, "stemfinder", p + 2 * o + rng.normal(0, 1, n), p, covs, dist, o, unit, batch, (0, 0), 200, 2000)
        null, _ = e.read_score(pool, "stemfinder", p + rng.normal(0, 3, n), p, covs, dist, o, None, None, (0, 1), 200, 2000)
    assert len(draws) == 200 and good["clears"] and good["jointly"]["exceeds"] and good["trend_over_units"]["supported"]
    assert abs(null["conditional_skill"]) < 0.05 and "trend_over_units" not in null
    json.dumps(good)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name, flush=True)
