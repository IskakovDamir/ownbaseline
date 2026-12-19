"""
Two unregistered checks on the result of equal_depth_scores_2, GSE106474. Both were made after that
result was known, and neither changes a registered outcome.

draws    ORIGINS over the samples on 20 further draws of 1,000 counts per cell. Whether its trend is
         supported hangs on one draw; this shows how far p moves from draw to draw. Three draws of a
         reviewer, whose script is not kept here, had given p of 0.065, 0.034 and 0.065.
batches  ORIGINS and StemFinder at 1,000 counts inside each sequencing batch: conditional skill on the
         declared primitive and its permutation floor. No such test was registered at this depth.

Statistics come from the registered code. Needs the blind arrays of the two equal-depth plans.

    python3 experiments/exploratory_2026_12/origins_draws_batches.py
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EXP = Path(os.environ.get("OWNBASELINE_EXPERIMENTS", HERE.parent))      # the folder with the plans, and the data beside it
sys.path[:0] = [str(EXP), str(EXP / "equal_depth_controls"), str(EXP / "equal_depth_scores_2")]
import sprint12_common as c  # noqa: E402
import equal_depth_controls as controls  # noqa: E402
import equal_depth_scores_2 as plan  # noqa: E402
from controls import thin_counts  # noqa: E402

GEO, DRAWS, N_PERM = plan.Z, range(1, 21), 100_000
K_DRAW, K_STRATA, K_UNIT, K_FLOOR = 1290, 1291, 1292, 1293              # random streams of these checks


def trend(s, p, o, unit, batch, key):
    """The registered test over samples on the residual of the score's rank on one primitive."""
    labels = plan.strata_1d(p, plan.m_for(len(o)), c.rng_for(K_STRATA, *key))
    cs = plan.conditional_skill(s, [p], o)
    t = plan.sample_trend_test(plan.residual(s, [p], o, labels, "stratum_mean"), unit, o, batch, n_perm=N_PERM, rng=c.rng_for(K_UNIT, *key))
    return {"conditional_skill": cs, **{k: t[k] for k in ("S", "tau", "p_two_sided", "samples", "pairs")},
            "supported": plan.supported({"t": t, "conditional_skill": cs}, "t")}


def inside(s, p, o, key):
    """Conditional skill inside one batch and the 97.5th percentile of 200 permutations within strata."""
    labels = plan.strata_1d(p, plan.m_for(len(o)), c.rng_for(K_STRATA, *key))
    draws = plan.floor_draws((s, p, labels, o, (K_FLOOR, *key), range(plan.DRAWS)))
    cs, floor = plan.conditional_skill(s, [p], o), float(np.quantile(draws, 0.975))
    return {"cells": len(o), "stages": len(np.unique(o)), "conditional_skill": cs, "permutation_floor": floor, "clears": bool(cs > floor)}


def main():
    blind = c.scratch_root() / "sprint12" / "equal_depth_scores_2"
    stage, unit, batch = c.read_stage(GEO)
    stored = {name: np.load(blind / f"{GEO}_{name}.npz") for name in ("origins", "stemfinder")}
    keep = stored["origins"]["keep"]
    o, unit, batch = stage[keep], unit[keep], batch[keep]
    pcc = np.load(c.scratch_root() / "sprint12" / "equal_depth_controls" / f"{GEO}_thinned.npz")["pcc_x_degree"]
    out = {"registered": False, "series": GEO, "plan": "equal_depth_scores_2", "note": "made after the registered result was known; changes no outcome",
           "draws": {"registered draw": trend(stored["origins"]["score"], pcc, o, unit, batch, (0,))}, "batches": {}}
    print("registered draw", out["draws"]["registered draw"], flush=True)

    x, genes = c.counts(GEO)
    sets = np.load(c.sources(GEO)["signatures"])["a1_g200_sets"][:1]     # arm() scores sets too; one is enough here
    net, cols = plan.origins_network(plan.read_network(), genes, upper=False)
    for d in DRAWS:
        kept, xt = thin_counts(x, plan.DEPTH, (K_DRAW, c.sid_of(GEO), d))
        if not np.array_equal(kept, keep):
            raise SystemExit("another set of cells was kept")
        p = controls.arm(xt, genes, GEO, sets)[0]["pcc_x_degree"]
        out["draws"][f"new draw {d}"] = trend(plan.origins(xt, net, cols, 1), p, o, unit, batch, (d,))
        print("new draw", d, out["draws"][f"new draw {d}"], flush=True)
        del xt
    for j, (name, z) in enumerate(stored.items()):
        p = pcc if name == "origins" else z["primitive"]
        out["batches"][name] = {str(b): inside(z["score"][batch == b], p[batch == b], o[batch == b], (10 + j, i))
                                for i, b in enumerate(np.unique(batch))}
        print(name, out["batches"][name], flush=True)
    path = HERE / "results" / "origins_draws_batches.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
