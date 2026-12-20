#!/usr/bin/env python3
"""
Two numbers that the correction of CytoTRACE made necessary. Not registered; they change no outcome.

    python3 experiments/cytotrace_r_check/supplement.py

exact_p: the exact two-sided permutation p of CytoTRACE's trend over units with gene count removed, beside that of the
    registered 100,000 permutations. Permuting the stage labels of the units of a stratum gives Kendall's S the
    distribution of (pairs of different stage) - 2 x (inversions of a multiset), a q-multinomial coefficient, and the
    strata are independent. It assumes that no two units of a stratum have the same mean residual.
ceiling: how close any 200 genes outside CytoTRACE's signature can come to its mean expression, on the data sets where
    the plan of `matched_controls` found its matched sets inadequate.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent / "specificity"), str(HERE.parents[1])]
import sprint12_common as c  # noqa: E402
from common import lognorm  # noqa: E402

MATCHED = HERE.parents[1] / "data" / "scratch" / "sprint12" / "matched_controls"
SETS_OF, MIN_CELLS = 200, 5


def q_factorial(n):
    """Coefficients of [n]_q! : the permutations of n things by their number of inversions."""
    out = [1]
    for k in range(2, n + 1):
        out = [sum(out[i - j] for j in range(k) if 0 <= i - j < len(out)) for i in range(len(out) + k - 1)]
    return out


def divide(a, b):
    """Exact division of polynomials with integer coefficients, b monic in its lowest term."""
    a, out = list(a), []
    for i in range(len(a) - len(b) + 1):
        out.append(a[i])
        for j, v in enumerate(b):
            a[i + j] -= out[-1] * v
    assert not any(a), "not divisible"
    return out


def null_of_s(strata):
    """{S: number of arrangements} for strata given as arrays of unit stages."""
    total = {0: 1}
    for stages in strata:
        _, m = np.unique(stages, return_counts=True)
        ways = q_factorial(len(stages))
        for k in m:
            ways = divide(ways, q_factorial(int(k)))
        pairs, new = len(ways) - 1, {}
        for s, n in total.items():
            for inv, w in enumerate(ways):
                new[s + pairs - 2 * inv] = new.get(s + pairs - 2 * inv, 0) + n * w
        total = new
    return total


def exact_p(geo):
    kind = "breadth" if geo in c.SID else "specificity"
    t = json.loads((c.NOVEMBER / f"{kind}_{geo}.json").read_text())["rows"]["CytoTRACE"]["sample_test"]
    o, unit, batch = c.read_stage(geo)
    ids, first, size = np.unique(unit, return_index=True, return_counts=True)
    keep = size >= MIN_CELLS
    stage, stratum = o[first][keep], (np.zeros(len(o)) if batch is None else np.unique(batch, return_inverse=True)[1])[first][keep]
    null = null_of_s([stage[stratum == b] for b in np.unique(stratum)])
    s = int(round(t["S"]))
    assert (max(null) - s) % 2 == 0, f"{geo}: S and the pairs do not fit"
    p = sum(n for v, n in null.items() if abs(v) >= abs(s)) / sum(null.values())
    return {"S": s, "pairs": max(null), "tau": s / max(null), "stored_tau": t["tau"], "exact_p": p, "registered_p": t["p_two_sided"]}


def ceiling(geo):
    z = np.load(MATCHED / f"{geo}_matched.npz")
    x, _names = c.counts(geo)
    mean = np.asarray(lognorm(x)[0].mean(axis=0)).ravel()
    inside = np.zeros(len(mean), dtype=bool)
    inside[z["signature"]] = True
    ours, best = float(mean[inside].mean()), float(np.sort(mean[~inside])[-SETS_OF:].mean())
    drawn = float(np.median(mean[z["genes"]].mean(axis=1)))
    return {"signature": ours, "best_200_outside": best, "median_matched_set": drawn,
            "best_falls_short_percent": 100 * (1 - best / ours), "matched_falls_short_percent": 100 * (1 - drawn / ours)}


def main():
    checks = json.loads((HERE.parent / "matched_controls" / "blind_manifest.json").read_text())["checks"]
    out = {"note": " ".join(__doc__.split("\n\n")[0].split()), "exact_p": {}, "ceiling": {}}
    for geo in ("GSE106474", "GSE112294", "GSE169210", "GSE223922", "GSE223922b"):
        out["exact_p"][geo] = exact_p(geo)
        print(geo, out["exact_p"][geo], flush=True)
    for geo in (g for g, x in checks.items() if not x["balance"]["adequate"]):
        r = out["ceiling"][geo] = ceiling(geo)
        assert abs(r["matched_falls_short_percent"] + checks[geo]["balance"]["mean_expression"]["difference_percent"]) < 0.01, geo
        print(geo, r, flush=True)
    (HERE / "results" / "supplement.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
