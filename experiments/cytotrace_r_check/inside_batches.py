#!/usr/bin/env python3
"""
CytoTRACE among the 150 matched sets of `matched_controls`, inside each batch and each experiment.

    python3 experiments/cytotrace_r_check/inside_batches.py

Not registered. Reviewers made these checks on 19 December 2026 with scripts that were not kept, on the earlier port
of CytoTRACE (PREREG_errata_2026_12.md, `matched_controls`, items 7 and 8). Here they are made again on the steps of
the authors' R function, so that what the paper says about them can be repeated. They change no verdict.

Both sides come from the blind files of `matched_controls`: the stored score, and the matched sets that went through
CytoTRACE's own pipeline. Conditional skill is computed on the cells of one batch alone. `without_smoothing` puts
CytoTRACE beside the unsmoothed matched sets on all cells, from the values of the registered analysis.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent / "specificity"), str(HERE.parents[1])]
import sprint12_common as c  # noqa: E402
from stats import conditional_skill  # noqa: E402

BLIND = HERE.parents[1] / "data" / "scratch" / "sprint12" / "matched_controls"
PLAN = HERE.parent / "matched_controls" / "results"
COVS = {"gene_count": ("detected_genes",), "joint": c.JOINT}
MIN_CELLS, MIN_STAGES = 200, 2


def inside(score, sets, frame, o, group):
    out = {}
    for g in np.unique(group):
        at = np.flatnonzero(group == g)
        stages = len(np.unique(o[at]))
        if len(at) < MIN_CELLS or stages < MIN_STAGES:
            out[str(g)] = {"cells": len(at), "stages": stages, "read": False}
            continue
        row = out[str(g)] = {"cells": len(at), "stages": stages, "read": True}
        for cond, qs in COVS.items():
            covs = [frame[q][at] for q in qs]
            v = np.array([conditional_skill(sets[at, j], covs, o[at]) for j in range(sets.shape[1])])
            row[cond] = c.against(conditional_skill(score[at], covs, o[at]), v)
        print(g, {k: row[k]["at_or_above_the_score"] for k in COVS}, len(at), "cells", flush=True)
    return out


def main():
    res = {"note": __doc__.strip().split("\n\n")[2], "inside": {}, "without_smoothing": {}}
    for geo, name in (("GSE106474", "batch"), ("GSE223922", "experiment")):
        o, _, batch = c.read_stage(geo)
        group = batch if name == "batch" else c.read_labels(c.paths(geo)["labels"])["batch2"]
        sets = np.load(BLIND / f"{geo}_matched.npz")["pipeline"]
        res["inside"][geo] = {"group": name, "sets": sets.shape[1],
                              "groups": inside(c.raw_scores(geo)["CytoTRACE"], sets, c.primitives(geo), o, np.asarray(group))}
    values = np.load(PLAN / "matched_controls_values.npz")
    for geo in ("GSE223922", "GSE223922b"):
        o, frame, score = c.read_stage(geo)[0], c.primitives(geo), c.raw_scores(geo)["CytoTRACE"]
        res["without_smoothing"][geo] = {cond: c.against(conditional_skill(score, [frame[q] for q in qs], o), values[f"{geo}|sets|{cond}"])
                                         for cond, qs in COVS.items()}
        print(geo, "without smoothing", {k: v["at_or_above_the_score"] for k, v in res["without_smoothing"][geo].items()}, flush=True)
    (HERE / "results" / "inside_batches.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
