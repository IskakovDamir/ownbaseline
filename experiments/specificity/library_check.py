#!/usr/bin/env python3
"""
library_check.py: does own_baseline.requirements return the registered numbers?

    python3 experiments/specificity/library_check.py            # every part, about 15 minutes
    python3 experiments/specificity/library_check.py --parts sets thin samples
    python3 experiments/specificity/library_check.py --parts floors --procs 4

The three requirements were computed on 22 November 2026 by the scripts of this directory.
This script computes them again for GSE106474 through the library and nothing else, gives
the library the registered keys, and compares the result with what was stored:

  sets      the 1,000 random 200-gene sets and their per-cell scores, against
            <scratch>/specificity/GSE106474_signatures.npz
  skill     their conditional skill on each primitive and jointly, against
            results/specificity_GSE106474.json: every stored quantile, and the conditional
            skill, percentile and 97.5th percentile of every row scored on all cells
  samples   the test over the 28 samples within batches, stratum-mean residual, for the same rows
  thin      the cells kept at 1,000, 500 and 2,000 counts and their detected genes, against
            <scratch>/specificity/GSE106474_thinned.npz, and their correlation with stage
  floors    the permutation floor of the first 50 sets on each primitive: the share above it
            and the stored quantiles of the floor

It is no new analysis: the series, the keys, the statistics and the stored answers are those
of PREREG.md. Set OWNBASELINE_SCRATCH and OWNBASELINE_DEPOSIT where the data lies elsewhere.
Writes results/library_check_GSE106474.json, one entry per comparison with the largest
absolute difference, and exits 1 if any difference exceeds 1e-12.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import gzip
import json
import platform
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from own_baseline import __version__  # noqa: E402
from own_baseline import requirements as rq  # noqa: E402
from own_baseline.paths import deposit_root, scratch_root  # noqa: E402

GEO, SID = "GSE106474", 0                       # SID: the series' place in common.SERIES
JOINT = ("detected_genes", "pcc_x_degree", "shannon_entropy", "log10_library_size")
ROWS = (("CytoTRACE", "cytotrace_v1", "detected_genes"), ("SR", "scent_sr", "pcc_x_degree"),       # analyse.FULL, in order
        ("ORIGINS", "origins", "pcc_x_degree"), ("StemFinder", "stemfinder", "stemfinder_cell_cycle_score"),
        ("CCAT", "scent_ccat", "pcc_x_degree"), ("MCE", "mce", "pcc_x_degree"),
        ("GCS", "cytotrace_gene_count_signature", "detected_genes"))
PARTS = ("sets", "skill", "samples", "thin", "floors")
RESULTS = HERE / "results"
OUT = RESULTS / f"library_check_{GEO}.json"
TOLERANCE = 1e-12


def table(path):
    with gzip.open(path, "rt", newline="") as fh:
        r = csv.reader(fh)
        head = next(r)
        rows = list(r)
    return {k: np.array([row[i] for row in rows]) for i, k in enumerate(head)}


def number(col):
    return np.array([float(v) if v != "" else np.nan for v in col])


def compare(name, stored, library):
    a, b = np.asarray(stored), np.asarray(library)
    if a.shape != b.shape:
        raise SystemExit(f"{name}: the stored file holds {a.shape}, the library returned {b.shape}")
    d = 0.0
    for lo in range(0, len(a), 2000):              # in blocks: the score matrix holds 39.5 million values
        d = max(d, float(np.max(np.abs(a[lo:lo + 2000].astype(float) - b[lo:lo + 2000].astype(float)))))
    print(f"{name:70s} {a.size:>11,} values   largest difference {d:.3g}", flush=True)
    return {"check": name, "values": int(a.size), "largest_difference": d}


def floors_of(task):
    k, sub, p, o = task
    return rq.permutation_floors(sub, o, p, n_draws=200, strata_seed=(rq.SEED, 5, SID, k), seed=(rq.SEED, 6, SID, k))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parts", nargs="+", choices=PARTS, default=list(PARTS))
    ap.add_argument("--procs", type=int, default=4, help="processes of the floors part, one per primitive")
    a = ap.parse_args()
    work = scratch_root() / "specificity"
    cells = table(deposit_root() / "datasets" / GEO / "cells.csv.gz")
    scores = table(deposit_root() / "scores" / f"{GEO}_scores.csv.gz")
    stored = json.loads((RESULTS / f"specificity_{GEO}.json").read_text())
    o = number(cells["ordinal"])
    frame = {k: number(cells[k]) for k in JOINT}
    frame["stemfinder_cell_cycle_score"] = number(scores["stemfinder_cell_cycle_score"])
    sample = np.array([b.rsplit("_", 1)[0] for b in cells["barcode"]])
    batch = np.array([s.split("_")[2][:3] for s in sample])
    done, seconds = {}, {}

    for part in a.parts:
        t0, out = time.time(), []
        if part == "sets":
            x = sp.load_npz(work / f"{GEO}_counts_csr.npz")
            sig = np.load(work / f"{GEO}_signatures.npz")
            universe = rq.gene_universe(x)
            out.append(compare("gene universe", sig["universe"], universe))
            sets = rq.draw_gene_sets(universe, seed=(rq.SEED, 1, SID, 200))
            out.append(compare("genes of the 1,000 random sets", sig["a1_g200_sets"], sets))
            xn, _ = rq.log_normalise(x)
            del x
            out.append(compare("per-cell scores of the 1,000 random sets", sig["a1_g200"], rq.score_gene_sets(xn, sets)))
            del xn
        elif part == "skill":
            control = np.load(work / f"{GEO}_signatures.npz")["a1_g200"]
            conds = {p: [frame[p]] for p in (*JOINT, "stemfinder_cell_cycle_score")}
            conds["joint"] = [frame[p] for p in JOINT]
            null = {}
            for c, covs in conds.items():
                null[c] = rq.control_skill(control, o, covs)
                q = stored["controls"]["a1_g200"][c]["conditional_skill"]["quantiles"]
                out.append(compare(f"random sets, quantiles of conditional skill, {c}", list(q.values()),
                                   [np.quantile(null[c], float(k)) for k in q]))
            old, new = [], []
            for name, col, prim in ROWS:
                r, v = stored["rows"][name], stored["rows"][name]["vs_controls"]["a1_g200"]
                s = number(scores[col])
                own = rq.conditional_skill(s, o, [frame[prim]])
                joint = rq.conditional_skill(s, o, conds["joint"])
                one, four = rq.place_among_controls(own, null[prim]), rq.place_among_controls(joint, null["joint"])
                old += [r["conditional_skill"], v["percentile"], v["control_p975"], v["exceeds_p975"],
                        r["conditional_skill_joint"], v["joint_percentile"], v["joint_control_p975"], v["joint_exceeds_p975"]]
                new += [own, one["percentile"], one["control_p975"], one["exceeds_p975"],
                        joint, four["percentile"], four["control_p975"], four["exceeds_p975"]]
            out.append(compare("seven rows: value, percentile, 97.5th, verdict, own and joint", old, new))
        elif part == "samples":
            keys = ("S", "tau", "p_two_sided", "samples", "samples_dropped", "batches", "pairs")
            for field, bt, stream in (("sample_test", batch, 8), ("sample_test_no_batch_strata", None, 9)):
                old, new = [], []
                for ri, (name, col, prim) in enumerate(ROWS):
                    r = rq.stratum_residual(number(scores[col]), o, frame[prim], seed=(rq.SEED, 7, SID, 0, ri))
                    t = rq.sample_trend_test(r, sample, o, bt, n_perm=100_000, seed=(rq.SEED, stream, SID, 0, ri))
                    old += [stored["rows"][name][field][k] for k in keys]
                    new += [t[k] for k in keys]
                out.append(compare(f"seven rows over 28 samples, {'within batches' if bt is not None else 'no batch strata'}", old, new))
        elif part == "thin":
            x = sp.load_npz(work / f"{GEO}_counts_csr.npz")
            th = np.load(work / f"{GEO}_thinned.npz")
            for depth in (1000, 500, 2000):
                keep, xt = rq.thin_counts(x, depth, seed=(rq.SEED, 4, SID, depth))
                out.append(compare(f"cells kept at {depth:,} counts", th[f"keep_{depth}"], keep))
                genes = rq.detected_genes(xt)
                out.append(compare(f"detected genes at {depth:,} counts", th[f"genes_{depth}"], genes))
                out.append(compare(f"gene count with stage at {depth:,} counts",
                                   [stored["depth"]["thinned"][str(depth)]["spearman_detected_genes_with_stage"]],
                                   [float(spearmanr(genes, o[keep]).statistic)]))
        else:
            control = np.load(work / f"{GEO}_signatures.npz")["a1_g200"]
            pf = stored["controls_permutation_floor"]
            sub = control[:, :pf["controls"]].copy()
            del control
            with Pool(a.procs) as pool:
                floors = pool.map(floors_of, [(k, sub, frame[p], o) for k, p in enumerate(JOINT)], chunksize=1)
            for p, fl in zip(JOINT, floors):
                cs = rq.control_skill(sub, o, [frame[p]])
                ref = pf["by_primitive"][p]
                out.append(compare(f"permutation floor of the first {pf['controls']} sets, {p}",
                                   [ref["fraction_above"], *ref["floor_quantiles"].values()],
                                   [np.mean(cs > fl), *(np.quantile(fl, float(q)) for q in ref["floor_quantiles"])]))
        done[part], seconds[part] = out, round(time.time() - t0, 1)

    prior = json.loads(OUT.read_text()) if OUT.is_file() else {"parts": {}}
    for part in done:
        prior["parts"][part] = {"seconds": seconds[part], "comparisons": done[part]}
    prior.update(series=GEO, against=f"results/specificity_{GEO}.json, locked at {stored['locked_at_commit'][:7]}",
                 own_baseline=__version__, python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    OUT.write_text(json.dumps(prior, indent=1) + "\n")
    worst = max(c["largest_difference"] for part in done.values() for c in part)
    print(f"largest difference over all comparisons: {worst:.3g}")
    return 0 if worst <= TOLERANCE else 1


if __name__ == "__main__":
    raise SystemExit(main())
