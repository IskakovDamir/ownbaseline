#!/usr/bin/env python3
"""
matched_controls.py: random gene sets matched to CytoTRACE's signature on detection and expression.

    python3 experiments/matched_controls/matched_controls.py blind --procs 4
    python3 experiments/matched_controls/matched_controls.py analyse --procs 8
    python3 experiments/matched_controls/matched_controls.py --dry-run --procs 2

Plan: PREREG_matched_controls.md. `blind` finds the 200 signature genes, draws 1,000 matched sets per
data set by nearest neighbours, scores them, reports the balance, and passes the first 150 sets
through the CytoTRACE pipeline on three data sets. It writes <data set>_matched.npz under
data/scratch/sprint12/matched_controls/:

    signature (200), gcs         the signature genes and the signature's value per cell
    genes (1,000 x 200), sets    the matched sets and their mean log-normalised expression, cells x 1,000
    pipeline (cells x 150)       matched sets after similarity, regression and diffusion

results/matched_controls.json         balance, distributions, rows, verdicts
results/matched_controls_values.npz   <data set>|sets|<covariates>, <data set>|pipeline|<covariates>, <data set>|floor
"""
import json
import sys
import time
from itertools import islice
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import sprint12_common as c  # noqa: E402
from common import lognorm  # noqa: E402
from controls import MIN_CELLS, census, cytotrace_pipeline, gene_count_signature, gene_set_mean  # noqa: E402
from own_baseline.conditional_null import m_for, strata_1d  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402
from stats import conditional_skill  # noqa: E402

SETS, FLOOR_SETS, PIPELINE_SETS, NEAREST, LIMIT_PERCENT = 1000, 200, 150, 10, 10
SAME = 1e-6                       # the rerun signature and CytoTRACE against the stored ones; November's own reruns differ by 0
COUNT = "detected_genes"
COVS = {"gene_count": (COUNT,), "joint": c.JOINT}
Z1, Z2, XE, MM, S1, S2 = "GSE106474", "GSE112294", "GSE113074", "GSE169210", "GSE223922", "GSE223922b"
PIPELINE = (Z1, Z2, S1)
K_SETS, K_STRATA, K_FLOOR = 1220, 1221, 1222                             # random streams of this plan


# ---------------------------------------------------------------------------------------
# Blind stage
# ---------------------------------------------------------------------------------------
def neighbours(detection, expression, universe, signature):
    """
    For every signature gene the other genes of the universe, closest first, on detection rate and mean
    expression, each divided by its standard deviation over the universe. Kept as far as a draw can reach.
    """
    at = np.column_stack([v / v[universe].std() for v in (detection, expression)])
    free = np.setdiff1d(universe, signature)
    reach = len(signature) - 1 + NEAREST              # at most 199 genes are taken before the ten closest are read
    return np.stack([free[np.argsort(((at[free] - at[g]) ** 2).sum(axis=1), kind="stable")[:reach]] for g in signature])


def matched_sets(near, m, key):
    """m sets: signature genes in random order, each replaced by one of the 10 closest genes the set does not hold yet."""
    out, rows = np.empty((m, len(near)), dtype=int), near.tolist()
    for j in range(m):
        rng, taken = c.rng_for(*key, j), set()
        for i in rng.permutation(len(rows)):
            closest = list(islice((g for g in rows[i] if g not in taken), NEAREST))
            taken.add(closest[rng.integers(len(closest))])
        out[j] = sorted(taken)
    return out


def balance(detection, expression, signature, genes, near):
    """The median matched set against the signature, adequate within 10 percent on both, and how small the pool is."""
    out = {}
    for name, v in (("detection_rate", detection), ("mean_expression", expression)):
        sig, med = float(v[signature].mean()), float(np.median(v[genes].mean(axis=1)))
        out[name] = {"signature": sig, "median_matched_set": med, "difference_percent": 100 * (med / sig - 1)}
    holds = np.zeros((len(genes), len(detection)), dtype=np.float32)
    holds[np.arange(len(genes))[:, None], genes] = 1
    shared = (holds @ holds.T)[np.triu_indices(len(genes), 1)] / genes.shape[1]
    return out | {"adequate": all(abs(v["difference_percent"]) <= LIMIT_PERCENT for v in out.values()),
                  "distinct_candidates": len(np.unique(near[:, :NEAREST])), "distinct_genes_drawn": len(np.unique(genes)),
                  "median_share_of_genes_two_sets_have_in_common": float(np.median(shared))}


def through_pipeline(a, vals, procs, ckpt, tag, size=50):
    """cytotrace_pipeline on every column, fifty at a time; each column is regressed and diffused on its own."""
    todo, t0 = ckpt.todo(size), time.time()
    for k, sl in enumerate(todo, 1):
        ckpt.t = time.time()
        ckpt.v[:, sl] = cytotrace_pipeline(a, vals[:, sl], procs)
        ckpt.save()
        print(f"  {tag}: sets {sl.start} to {sl.stop - 1}, {time.time() - t0:.0f} s, {(time.time() - t0) / k * (len(todo) - k) / 60:.1f} min left here", flush=True)
    return ckpt.v


def rerun(geo, name, now, stored):
    """The largest difference of a rerun score from the stored one. No manifest lists the cached counts: this shows that they are the ones November scored."""
    gap = float(np.max(np.abs(now - stored)))
    if not gap <= SAME:
        raise SystemExit(f"{geo}: the rerun {name} differs from the stored one by up to {gap}; these are not the counts or not the pipeline of November")
    return gap


def build(run, geo):
    x, names = c.counts(geo, run.n)
    detected_in = np.asarray((x > 0).sum(axis=0)).ravel()
    gc = np.asarray((x > 0).sum(axis=1)).ravel().astype(np.float64)
    a, expressed = census(x, list(names)[:x.shape[1]])          # the matrix of CytoTRACE; the sets are scored on the one of the primitives
    gcs, signature = gene_count_signature(a, expressed)
    xn, _ = lognorm(x)
    del x
    detection, expression = detected_in / len(gc), np.asarray(xn.mean(axis=0)).ravel()
    near = neighbours(detection, expression, np.flatnonzero(detected_in >= MIN_CELLS), signature)
    genes = matched_sets(near, 12 if run.dry else SETS, (K_SETS, c.sid_of(geo)))
    chk = {"cells": len(gc), "balance": balance(detection, expression, signature, genes, near)}
    out = {"signature": signature, "gcs": gcs, "genes": genes, "sets": c.score_sets(xn, genes)}
    stored = c.raw_scores(geo)
    if not run.dry:
        chk["signature_max_abs_diff_vs_november"] = rerun(geo, "signature", gcs, stored["GCS"])
    if geo in PIPELINE:                          # column 0 is the signature itself, to check the rerun against the stored score
        some = genes[:3 if run.dry else PIPELINE_SETS]
        vals = np.column_stack([gcs, gene_set_mean(a, some)])
        ckpt = c.Checkpoint(run.work / "checkpoints" / f"{geo}_{run.code}.npz", vals.shape)
        done = through_pipeline(a, vals, run.procs, ckpt, f"{geo} pipeline")
        out["pipeline"] = done[:, 1:].astype(np.float32)
        if not run.dry:
            chk["cytotrace_max_abs_diff_vs_november"] = rerun(geo, "CytoTRACE", done[:, 0], stored["CytoTRACE"])
    return out | {"checks": json.dumps(chk)}


def blind(run):
    outputs, reads, inputs, checks = [], [], [], {}
    for geo in run.series(c.GEOS):
        c.wait_for_mount()
        outputs.append(run.kept(geo, "matched") or run.write_blind(geo, "matched", build(run, geo)))
        checks[geo] = json.loads(str(np.load(outputs[-1])["checks"]))
        print(geo, json.dumps(checks[geo]), flush=True)
        src = c.sources(geo)
        reads += [src[k] for k in ("cells", "labels", "scores", "november")]
        inputs.append(src["counts"])
    run.write_manifest(outputs, reads, inputs, checks)


# ---------------------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------------------
def analyse(run):
    res, values = {"draws": 10 if run.dry else 200, "data_sets": {}}, {}
    checks = json.loads(run.manifest.read_text())["checks"]
    with Pool(run.procs) as pool:
        for geo in run.series(c.GEOS):
            c.wait_for_mount()
            d = res["data_sets"][geo] = {**checks[geo], "direction": {}, "rows": {"signature": {}, "CytoTRACE": {}}}
            try:
                read(run, pool, geo, d, res["draws"], values)
            except c.OutOfTime as e:
                d["stopped_at"] = str(e)
            print(geo, json.dumps(d), flush=True)
    good = sum(d["balance"]["adequate"] for d in res["data_sets"].values())
    res["adequately_matched"], res["question_stays_open"] = good, good < 4
    res["predictions"] = predictions(res["data_sets"])
    run.write_result(res, values)


def read(run, pool, geo, d, draws, values):
    """Fills `d` as it goes, so that what is finished at the stopping time counts."""
    z, sid, frame = dict(np.load(run.work / f"{geo}_matched.npz")), c.sid_of(geo), c.primitives(geo, run.n)
    o = run.stage(geo)[0]
    was = run.november(geo).get("rows", {})          # the same skills as November stored them, to see that cells and stages are lined up
    for cond, qs in COVS.items():
        covs = [frame[q] for q in qs]
        for family, row, score, name in (("sets", "signature", z["gcs"], "GCS"), ("pipeline", "CytoTRACE", c.raw_scores(geo)["CytoTRACE"][:run.n], "CytoTRACE")):
            if family in z:
                v = c.skills(pool, run.checkpoint(f"{geo}|{family}|{cond}", (z[family].shape[1],)), z[family], covs, o, f"{geo} {family} {cond}")
                values[f"{geo}|{family}|{cond}"] = v
                d["rows"][row][cond] = c.against(conditional_skill(score, covs, o), v)
                d["rows"][row][cond]["above_every_set"] = d["rows"][row][cond]["at_or_above_the_score"] == 0
                d["direction"][row] = {"spearman_with_stage": (rho := float(spearmanr(score, o).statistic)), **c.direction(rho)}
                d["rows"][row][cond]["november"] = was.get(name, {}).get("conditional_skill" + ("_joint" if cond == "joint" else ""))
    k = min(FLOOR_SETS, z["sets"].shape[1])
    labels = strata_1d(frame[COUNT], m_for(len(o)), c.rng_for(K_STRATA, sid))
    fl = values[f"{geo}|floor"] = c.perm_floors(pool, run.checkpoint(f"{geo}|floor", (k,)), z["sets"][:, :k], frame[COUNT], o, labels,
                                                (K_FLOOR, sid), draws, f"{geo} floor")
    d["above_floor"] = c.share(int(np.sum(values[f"{geo}|sets|gene_count"][:k] > fl)), k)


def predictions(d):
    void = {g: "poorly matched" for g, v in d.items() if not v["balance"]["adequate"]}
    only = lambda yes, among=c.GEOS: {g: g in yes for g in among}  # noqa: E731
    seen = lambda row, cond, how: {g: v["rows"][row][cond][how] for g, v in d.items() if cond in v["rows"][row]}  # noqa: E731
    rows = c.score_rows("K1", "more than half of the first 200 matched sets are above the floor on gene count", only(c.GEOS),
                        {g: v["above_floor"]["share"] > 0.5 for g, v in d.items() if "above_floor" in v}, void)
    for pid, row, cond, yes, among in (("K2", "signature", "gene_count", (Z1, Z2), c.GEOS), ("K3", "signature", "joint", (Z1, Z2, XE), c.GEOS)):
        rows += c.score_rows(pid, f"the signature exceeds the matched sets, {cond.replace('_', ' ')}", only(yes, among), seen(row, cond, "exceeds"), void)
    for pid, cond, yes in (("K4", "gene_count", PIPELINE), ("K5", "joint", (Z1, Z2))):
        rows += c.score_rows(pid, f"CytoTRACE lies above all {PIPELINE_SETS} matched sets in its own pipeline, {cond.replace('_', ' ')}", only(yes, PIPELINE),
                             seen("CytoTRACE", cond, "above_every_set"), void)
    return rows


if __name__ == "__main__":
    c.main(__doc__, HERE, blind, analyse)
