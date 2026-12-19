#!/usr/bin/env python3
"""
equal_depth_scores_2.py: ORIGINS and StemFinder when every cell has 1,000 counts.

    python3 experiments/equal_depth_scores_2/equal_depth_scores_2.py blind --procs 4
    python3 experiments/equal_depth_scores_2/equal_depth_scores_2.py analyse --procs 4
    python3 experiments/equal_depth_scores_2/equal_depth_scores_2.py --dry-run --procs 2

Plan: PREREG_equal_depth_scores_2.md and ../PREREG_common_rules_2026_12.md. `blind` applies each
runner at raw depth and compares it with the deposit's column. Only a runner that reaches its
registered Spearman correlation is applied to the 1,000-count draw of November. ORIGINS is the
audit's x'Ax (experiments/track4, experiments/fix3) on the authors' own network. StemFinder is
experiments/w5_new_rows/score_stemfinder.R, unchanged, with its data root moved to this plan's
scratch folder, so nothing under data/runs/w5_new_rows is written; R gets neutral cell names, because
the barcodes of GSE106474 spell out the stage. Whether a row is void is decided here, without labels.
A dry run compares nothing with the deposit: that comparison is part of the plan. With --series it
leaves the rows of the other data set void.

data/scratch/sprint12/equal_depth_scores_2/<data set>_origins.npz, _stemfinder_raw.npz, _stemfinder.npz
results/equal_depth_scores_2.json         rows and verdicts
results/equal_depth_scores_2_values.npz   <data set>|<covariates>|skill of the 1,000 sets, <data set>|<score>|floor_draws
"""
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import rdata
import scipy.sparse as sp
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
W5 = HERE.parent / "w5_new_rows"
CONTROLS = HERE.parent / "equal_depth_controls"
sys.path[:0] = [str(HERE.parent), str(CONTROLS), str(W5)]
import sprint12_common as c  # noqa: E402
from breadth_analyse import sample_trend_test, supported  # noqa: E402
from controls import thin_counts  # noqa: E402
from own_baseline.conditional_null import cs_value, m_for, permute_within, strata_1d  # noqa: E402
from prepare_inputs import write_csc  # noqa: E402
from stats import conditional_skill, residual  # noqa: E402

DEPTH, DRAWS, CHUNK, MIN_MARKERS = 1000, 200, 2000, 41
Z, X = "GSE106474", "GSE113074"
SERIES_OF = {"origins": (Z, X), "stemfinder": (Z,)}
PRIMITIVE = {"origins": "pcc_x_degree", "stemfinder": "stemfinder_cell_cycle_score"}
MIN_FIDELITY = {"origins": 0.999, "stemfinder": 0.99}
AUTHORS_SIGN = {"origins": -1, "stemfinder": 1}                         # ORIGINS is high in potent cells, StemFinder in differentiated ones
JOINT3 = ("detected_genes", "pcc_x_degree", "shannon_entropy")          # library size is constant at equal depth
# danielasenraoka/ORIGINS, data/differentiation_edges.rda, MIT licence, (c) 2022 Daniela Senra
NETWORK = c.scratch_root() / "sprint12" / "origins" / "differentiation_edges.rda"
NETWORK_SHA256 = "7e03fc9c61b08a2446915684622bda4533c92e356d57c7120ed6a829b268cfe5"
NETWORK_ROWS = 191_072                                                  # the package's own man page; 95,536 undirected edges, 3,386 genes
STEMFINDER_SRC = c.REPO / "data" / "runs" / "w5_new_rows" / "src" / "stemfinder"
SRC_FILES = ("R/run_stemFinder.R", "R/gene_set_score.R", "data/s_genes_human.rda", "data/g2m_genes_human.rda")
# locked and hashed with this plan: the plan it leans on, and the code of another folder that it runs
BORROWED = [CONTROLS / "PREREG_equal_depth_controls.md", *(W5 / f for f in ("prepare_inputs.py", "w5_io.R", "score_stemfinder.R"))]
LATE, UNFAITHFUL, OTHER_DRAW = "not finished by the stopping time", "below the registered fidelity at raw depth", "the thinning draw is not November's"
K_STRATA, K_FLOOR, K_UNIT = 1250, 1251, 1252                            # random streams of this plan


# ---------------------------------------------------------------------------------------
# ORIGINS
# ---------------------------------------------------------------------------------------
def read_network():
    """The edge list ORIGINS ships (MIT licence), as (gene, gene) pairs, after its hash and length are checked."""
    if c.sha256(NETWORK) != NETWORK_SHA256:
        raise SystemExit(f"{NETWORK} is not the file downloaded on 19 December 2026")
    df = rdata.read_rda(NETWORK)["differentiation_edges"]
    if len(df) != NETWORK_ROWS:
        raise SystemExit(f"the ORIGINS network has {len(df)} rows, its documentation says {NETWORK_ROWS}")
    return list(zip(df.iloc[:, 0].astype(str), df.iloc[:, 1].astype(str)))


def origins_network(edges, genes, upper):
    """Symmetric 0/1 adjacency on the network genes the series has, and their columns, as the audit built them."""
    col = {}
    for j, g in enumerate(genes):
        col.setdefault(g.upper() if upper else g, j)
    names = [g for g in sorted({g for e in edges for g in e}) if g in col]
    pos = {g: i for i, g in enumerate(names)}
    pairs = np.array([(pos[a], pos[b]) for a, b in edges if a in pos and b in pos and a != b])
    a = sp.coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(names), len(names)))
    return ((a + a.T) > 0).astype(np.float64).tocsr(), np.array([col[g] for g in names])


_NET = {}


def _net_init(a):
    _NET["a"] = a


def _activity_block(args):
    counts, scale = args
    e = counts.toarray().astype(np.float64) * scale[:, None]
    return np.sum(e * (e @ _NET["a"]), axis=1)


def origins(x, a, cols, procs):
    """Per cell, the sum over edges of the product of the two genes' expression, scaled to [0, 1] over the cells."""
    lib = np.asarray(x.sum(axis=1)).ravel().astype(np.float64)
    scale = np.median(lib[lib > 0]) / np.where(lib > 0, lib, 1.0)
    sub = x[:, cols].tocsr()
    blocks = ((sub[i:i + CHUNK], scale[i:i + CHUNK]) for i in range(0, x.shape[0], CHUNK))
    with Pool(procs, initializer=_net_init, initargs=(a,)) as pool:
        raw = np.concatenate(list(pool.imap(_activity_block, blocks)))
    return (raw - raw.min()) / (raw.max() - raw.min())


# ---------------------------------------------------------------------------------------
# StemFinder
# ---------------------------------------------------------------------------------------
def stemfinder_inputs(root, name, x, genes):
    """The R wrapper's input files, through the writer of w5_new_rows, and the authors' four files under the moved root."""
    write_csc(root / "w5_new_rows" / "inputs" / name, x, genes, [f"cell_{i:07d}" for i in range(x.shape[0])])
    for f in SRC_FILES:
        dest = root / "w5_new_rows" / "src" / "stemfinder" / f
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(STEMFINDER_SRC / f, dest)


def stemfinder(root, name, n):
    """Run the wrapper on inputs/<name>. Returns its three columns and what it says about the run."""
    print(f"  StemFinder {name}: R started, about {23 * n / 39_505:.0f} min by the audit's log", flush=True)
    subprocess.run(["Rscript", str(W5 / "score_stemfinder.R"), name], check=True, env={**os.environ, "OWNBASELINE_DATA_ROOT": str(root)})
    out = root / "w5_new_rows" / "scores" / name
    with open(out / "stemfinder.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if [r["cell"] for r in rows] != [f"cell_{i:07d}" for i in range(n)]:
        raise SystemExit(f"StemFinder {name}: the cells came back in another order")
    info = dict(ln.split("\t", 1) for ln in (out / "stemfinder_info.txt").read_text().splitlines())
    return {k: np.array([float(r[k].replace("NA", "nan")) for r in rows]) for k in ("stemfinder", "stemfinder_raw", "cc_gene_set_score")}, info


# ---------------------------------------------------------------------------------------
# Blind stage
# ---------------------------------------------------------------------------------------
def fidelity(run, geo, score, values):
    """The raw-depth rerun against the deposit's column. The score file holds no label."""
    out = {"cells": len(values), "registered_minimum": MIN_FIDELITY[score], "spearman_vs_deposit": None, "reached": True}
    if not run.dry:
        stored = c.columns(c.sources(geo)["scores"], [score])[score]
        out["spearman_vs_deposit"] = float(spearmanr(values, stored).statistic)
        out["max_abs_diff"] = float(np.max(np.abs(values - stored)))
        out["reached"] = bool(out["spearman_vs_deposit"] >= out["registered_minimum"])
    print(f"  {score} {geo} at raw depth: {json.dumps(out)}", flush=True)
    return out


def is_november_draw(keep, xt, november, n):
    """The gate: kept cells and detected genes of the first n cells, element by element."""
    first = november["keep_1000"] < n
    return (np.array_equal(keep, november["keep_1000"][first])
            and np.array_equal(np.asarray((xt > 0).sum(axis=1)).ravel(), november["genes_1000"][first]))


def thinned(geo, x):
    """The kept cells and the 1,000-count matrix of November's draw, and whether they pass the gate."""
    keep, xt = thin_counts(x, DEPTH, (4, c.sid_of(geo), DEPTH))
    return keep, xt, is_november_draw(keep, xt, np.load(c.sources(geo)["thinned"]), x.shape[0])


def unusable(score, markers=None):
    """Why a computed score is void under the plan, or None."""
    if not np.all(np.isfinite(score)) or np.ptp(score) == 0:
        return "constant, or missing for a cell"
    if markers is not None and markers < MIN_MARKERS:
        return f"{markers} markers used, fewer than {MIN_MARKERS}"
    return None


def blind_origins(run, geo):
    x, genes = c.counts(geo, run.n)
    a, cols = origins_network(read_network(), genes, upper=geo == X)
    out = {"raw": origins(x, a, cols, run.procs)}
    fid = fidelity(run, geo, "origins", out["raw"])
    void = None if fid["reached"] else UNFAITHFUL
    if void is None:
        out["keep"], xt, passed = thinned(geo, x)
        void = None if passed else OTHER_DRAW
    if void is None:
        out["score"] = origins(xt, a, cols, run.procs)
        void = unusable(out["score"])
    write(run, geo, "origins", out, {"void": void, "fidelity": fid, "network_genes": len(cols), "network_edges": a.nnz // 2})


def blind_stemfinder(run, geo):
    """Two R runs, one blind file each. The matrix is dropped before R starts, which needs about 7 GB on the full series."""
    root = run.work / "w5root"
    if not run.kept(geo, "stemfinder_raw"):
        x, genes = c.counts(geo, run.n)
        n = x.shape[0]
        stemfinder_inputs(root, f"{geo}_raw", x, genes)
        del x
        s, info = stemfinder(root, f"{geo}_raw", n)
        write(run, geo, "stemfinder_raw", {"raw": s["stemfinder"]}, {"fidelity": fidelity(run, geo, "stemfinder", s["stemfinder"]), "run": info})
    raw, fid = np.load(run.kept(geo, "stemfinder_raw"))["raw"], checks_of(run.kept(geo, "stemfinder_raw"))["fidelity"]
    if not fid["reached"]:
        return write(run, geo, "stemfinder", {"raw": raw}, {"void": UNFAITHFUL, "fidelity": fid})
    x, genes = c.counts(geo, run.n)
    keep, xt, passed = thinned(geo, x)
    if not passed:
        return write(run, geo, "stemfinder", {"raw": raw}, {"void": OTHER_DRAW, "fidelity": fid})
    stemfinder_inputs(root, f"{geo}_thin", xt, genes)
    del x, xt
    s, info = stemfinder(root, f"{geo}_thin", len(keep))
    write(run, geo, "stemfinder", {"raw": raw, "keep": keep, "score": s["stemfinder"], "primitive": s["cc_gene_set_score"]},
          {"void": unusable(s["stemfinder"], int(info["n_markers"])), "fidelity": fid, "run": info})


def write(run, geo, part, arrays, checks):
    print(f"{geo} {part}: {json.dumps(checks)}", flush=True)
    run.write_blind(geo, part, {**arrays, "checks": json.dumps(checks)})


def checks_of(path):
    return json.loads(str(np.load(path)["checks"]))


def blind(run):
    for score, step in (("origins", blind_origins), ("stemfinder", blind_stemfinder)):
        for geo in run.series(SERIES_OF[score]):
            c.wait_for_mount()                       # before kept(): on a dropped volume a finished file looks missing
            if run.kept(geo, score):
                print(f"{score} {geo}: finished by an earlier call", flush=True)
            elif not run.dry and datetime.now(timezone.utc) >= c.STOP:
                print(f"{score} {geo}: {LATE}, its rows are void", flush=True)
            else:
                step(run, geo)
    if run.dry:
        for geo in run.series((Z, X)):
            dry_controls(run, geo)
    outputs = [p for geo in (Z, X) for part in ("origins", "stemfinder_raw", "stemfinder") if (p := run.kept(geo, part))]
    src = [c.sources(geo) for geo in (Z, X)]
    inputs = [s[k] for s in src for k in ("counts", "thinned", "scores")] + [NETWORK, *(STEMFINDER_SRC / f for f in SRC_FILES)]
    run.write_manifest(outputs, [s["labels"] for s in src], inputs, {p.stem: checks_of(p) for p in outputs})


# ---------------------------------------------------------------------------------------
# The thinned controls: the only place that knows how equal_depth_controls stores them
# ---------------------------------------------------------------------------------------
def controls_at(run):
    """(folder of the arrays, blind manifest that holds their hashes)"""
    if run.dry:
        return run.work / "controls", run.work / "controls" / "blind_manifest.json"
    return run.work.parent / "equal_depth_controls", CONTROLS / "blind_manifest.json"


def lock_controls(run):
    """
    The shared lock does not see the other plan's manifest. It must be committed, and its hash enters the checkpoint key,
    so that skills of other sets are never picked up. Returns what the result says about the controls; `files` holds the
    hashes of the two thinned files, checked before either is read.
    """
    manifest = controls_at(run)[1]
    rel = c.key_of(manifest)
    if not manifest.is_file() or not run.dry and (c.git("ls-files", "--", rel).strip() != rel or c.git("status", "--porcelain", "--", rel)):
        raise SystemExit(f"{rel} is missing, not committed, or changed since")
    sha, files = c.sha256(manifest), json.loads(manifest.read_text())["files"]
    run.code = hashlib.sha256((run.code + sha).encode()).hexdigest()[:12]
    return {"manifest": rel, "manifest_sha256": sha, "manifest_commit": None if run.dry else c.git("log", "-1", "--format=%H", "--", rel).strip(),
            "files": {name: files[name]["sha256"] for name in (f"{Z}_thinned.npz", f"{X}_thinned.npz") if name in files}}


def thinned_controls(run, geo, controls):
    """keep, the three primitives and a1_g200 (cells x 1,000 sets) of the thinned arm, after the hash check."""
    path = controls_at(run)[0] / f"{geo}_thinned.npz"
    if path.name not in controls["files"] or c.sha256(path) != controls["files"][path.name]:
        raise SystemExit(f"{path} is not the file hashed in {controls['manifest']}")
    z = np.load(path)
    if z["a1_g200"].shape != (len(z["keep"]), 12 if run.dry else 1000):
        raise SystemExit(f"{path} holds sets of shape {z['a1_g200'].shape}")
    return {k: z[k] for k in ("keep", *JOINT3, "a1_g200")}


def dry_controls(run, geo):
    """The dry run makes its own 12 sets, with the code and in the layout of equal_depth_controls."""
    from equal_depth_controls import arm
    x, genes = c.counts(geo, run.n)
    keep, xt, _ = thinned(geo, x)
    folder, manifest = controls_at(run)
    path = folder / f"{geo}_thinned.npz"
    c.save(path, keep=keep, **arm(xt, genes, geo, np.load(c.sources(geo)["signatures"])["a1_g200_sets"][:12])[0])
    files = json.loads(manifest.read_text())["files"] if manifest.is_file() else {}
    manifest.write_text(json.dumps({"files": files | {path.name: {"path": c.key_of(path), "sha256": c.sha256(path)}}}))


# ---------------------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------------------
def floor_draws(args):
    s, p, labels, o, key, draws = args
    return [cs_value(permute_within(s, labels, c.rng_for(*key, i)), [p], labels, o, "linear") for i in draws]


def direction(score, rho):
    """The shared rule: an exceedance is support for the score only in its authors' direction, at an absolute Spearman of 0.1 or more."""
    say = {1: "rises with stage", -1: "falls with stage"}
    return {"authors": say[AUTHORS_SIGN[score]], "observed": say[1 if rho >= 0 else -1],
            "an_exceedance_is_support": bool(rho * AUTHORS_SIGN[score] >= 0.1)}


def read_score(pool, score, s, p, covs, dist, o, unit, batch, key, n_draws, n_perm):
    """One score on one series. covs: covariates by reading; dist: the sets' conditional skill on the same covariates."""
    labels = strata_1d(p, m_for(len(o)), c.rng_for(K_STRATA, *key))
    draws = np.concatenate(pool.map(floor_draws, [(s, p, labels, o, (K_FLOOR, *key), range(n_draws)[d]) for d in c.chunks(n_draws, 10)], chunksize=1))
    cs, floor, rho = conditional_skill(s, [p], o), float(np.quantile(draws, 0.975)), float(spearmanr(s, o).statistic)
    row = {"cells": len(o), "spearman_with_stage": rho, "direction": direction(score, rho), "spearman_with_primitive": float(spearmanr(s, p).statistic),
           "conditional_skill": cs, "permutation_floor": floor, "clears": bool(cs > floor),
           **{k: c.against(conditional_skill(s, v, o), dist[k]) for k, v in covs.items()}}
    if unit is not None:
        t = sample_trend_test(residual(s, [p], o, labels, "stratum_mean"), unit, o, batch, n_perm=n_perm, rng=c.rng_for(K_UNIT, *key))
        row["trend_over_units"] = t | {"supported": supported({"t": t, "conditional_skill": cs}, "t")}
    return row, draws


def analyse(run):
    controls = lock_controls(run)
    checks = json.loads(run.manifest.read_text())["checks"]
    rows, values = {}, {}
    with Pool(run.procs) as pool:
        for geo in (Z, X):
            c.wait_for_mount()
            here = [s for s in SERIES_OF if geo in SERIES_OF[s]]
            for score in here:
                chk = checks.get(f"{geo}_{score}", {"void": LATE})
                rows[f"{geo}|{score}"] = {"void": chk["void"], "primitive": PRIMITIVE[score], "blind_checks": chk}
            here = [s for s in here if rows[f"{geo}|{s}"]["void"] is None]
            try:
                if here:
                    read_series(run, pool, geo, here, thinned_controls(run, geo, controls), rows, values)
            except c.OutOfTime:
                for tag in (f"{geo}|{s}" for s in here):
                    rows[tag]["void"] = None if "cells" in rows[tag] else LATE
    verdicts = predictions(rows)
    tally = Counter(v["verdict"] for v in verdicts)
    run.write_result({"depth": DEPTH, "controls": controls, "rows": rows, "predictions": verdicts, "tally": tally}, values)
    print("tally as stored, partly void predictions included:", json.dumps(tally), flush=True)       # the shared line above leaves them out


def read_series(run, pool, geo, scores, ctl, rows, values):
    stage, unit, batch = run.stage(geo)
    keep, sets, three = ctl["keep"], ctl["a1_g200"], [ctl[q] for q in JOINT3]
    o, unit_kept, batch_kept = (None if v is None else v[keep] for v in (stage, unit, batch))

    def skills(covs, name):
        values[f"{geo}|{name}|skill"] = v = c.skills(pool, run.checkpoint(f"{geo}|{name}", (sets.shape[1],)), sets, covs, o, f"{geo} {name}")
        return v
    for score in scores:
        z = np.load(run.work / f"{geo}_{score}.npz")
        if not np.array_equal(z["keep"], keep):
            raise SystemExit(f"{geo} {score}: the score and the controls hold other cells")
        if score == "stemfinder":         # the cell-cycle score joins the three primitives, for score and sets alike
            p = z["primitive"]
            covs = {"on_primitive": [p], "jointly": [*three, p], "three_primitives": three}
            dist = {"on_primitive": skills([p], PRIMITIVE[score]), "jointly": skills([*three, p], "three_and_cell_cycle"),
                    "three_primitives": skills(three, "three")}
        else:
            p = ctl[PRIMITIVE[score]]
            covs = {"on_primitive": [p], "jointly": three}
            dist = {"on_primitive": skills([p], PRIMITIVE[score]), "jointly": skills(three, "three")}
        tag = f"{geo}|{score}"
        row, values[f"{tag}|floor_draws"] = read_score(pool, score, z["score"], p, covs, dist, o, unit_kept, batch_kept,
                                                       (c.sid_of(geo), list(SERIES_OF).index(score)), 20 if run.dry else DRAWS, 1000 if run.dry else 100_000)
        rows[tag] |= {"spearman_with_stage_at_raw_depth": float(spearmanr(z["raw"], stage).statistic), **row}     # a known value: cells and stages line up
        print(tag, json.dumps(rows[tag]), flush=True)


def predictions(rows):
    """L1 to L6 by the shared rule on missing parts: a failed part fails the prediction, void parts are counted."""
    stage, clears, jointly, trend = ("spearman_with_stage",), ("clears",), ("jointly", "exceeds"), ("trend_over_units", "supported")
    yes, no = (lambda v: v), (lambda v: not v)
    table = (("L1", "ORIGINS rises with stage, Spearman 0.1 or more, on both series", [("origins", g, stage, lambda v: v >= 0.1) for g in (Z, X)]),
             ("L2", "ORIGINS's conditional skill is above its permutation floor on both series", [("origins", g, clears, yes) for g in (Z, X)]),
             ("L3", f"ORIGINS exceeds the controls jointly on {Z} and does not on {X}", [("origins", Z, jointly, yes), ("origins", X, jointly, no)]),
             ("L4", "StemFinder's conditional skill is above its permutation floor", [("stemfinder", Z, clears, yes)]),
             ("L5", "StemFinder exceeds the controls on the three primitives and the cell-cycle score jointly", [("stemfinder", Z, jointly, yes)]),
             ("L6", f"over samples of {Z} ORIGINS's residual trend is supported and StemFinder's is not",
              [("origins", Z, trend, yes), ("stemfinder", Z, trend, no)]))
    out = []
    for pid, statement, parts in table:
        observed, held = {}, []
        for score, geo, path, rule in parts:
            row = rows[f"{geo}|{score}"]
            v = None if row["void"] else row[path[0]] if len(path) == 1 else row[path[0]][path[1]]
            observed[f"{geo}|{score}|{'.'.join(path)}"] = v
            held += [] if v is None else [bool(rule(v))]
        verdict = ("failed" if False in held else "held" if len(held) == len(parts) else "void" if not held
                   else f"held on {len(held)} of {len(parts)}, the rest void")
        out.append({"id": pid, "statement": statement, "observed": observed, "verdict": verdict})
    return out


if __name__ == "__main__":
    c.main(__doc__, HERE, blind, analyse, extra=BORROWED)
