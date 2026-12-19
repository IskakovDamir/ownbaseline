#!/usr/bin/env python3
"""
stemfinder_smoothing.py: StemFinder at 1,000 counts against random gene sets pooled over the same neighbours.

    python3 experiments/exploratory_2026_12/stemfinder_smoothing.py [--root <clone that holds the data>]

NOT REGISTERED. This check was made after the registered result of equal_depth_scores_2 was known. It
changes no verdict of that plan, and the paper has to name every number from it as unregistered.

StemFinder scores a cell from its nearest neighbours, about 198 of them, and the random sets of the plan
are not smoothed. Here the same 1,000 sets of 200 genes are pooled over the same neighbours in two ways:
each set's mean expression is averaged over them, or the set takes the place of the cell-cycle markers in
StemFinder's own formula, 1 - r / max r with r the sum over genes of q(1 - q), q being the share of a
cell's other neighbours in which the gene lies above its mean.

The neighbour graph is not stored by the R run, so it is rebuilt: Seurat's LogNormalize, vst with 2,500
genes less the markers, 50 components cut at the registered elbow, k = round(sqrt(cells)). The neighbours
are exact where Seurat's are approximate. The Spearman correlation with the R score says how close it is.

Beside that: graph and markers of the two depths exchanged, the trend over samples of the sets, StemFinder
on the neighbour-averaged cell-cycle score, ORIGINS at raw depth on the cells kept at 1,000 counts, and
the agreement of the two versions of every registered score. The trend uses the strata and permutations of
the registered StemFinder row. Strata break ties in the cell-cycle score at random, so with other strata the
count of sets that pass moves by a few.

The data are read and never written. --root, or OWNBASELINE_ROOT, names the clone whose data/ folder holds
them; the default is this repository. Every file read there is checked against the hash recorded before. One process,
8 minutes. Two runs with the same numbers peaked at 1.6 and at 2.5 GB resident, so leave it 3 GB or more. Writes
results/stemfinder_smoothing.json.
"""
import argparse
import json
import os
import platform
import sys
import time
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
PLANS = HERE.parent
sys.path[:0] = [str(PLANS), str(PLANS / "unit_level_controls"), str(PLANS / "equal_depth_scores_2")]
import sprint12_common as c  # noqa: E402  (before numpy: it sets one BLAS thread)
import common  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from breadth_analyse import rho  # noqa: E402
from own_baseline.conditional_null import m_for, strata_1d  # noqa: E402
from stats import conditional_skill  # noqa: E402
from unit_stats import unit_table  # noqa: E402

Z, X = "GSE106474", "GSE113074"
THREE = ("detected_genes", "pcc_x_degree", "shannon_entropy")
SETS, N_PERM, DRAWS, BLOCK = 1000, 100_000, 200, 250
STATUS = ("Not registered: made after the registered result of equal_depth_scores_2 was known. It changes no verdict of that plan.")
KNOWN, READ, T0 = {}, {}, time.time()


def say(*a):
    print(*a, f"[{time.time() - T0:.0f} s]", flush=True)


# ---------------------------------------------------------------------------------------
# The data, read from one root
# ---------------------------------------------------------------------------------------
def read_from(root):
    """Point the shared loaders at the data of this clone and collect the hashes recorded for its files."""
    root = Path(root).resolve()
    for module in (c, common):
        module.REPO, module.DEPOSIT, module.WORK = root, root / "data/deposit/ownbaseline-data-v1", root / "data/scratch/specificity"
    KNOWN.update(c.recorded_hashes())
    for plan in ("equal_depth_scores_2", "equal_depth_controls"):
        m = json.loads((PLANS / plan / "blind_manifest.json").read_text())
        KNOWN.update({v["path"]: v["sha256"] for v in m["files"].values()} | m["blind_inputs"])


def checked(path):
    """The path, once the file has the recorded hash."""
    key = c.key_of(path)
    READ[key] = c.sha256(path)
    if KNOWN.get(key) != READ[key]:
        raise SystemExit(f"{key} is not the file hashed before")
    return path


def blind(plan, name):
    return np.load(checked(c.REPO / "data/scratch/sprint12" / plan / f"{name}.npz"))


def counts():
    return sp.load_npz(checked(c.sources(Z)["counts"])).tocsr().astype(np.float32, copy=False)


# ---------------------------------------------------------------------------------------
# StemFinder's neighbour graph
# ---------------------------------------------------------------------------------------
def loess(x, y, span=0.3, grid=400):
    """Local quadratic fit of y on x with tricube weights, on a grid of quantiles and linear between them."""
    order = np.argsort(x)
    xs, ys, q = x[order], y[order], int(np.floor(len(x) * span + 1e-5))
    at, fit = np.unique(np.quantile(xs, np.linspace(0, 1, grid))), []
    for v in at:
        d = np.abs(xs - v)
        h = np.partition(d, q - 1)[q - 1]
        near = d < h
        w, u = np.sqrt((1 - (d[near] / h) ** 3) ** 3), xs[near] - v
        fit.append(np.linalg.lstsq(np.column_stack([np.ones(len(u)), u, u * u]) * w[:, None], ys[near] * w, rcond=None)[0][0])
    return np.interp(x, at, fit)


def variable_genes(x, usable, top=2500, step=5_000_000):
    """Seurat's vst order on counts: the variance of values standardised by the fitted spread and cut at sqrt(cells)."""
    n, m = x.shape
    blocks = [slice(a, a + step) for a in range(0, x.nnz, step)]
    total, square, out = np.zeros(m), np.zeros(m), np.zeros(m)
    for s in blocks:
        v = x.data[s].astype(np.float64)
        total += np.bincount(x.indices[s], v, m)
        square += np.bincount(x.indices[s], v * v, m)
    mean = total / n
    var = (square - n * mean ** 2) / (n - 1)
    good, sd = usable & (var > 0), np.full(m, np.inf)
    sd[good] = np.sqrt(10 ** loess(np.log10(mean[good]), np.log10(var[good])))
    for s in blocks:
        i = x.indices[s]
        out += np.bincount(i, np.minimum((x.data[s] - mean[i]) / sd[i], np.sqrt(n)) ** 2, m)
    out += (n - np.bincount(x.indices, minlength=m)) * (mean / sd) ** 2
    return np.argsort(-np.where(good, out / (n - 1), 0), kind="stable")[:top]


def log_normalise(x, usable, rows=2000):
    """Seurat's LogNormalize at 10,000 over the usable genes, in place."""
    for a in range(0, x.shape[0], rows):
        p = x.indptr[a:a + rows + 1]
        s, cell = slice(p[0], p[-1]), np.repeat(np.arange(len(p) - 1), np.diff(p))
        lib = np.bincount(cell, x.data[s] * usable[x.indices[s]], len(p) - 1)
        x.data[s] = np.log1p(x.data[s] * (1e4 / lib)[cell])


def components(logx, genes, n_pc=50):
    """Principal components of the scaled genes, cut at 10 as ScaleData does: cells x n_pc and their standard deviations."""
    a = logx[:, genes].toarray()
    for s in range(0, a.shape[1], BLOCK):
        b = a[:, s:s + BLOCK]                               # a view: the matrix is changed in place
        b -= b.mean(axis=0)
        b /= b.std(axis=0, ddof=1)
        np.minimum(b, 10, out=b)
        b -= b.mean(axis=0)
    w, v = np.linalg.eigh((a.T @ a).astype(np.float64) / (len(a) - 1))
    top = np.argsort(-w)[:n_pc]
    return a @ v[:, top].astype(np.float32), np.sqrt(np.maximum(w[top], 0))


def elbow(sd):
    """The rule of score_stemfinder.R: the component farthest from the chord between the first and the last."""
    x, y = np.arange(len(sd)) / (len(sd) - 1), (sd - sd.min()) / (sd.max() - sd.min())
    return int(np.argmax(np.abs((y[-1] - y[0]) * x - y + y[0]))) + 1


def neighbours(p, k, step=500):
    """The k nearest cells by Euclidean distance, the cell itself among them: cells x cells, ones."""
    n, sq, idx = len(p), (p ** 2).sum(axis=1), np.empty((len(p), k), np.int32)
    for a in range(0, n, step):
        d = sq[a:a + step, None] + sq[None] - 2 * p[a:a + step] @ p.T
        d[np.arange(len(d)), np.arange(a, a + len(d))] = -1
        idx[a:a + step] = np.sort(np.argpartition(d, k - 1, axis=1)[:, :k], axis=1)
    return sp.csr_matrix((np.ones(n * k, np.float32), idx.ravel(), np.arange(0, n * k + 1, k)), shape=(n, n))


def rebuild(x, genes, listed):
    """Graph, marker columns and settings from counts. x is log-normalised in place. A gene on both lists counts twice, as in R."""
    upper = np.char.upper(genes)
    usable = (np.bincount(x.indices, minlength=x.shape[1]) >= 5) & ~np.char.startswith(upper, "MT-") & (upper != "MALAT1")
    first = {}
    for j in np.flatnonzero(usable):
        first.setdefault(upper[j], j)
    markers = np.array([first[g.upper()] for g in listed if g.upper() in first])
    variable = np.setdiff1d(variable_genes(x, usable), markers)
    log_normalise(x, usable)
    p, sd = components(x, variable)
    pcs, k = elbow(sd), int(np.round(np.sqrt(x.shape[0])))
    return neighbours(p[:, :pcs], k), markers, {"pcs": pcs, "k": k, "n_markers": len(markers), "n_markers_unique": len(set(markers)),
                                                "n_variable_features_used_for_pca": len(variable)}


# ---------------------------------------------------------------------------------------
# Pooling over the graph
# ---------------------------------------------------------------------------------------
def averaged(graph, v):
    """Mean of v over every cell's neighbours, the cell itself among them."""
    n = np.diff(graph.indptr).astype(np.float32)
    return (graph @ v) / (n if np.ndim(v) == 1 else n[:, None])


def above_mean(logx, genes):
    """Cells x genes, 1 where a gene lies above its mean over the cells."""
    a = logx[:, genes].toarray()
    return (a > a.mean(axis=0, dtype=np.float64)).astype(np.float32)


def impurity(graph, on):
    """q(1 - q) per cell and gene, q the share of the cell's other neighbours in which the gene is on."""
    q = (graph @ on - on) / (np.diff(graph.indptr)[:, None] - 1).astype(np.float32)
    return q * (1 - q)


def stemfinder(graph, on):
    r = impurity(graph, on).sum(axis=1).astype(np.float64)
    return 1 - r / r.max()


def formula_on_sets(graph, logx, sets):
    """StemFinder's score with every gene set (sets x genes) in the place of the markers: cells x sets, float32."""
    member = sp.csr_matrix((np.ones(sets.size, np.float32), (sets.ravel(), np.repeat(np.arange(len(sets)), sets.shape[1]))),
                           shape=(logx.shape[1], len(sets)))
    genes, r = np.unique(sets), np.zeros((logx.shape[0], len(sets)), np.float32)
    for a in range(0, len(genes), BLOCK):
        g = genes[a:a + BLOCK]
        r += (member[g].T.tocsr() @ impurity(graph, above_mean(logx, g)).T).T
    return 1 - r / r.max(axis=0)


# ---------------------------------------------------------------------------------------
# Readings
# ---------------------------------------------------------------------------------------
def among(score, sets, covs, stage, tag):
    """The score among the sets on every group of covariates, by the shared rule. Returns the rows and the sets' conditional skills."""
    skill = {k: np.array([conditional_skill(s.astype(np.float64), v, stage) for s in sets.T]) for k, v in covs.items()}
    rows = {k: c.against(conditional_skill(score, v, stage), skill[k]) for k, v in covs.items()}
    for k, r in rows.items():
        say(f"{tag}, {k}: {r['conditional_skill']:.4f} against {r['controls_p975']:.4f}, {r['at_or_above_the_score']} sets at or above, {r['label']}")
    return rows, skill


def over_samples(sets, skill, primitive, stage, sample, batch, strata, key):
    """How many sets the registered support rule lets pass over samples. `pass` also asks for a positive conditional skill."""
    t = unit_table(sets, primitive, stage, sample, batch, strata, N_PERM, c.rng_for(*key), skill)
    return {"sets": len(skill), "supported": int(t["supported"].sum()), "pass": int(t["passes"].sum())}


def same(a, b, what):
    if np.max(np.abs(np.asarray(a) - np.asarray(b))) > 1e-9:
        raise SystemExit(f"{what} is not the registered value")


# ---------------------------------------------------------------------------------------
def analysis():
    import equal_depth_scores_2 as plan                     # after read_from, which its paths follow; it needs rdata
    result = PLANS / "equal_depth_scores_2" / "results"
    registered = json.loads((result / "equal_depth_scores_2.json").read_text())["rows"][f"{Z}|stemfinder"]
    checks = json.loads((PLANS / "equal_depth_scores_2" / "blind_manifest.json").read_text())["checks"]
    listed = [str(g) for f in plan.SRC_FILES[2:] for g in next(iter(plan.rdata.read_rda(checked(plan.STEMFINDER_SRC / f)).values()))]
    checked(c.DEPOSIT / "datasets" / Z / "features.tsv.gz")
    genes = np.array(c.load_genes(Z))
    checked(c.sources(Z)["labels"])
    stage, sample, batch = c.read_stage(Z)
    sf, arm = blind("equal_depth_scores_2", f"{Z}_stemfinder"), blind("equal_depth_controls", f"{Z}_thinned")
    keep, score, cycle = sf["keep"], sf["score"], sf["primitive"]
    o, samples, batches = stage[keep], sample[keep], batch[keep]
    drawn = np.load(checked(c.sources(Z)["signatures"]))
    members = drawn["a1_g200_sets"][:SETS]
    out = {"rebuild": {}}

    def arm_of(x, part, r_score):
        graph, markers, used = rebuild(x, genes, listed)
        on = above_mean(x, markers)
        agree = rho(stemfinder(graph, on), r_score)
        in_r = {k: int(checks[f"{Z}_{part}"]["run"][k]) for k in used}
        out["rebuild"][part] = {"spearman_with_the_r_score": agree, "settings": used, "settings_in_r": in_r}
        say(f"{part} rebuilt: Spearman with the R score {agree:.4f}, {used}, in R {in_r}")
        return graph, on

    # ---- 1,000 counts
    checked(c.sources(Z)["thinned"])
    _, thin, passed = plan.thinned(Z, counts())
    if not passed:
        raise SystemExit("the thinned matrix is not the November draw")
    x = thin.astype(np.float32)
    del thin
    say("thinned")
    graph, on = arm_of(x, "stemfinder", score)
    logx = x.tocsc()
    del x
    three = [arm[q] for q in THREE]
    covs = {"cell_cycle": [cycle], "three": three, "three_and_cell_cycle": [*three, cycle]}
    plain = arm["a1_g200"][:, :SETS]
    mean = averaged(graph, plain)
    out["at_1000_counts"], key = {"cells": len(keep)}, (c.sid_of(Z), 1)                          # key: the registered row's
    out["at_1000_counts"]["averaged_sets"], skill = among(score, mean, covs, o, "1,000 counts, averaged sets")
    for k, name in (("cell_cycle", "on_primitive"), ("three", "three_primitives"), ("three_and_cell_cycle", "jointly")):
        same(out["at_1000_counts"]["averaged_sets"][k]["conditional_skill"], registered[name]["conditional_skill"], f"StemFinder on {k}")
    strata = strata_1d(cycle, m_for(len(o)), c.rng_for(plan.K_STRATA, *key))
    plain_skill = np.load(result / "equal_depth_scores_2_values.npz")[f"{Z}|stemfinder_cell_cycle_score|skill"][:SETS]
    same([conditional_skill(plain[:, j].astype(np.float64), [cycle], o) for j in range(0, SETS, 50)], plain_skill[::50], "the sets' conditional skill")
    out["trend_over_samples_on_the_cell_cycle_score"] = {
        name: over_samples(v, sk, cycle, o, samples, batches, strata, (plan.K_UNIT, *key))
        for name, v, sk in (("unsmoothed_sets", plain, plain_skill), ("averaged_sets", mean, skill["cell_cycle"]))}
    say(out["trend_over_samples_on_the_cell_cycle_score"])
    del plain, mean
    in_process = SimpleNamespace(map=lambda f, jobs, chunksize=1: [f(j) for j in jobs])
    out["on_the_averaged_cell_cycle_score"] = plan.read_score(in_process, "stemfinder", score, averaged(graph, cycle), {}, {}, o, samples,
                                                              batches, (*key, 1), DRAWS, N_PERM)[0]
    say(out["on_the_averaged_cell_cycle_score"])
    pooled = formula_on_sets(graph, logx, members)
    del logx
    say("formula applied at 1,000 counts")
    out["at_1000_counts"]["formula_on_sets"], _ = among(score, pooled, covs, o, "1,000 counts, formula on the sets")
    del pooled, arm, three, covs

    # ---- raw depth, all cells and the four primitives of November
    x = counts()
    raw_graph, raw_on = arm_of(x, "stemfinder_raw", sf["raw"])
    logx = x.tocsc()
    del x
    kept_graph, kept_on = raw_graph[keep][:, keep].tocsr(), raw_on[keep]
    out["spearman_with_stage_after_exchange"] = {
        name: rho(stemfinder(g, b), o) for name, g, b in (("raw graph, raw markers", kept_graph, kept_on), ("raw graph, 1,000-count markers", kept_graph, on),
                                                        ("1,000-count graph, raw markers", graph, kept_on), ("1,000-count graph, 1,000-count markers", graph, on))}
    say(out["spearman_with_stage_after_exchange"])
    checked(c.sources(Z)["cells"])
    four = {"four": list(c.primitives(Z).values())}
    pooled = formula_on_sets(raw_graph, logx, members)
    del logx, graph, kept_graph
    say("formula applied at raw depth")
    out["at_raw_depth"] = {"cells": len(stage), "formula_on_sets": among(sf["raw"], pooled, four, stage, "raw depth, formula on the sets")[0]}
    del pooled
    mean = averaged(raw_graph, drawn["a1_g200"][:, :SETS])
    out["at_raw_depth"]["averaged_sets"] = among(sf["raw"], mean, four, stage, "raw depth, averaged sets")[0]
    del mean, raw_graph

    # ---- ORIGINS at raw depth on the kept cells, and the two versions of every registered score
    og, arm = blind("equal_depth_scores_2", f"{Z}_origins"), blind("equal_depth_controls", f"{Z}_raw")
    if not (np.array_equal(og["keep"], keep) and np.array_equal(arm["keep"], keep)):
        raise SystemExit("the blind files hold other cells")
    out["origins_at_raw_depth_on_the_kept_cells"] = among(og["raw"][keep], arm["a1_g200"][:, :SETS], {"three": [arm[q] for q in THREE]}, o,
                                                          "ORIGINS at raw depth, kept cells")[0]
    out["raw_score_with_score_at_1000"] = {f"{g}|{s}": rho(z["raw"][z["keep"]], z["score"]) for g, s, z in (
        (Z, "origins", og), (Z, "stemfinder", sf), (X, "origins", blind("equal_depth_scores_2", f"{X}_origins")))}
    say(out["raw_score_with_score_at_1000"])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=os.environ.get("OWNBASELINE_ROOT", c.REPO), help="clone whose data/ folder is read (OWNBASELINE_ROOT, or this one)")
    read_from(ap.parse_args().root)
    out = analysis()
    head = {"check": "stemfinder_smoothing", "registered": False, "status": STATUS, "series": Z,
            "written": datetime.now().astimezone().isoformat(timespec="seconds"), "seconds": round(time.time() - T0),
            "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}, "sets": SETS, "genes_per_set": 200,
            "read": READ}
    path = HERE / "results" / "stemfinder_smoothing.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(head | out, indent=1) + "\n")
    say("written")


if __name__ == "__main__":
    main()
