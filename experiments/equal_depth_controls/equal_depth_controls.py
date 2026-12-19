#!/usr/bin/env python3
"""
equal_depth_controls.py: random gene sets and scores when every cell has 1,000 counts.

    python3 experiments/equal_depth_controls/equal_depth_controls.py blind --procs 4
    python3 experiments/equal_depth_controls/equal_depth_controls.py analyse --procs 8
    python3 experiments/equal_depth_controls/equal_depth_controls.py --dry-run --procs 2

Plan: PREREG_equal_depth_controls.md. `blind` regenerates the November draw and checks that the kept
cells and their detected genes are the November arrays; a data set that fails is void and the others
go on. It writes <data set>_thinned.npz and <data set>_raw.npz under
data/scratch/sprint12/equal_depth_controls/, each with

    keep                                             the cells, as indices into the data set
    detected_genes, pcc_x_degree, shannon_entropy    recomputed within the arm
    a1_g200                                          cells x 1,000, the November gene sets rescored
    CytoTRACE, GCS, SR, CCAT, MCE                    the scores; MCE where a thinned value exists

(equal_depth_scores_2 reads the thinned files.) Scores that November computed come from its hashed
files: in the raw arm SR, CCAT and MCE are the stored raw scores of the kept cells, CytoTRACE and
its signature the rerun on the kept cells; GSE113074, where no rerun exists, gets one here.

<data set>_reliability.npz holds the split-half check: 4,000 cells with at least 2,000 counts, two
disjoint draws of 1,000 counts, and the Spearman correlation between the two for every primitive,
score and gene set. The comparison over units (E8) is the one of unit_level_controls, imported.

`analyse` goes over the data sets three times: the rows of both arms, the floors of the thinned arm
(E1), the floors of the raw arm. The raw floors, the raw trend over units and the raw comparison over
units decide no prediction. They stand beside the outcome, because the plan attributes a change to
depth only where the raw arm gives the November outcome. They come last or cost seconds.

results/equal_depth_controls.json         distributions, shares, rows, changes against November, verdicts
results/equal_depth_controls_values.npz   <data set>|<arm>|<covariates>|skill, <data set>|<arm>|<primitive>|floor and
                                          <data set>|<arm>|units|<tau, p, S, sign, conditional_skill>, one value per set
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
UNITS = HERE.parent / "unit_level_controls"
UNIT_RESULT = UNITS / "results" / "unit_level_controls.json"           # E8 at raw depth on all cells, run on 19 December
sys.path[:0] = [str(HERE.parent), str(UNITS)]
import sprint12_common as c  # noqa: E402
import unit_level_controls as u  # noqa: E402
from breadth_analyse import sample_trend_test, supported  # noqa: E402
from common import load_degree, lognorm, scaffold_columns  # noqa: E402
from controls import cytotrace_v1, pcc_degree, thin_counts  # noqa: E402
from equal_depth_scores import MCE_SERIES, mce_scores, network, scent  # noqa: E402
from own_baseline.conditional_null import m_for, strata_1d  # noqa: E402
from stats import conditional_skill, residual  # noqa: E402

DEPTH, FLOOR_SETS, FIDELITY_CELLS, HALVES_CELLS = 1000, 200, 2000, 4000
SAME = 1e-6                                                              # what "must return the November values" means here
ARMS = ("thinned", "raw")
PRIMS = ("detected_genes", "pcc_x_degree", "shannon_entropy")          # library size is constant at equal depth
COVS = {**{q: (q,) for q in PRIMS}, "joint": PRIMS}
SCORES = {"CytoTRACE": "detected_genes", "GCS": "detected_genes", "SR": "pcc_x_degree", "CCAT": "pcc_x_degree", "MCE": "pcc_x_degree"}
Z1, Z2, XE, MM, S1, S2 = "GSE106474", "GSE112294", "GSE113074", "GSE169210", "GSE223922", "GSE223922b"
ORDER = (Z1, Z2, MM, S1, S2, XE)                                         # the largest last
EARLIER = "port_until_2026_12_20"                                      # blind files with CytoTRACE from the earlier port, see experiments/cytotrace_r_check
K_STRATA, K_FLOOR, K_UNIT_STRATA, K_UNIT, K_CHECK, K_HALVES, K_UNIT_SETS = range(1210, 1217)       # random streams of this plan


# ---------------------------------------------------------------------------------------
# Blind stage
# ---------------------------------------------------------------------------------------
def shannon(x):
    """Entropy of a cell's counts in nats, as the primitives of November: log S - sum(x log x) / S."""
    s = np.asarray(x.sum(axis=1)).ravel()
    y = x.copy()
    y.data = y.data * np.log(y.data)
    return np.log(s) - np.asarray(y.sum(axis=1)).ravel() / s


def arm(x, genes, geo, sets):
    """The three primitives and the rescored gene sets of one count matrix, and its log-normalised form."""
    xn, _ = lognorm(x)
    cols, deg = scaffold_columns(geo, genes, load_degree())
    return {"detected_genes": np.asarray((x > 0).sum(axis=1)).ravel().astype(np.float64),
            "pcc_x_degree": pcc_degree(xn[:, cols].tocsr(), deg[:, None])[:, 0],
            "shannon_entropy": shannon(x), "a1_g200": c.score_sets(xn, sets)}, xn


class GateFailed(Exception):
    """The regenerated draw is not the November one."""


def gate(keep, detected, november, n):
    """The regenerated draw against the arrays hashed in November. The draw runs cell by cell, so a dry run tests the first cells."""
    first = november["keep_1000"] < n
    if not (np.array_equal(keep, november["keep_1000"][first]) and np.array_equal(detected, november["genes_1000"][first])):
        raise GateFailed("the thinned matrix is not the November draw")


def cytotrace(x, genes, procs, tag):
    r = cytotrace_v1(x, list(genes)[:x.shape[1]], procs, tag=tag)
    return {"GCS": r["gcs"], "CytoTRACE": r["ct_v1"]}


def build(run, geo):
    """Both arms of one data set; the raw one carries the label-free checks of both."""
    src, sid = c.sources(geo), c.sid_of(geo)
    x, genes = c.counts(geo, run.n)
    n = x.shape[0]
    keep, xt = thin_counts(x, DEPTH, (4, sid, DEPTH))
    nov = np.load(src["thinned"])
    gate(keep, np.asarray((xt > 0).sum(axis=1)).ravel(), nov, n)
    sets = np.load(src["signatures"])["a1_g200_sets"][:12 if run.dry else None]
    stored, k, chk = c.raw_scores(geo), len(keep), {"cells": n, "kept": len(keep)}

    thin, xn = arm(xt, genes, geo, sets)
    if "cytotrace_thinned" in nov:
        thin |= {"GCS": nov["gcs_thinned"][:k], "CytoTRACE": nov["cytotrace_thinned"][:k]}
    else:
        thin |= cytotrace(xt, genes, run.procs, f"{geo} thinned")
    del xn
    if "scores_depth3" in src:                                          # the deposit's series: scored in November
        d3 = np.load(src["scores_depth3"])
        if not np.array_equal(d3["keep_1000"][:k], keep):
            raise SystemExit(f"{geo}: the November scores at 1,000 counts hold other cells")
        thin |= {name: d3[key][:k] for name, key in (("SR", "sr_1000"), ("CCAT", "ccat_1000"), ("MCE", "mce_1000")) if key in d3}
        chk["pcc_max_abs_diff_vs_november"] = float(np.max(np.abs(thin["pcc_x_degree"] - np.load(src["pcc_depth2"])["pcc_1000"][:k])))
    else:                                                               # SR and CCAT, after a check of the port at raw depth
        net = network(geo, genes)
        some = np.sort(c.rng_for(K_CHECK, sid).permutation(n)[:FIDELITY_CELLS])
        for name, v in zip(("SR", "CCAT"), scent(x, some, *net)):
            chk[f"{name}_spearman_vs_november_at_raw_depth"] = rho = float(spearmanr(v, stored[name][some]).statistic)
            if rho < 0.999 and not run.dry:
                raise SystemExit(f"{geo}: the {name} port returns a Spearman correlation of {rho} with the November score")
        thin["SR"], thin["CCAT"] = scent(xt, np.arange(k), *net)
    yield "thinned", {"keep": keep, **thin}
    has_mce = "MCE" in thin
    del thin, xt

    xk = x[keep].astype(np.float64)
    # all cells, and the kept ones: equal counts remove RNA content together with sequencing effort
    chk["fraction_of_counts_kept"] = {"of_the_kept_cells": float(DEPTH * k / xk.sum()), "of_all_cells": float(DEPTH * k / x.sum(dtype=np.float64))}
    del x
    raw, xn = arm(xk, genes, geo, sets)
    raw |= ({"GCS": nov["gcs_kept_raw"][:k], "CytoTRACE": nov["cytotrace_kept_raw"][:k]} if "cytotrace_kept_raw" in nov
            else cytotrace(xk, genes, run.procs, f"{geo} raw"))
    raw |= {name: stored[name][keep] for name in ("SR", "CCAT", *(("MCE",) if has_mce else ()))}
    was = c.primitives(geo, run.n)
    for q in PRIMS:
        chk[f"{q}_max_abs_diff_vs_raw_primitive"] = float(np.max(np.abs(raw[q] - was[q][keep])))
    yield "raw", {"keep": keep, **raw, "checks": json.dumps(chk)}


def build_again(run, geo):
    """
    With --reuse: both arms from the blind files of the earlier run, in <work>/port_until_2026_12_20, with CytoTRACE and its
    signature computed again. The primitives, the random sets and the other scores do not depend on them.
    """
    nov = np.load(c.sources(geo)["thinned"])
    old = {a: np.load(run.work / EARLIER / f"{geo}_{a}.npz") for a in ("thinned", "raw")}
    if "cytotrace_thinned" in nov:
        new = {a: {"GCS": nov[f"gcs_{k}"], "CytoTRACE": nov[f"cytotrace_{k}"]} for a, k in (("thinned", "thinned"), ("raw", "kept_raw"))}
    else:
        x, genes = c.counts(geo)
        keep, xt = thin_counts(x, DEPTH, (4, c.sid_of(geo), DEPTH))
        gate(keep, np.asarray((xt > 0).sum(axis=1)).ravel(), nov, x.shape[0])
        new = {"thinned": cytotrace(xt, genes, run.procs, f"{geo} thinned")}
        del xt
        new["raw"] = cytotrace(x[keep], genes, run.procs, f"{geo} raw")
    for a, z in old.items():
        if not np.array_equal(z["keep"], nov["keep_1000"]):
            raise SystemExit(f"{geo}: the earlier {a} file holds other cells")
        yield a, {k: z[k] for k in z.files if k != "code"} | new[a]


def by_column(a, b):
    """Spearman correlation of every column of a with the same column of b."""
    ra, rb = (rankdata(v.astype(np.float64), axis=0) - (len(v) + 1) / 2 for v in (a, b))
    with np.errstate(invalid="ignore"):                     # a column without variation has no reliability: NaN
        return (ra * rb).sum(axis=0) / np.sqrt((ra ** 2).sum(axis=0) * (rb ** 2).sum(axis=0))


def two_halves(x, key):
    """Two disjoint draws of 1,000 counts from every cell; the cells hold at least 2,000."""
    _, one = thin_counts(x, DEPTH, (*key, 0))
    _, two = thin_counts((x.astype(np.float64) - one).tocsr(), DEPTH, (*key, 1))
    return one, two


def reliability(run, geo):
    """Split-half Spearman correlations at 1,000 counts, without a label."""
    sid = c.sid_of(geo)
    x, genes = c.counts(geo, run.n)
    deep = np.flatnonzero(np.asarray(x.sum(axis=1)).ravel() >= 2 * DEPTH)
    cells = np.sort(c.rng_for(K_HALVES, sid, 2).permutation(deep)[:300 if run.dry else HALVES_CELLS])
    x = x[cells]
    if run.reuse:                                                      # the earlier values, and CytoTRACE with its signature again
        old = np.load(run.work / EARLIER / f"{geo}_reliability.npz")
        if not np.array_equal(old["cells"], cells):
            raise SystemExit(f"{geo}: the earlier reliability file holds other cells")
        one, two = (cytotrace(half, genes, run.procs, f"{geo} half") for half in two_halves(x, (K_HALVES, sid)))
        return {k: old[k] for k in old.files if k != "code"} | {k: by_column(one[k][:, None], two[k][:, None])[0] for k in one}
    sets, net = np.load(c.sources(geo)["signatures"])["a1_g200_sets"][:12 if run.dry else None], network(geo, genes)
    every, halves = np.arange(len(cells)), []
    for half in two_halves(x, (K_HALVES, sid)):
        v, xn = arm(half, genes, geo, sets)
        v |= cytotrace(half, genes, run.procs, f"{geo} half")
        v["SR"], v["CCAT"] = scent(half, every, *net)
        if geo in MCE_SERIES:
            v["MCE"] = mce_scores(half, every[:20] if run.dry else every, *net[:2], procs=run.procs)
        halves.append(v)
    one, two = halves
    return {"cells": cells} | {k: by_column(one[k], two[k]) if k == "a1_g200" else by_column(one[k][:, None], two[k][:, None])[0] for k in one}


def blind(run):
    outputs, reads, inputs, checks = [], [UNIT_RESULT, c.NOVEMBER / "floor_extended.json"], [], {}
    for geo in run.series(c.GEOS):
        c.wait_for_mount()
        src = c.sources(geo)
        inputs += [src[k] for k in ("counts", "cells", "thinned", "signatures", "scores", "pcc_depth2", "scores_depth3") if k in src]
        try:
            if not all([run.kept(geo, a) for a in ARMS]):
                for name, arrays in (build_again if run.reuse else build)(run, geo):
                    run.write_blind(geo, name, arrays)
        except GateFailed as e:
            checks[geo] = {"void": str(e)}
            print(f"WARNING {geo}: {e}; its rows are void here and in equal_depth_scores_2", flush=True)
            continue
        outputs += [run.kept(geo, a) for a in ARMS] + [run.kept(geo, "reliability") or run.write_blind(geo, "reliability", reliability(run, geo))]
        reads += [src[k] for k in ("labels", "november", "control_values")]
        checks[geo] = json.loads(str(np.load(run.kept(geo, "raw"))["checks"]))
        print(geo, json.dumps(checks[geo]), flush=True)
    run.write_manifest(outputs, reads, inputs, checks)


# ---------------------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------------------
def analyse(run):
    res, values = {"draws": 10 if run.dry else 200, "data_sets": {}}, {}
    checks = json.loads(run.manifest.read_text())["checks"]
    for geo in run.series(ORDER):
        d = res["data_sets"][geo] = {}
        if "void" in checks[geo]:
            d["void"] = checks[geo]["void"]
            continue
        c.wait_for_mount()
        z = np.load(run.work / f"{geo}_reliability.npz")
        d["split_half_reliability"] = {"cells": len(z["cells"]), **{k: float(z[k]) for k in (*PRIMS, *SCORES) if k in z},
                                       "random_sets": {str(x): float(np.nanquantile(z["a1_g200"], x)) for x in (0.25, 0.5, 0.75)}}
        d["fraction_of_counts_kept"] = checks[geo]["fraction_of_counts_kept"]
    going = {geo: d for geo, d in res["data_sets"].items() if "void" not in d}
    with Pool(run.procs) as pool:
        for step, name in ((read_rows, "thinned"), (read_rows, "raw"), (read_floors, "thinned"), (read_floors, "raw")):
            for geo, d in going.items():
                c.wait_for_mount()
                try:
                    step(run, pool, geo, name, d.setdefault(name, {}), res["draws"], values)
                except c.OutOfTime as e:
                    d.setdefault("stopped_at", []).append(str(e))
    for geo, d in going.items():
        d["november"] = november(run, geo)
        d["changes"] = changes(d)
        print(geo, json.dumps(d), flush=True)
    res["predictions"] = predictions(res["data_sets"])
    run.write_result(res, values)


def read_rows(run, pool, geo, name, out, _, values):
    """Everything of an arm but the floors. `out` is filled part by part, so that what is finished at the stopping time counts."""
    z, (stage, unit, batch) = dict(np.load(run.work / f"{geo}_{name}.npz")), run.stage(geo)
    keep, sets = z["keep"], z["a1_g200"]
    o, unit, batch = (None if v is None else v[keep] for v in (stage, unit, batch))
    out["cells"], out["cells_kept_per_stage"] = len(o), {str(t): [int(np.sum(o == t)), int(np.sum(stage == t))] for t in np.unique(stage)}
    out["spearman_among_primitives"] = {f"{a}|{b}": float(spearmanr(z[a], z[b]).statistic) for i, a in enumerate(PRIMS) for b in PRIMS[i + 1:]}
    rows, out["controls"] = out.setdefault("rows", {}), {}
    for s in (s for s in SCORES if s in z):
        rho = float(spearmanr(z[s], o).statistic)
        rows[s] = {"primitive": SCORES[s], "spearman_with_stage": rho, "direction": c.direction(rho), "on_the_other_primitives": {}}
    for cond, qs in COVS.items():
        covs = [z[q] for q in qs]
        v = values[f"{geo}|{name}|{cond}|skill"] = c.skills(pool, run.checkpoint(f"{geo}|{name}|{cond}", (sets.shape[1],)), sets, covs, o, f"{geo} {name} {cond}")
        out["controls"][cond] = {str(x): float(np.quantile(v, x)) for x in (0.025, 0.5, 0.975)}
        for s, row in rows.items():
            place = c.against(conditional_skill(z[s], covs, o), v)
            if cond == "joint":
                row["jointly"] = place
            elif cond == row["primitive"]:
                row["on_primitive"] = place
            else:
                row["on_the_other_primitives"][cond] = place
        if name == "raw" and cond in PRIMS and len(o) == len(stage) and not run.dry:
            check_against_november(run, geo, cond, v, out)
        if cond == "detected_genes" and unit is not None:
            over_units(run, pool, geo, name, out, z, o, unit, batch, v, values)


def check_against_november(run, geo, q, skill, out):
    """No cell was lost, so the raw arm must return the November values on a single primitive: the sets', and those of the scores tested on it."""
    was, stored = np.load(c.sources(geo)["control_values"])[f"full|a1_g200|{q}"], run.november(geo)["rows"]
    gaps = {"random sets": float(np.max(np.abs(skill - was)))}
    gaps |= {s: abs(r["on_primitive"]["conditional_skill"] - stored[s]["conditional_skill"]) for s, r in out["rows"].items() if r["primitive"] == q}
    chk = out.setdefault("against_november", {"tolerance": SAME, "returns_november": True, "largest_difference": {}})
    chk["largest_difference"][q] = gaps
    if not max(gaps.values()) <= SAME:
        chk["returns_november"] = False
        print(f"WARNING {geo}: the raw arm does not return the November values on {q}: {gaps}. No change there is attributed to depth.", flush=True)


def over_units(run, pool, geo, name, out, z, o, unit, batch, skill, values):
    """On gene count: the November trend test for CytoTRACE (E7), and the comparison of unit_level_controls, the permutations shared by all columns (E8)."""
    sid, p, sets, row = c.sid_of(geo), z["detected_genes"], z["a1_g200"], out["rows"]["CytoTRACE"]
    strata = strata_1d(p, m_for(len(o)), c.rng_for(K_UNIT_STRATA, sid))
    t = sample_trend_test(residual(z["CytoTRACE"], [p], o, strata, "stratum_mean"), unit, o, batch, n_perm=1000 if run.dry else 100_000, rng=c.rng_for(K_UNIT, sid))
    row["trend_over_units"] = t | {"supported": supported({"t": t, "conditional_skill": row["on_primitive"]["conditional_skill"]}, "t")}
    unit, batch = (None if x is None else np.unique(x, return_inverse=True)[1] for x in (unit, batch))
    rest = (p, o, unit, batch, strata, 1000 if run.dry else u.N_PERM, (K_UNIT_SETS, sid))
    ckpt = run.checkpoint(f"{geo}|{name}|units", (len(u.FIELDS), sets.shape[1]))
    todo = ckpt.todo(u.BLOCK)
    by_set = dict(zip(u.FIELDS, c.fill(pool, u.block, ckpt, todo, ((sets[:, sl], skill[sl], *rest) for sl in todo), f"{geo} {name} over units")))
    values |= {f"{geo}|{name}|units|{f}": v for f, v in by_set.items()}
    by_score = dict(zip(out["rows"], u.block((np.column_stack([z[s] for s in out["rows"]]), None, *rest)).T))
    out["over_units"] = {"sets": u.sets_row(by_set), "scores": {
        s: u.score_row(dict(zip(u.FIELDS, v.tolist())), by_set["tau"], out["rows"][s]["spearman_with_stage"], None) for s, v in by_score.items()}}


def read_floors(run, pool, geo, name, out, draws, values):
    """The permutation floor of the first 200 sets, one primitive after the other; a finished one counts. Both arms have the same streams."""
    z, sid = np.load(run.work / f"{geo}_{name}.npz"), c.sid_of(geo)
    sets, o, above = z["a1_g200"][:, :FLOOR_SETS], run.stage(geo)[0][z["keep"]], out.setdefault("above_floor", {})
    k = sets.shape[1]
    for pi, q in enumerate(PRIMS):
        p = z[q]
        labels = strata_1d(p, m_for(len(o)), c.rng_for(K_STRATA, sid, pi))
        fl = c.perm_floors(pool, run.checkpoint(f"{geo}|{name}|{q}|floor", (k,)), sets, p, o, labels, (K_FLOOR, sid, pi), draws, f"{geo} {name} {q} floor")
        values[f"{geo}|{name}|{q}|floor"] = fl
        above[q] = c.share(int(np.sum(values[f"{geo}|{name}|{q}|skill"][:k] > fl)), k)
        above[q]["below_5_percent"] = above[q]["share"] < 0.05


def november(run, geo):
    """The outcomes at raw depth on all cells, in the layout of an arm. November had four primitives jointly where this plan has three."""
    d = run.november(geo)
    if not d:
        return {}
    out = {"rows": {}, "above_floor": {q: c.share(v["above"], v["of"]) for q, v in c.november_floors(run, geo).items() if q in PRIMS}}
    for s in (s for s in SCORES if s in d["rows"]):
        r = d["rows"][s]
        v = r["vs_controls"]["a1_g200"]
        out["rows"][s] = {"on_primitive": {"conditional_skill": r["conditional_skill"], "controls_p975": v["control_p975"], "exceeds": v["exceeds_p975"]},
                          "jointly": {"conditional_skill": r["conditional_skill_joint"], "controls_p975": v["joint_control_p975"], "exceeds": v["joint_exceeds_p975"]}}
    if "sample_test" in d["rows"]["CytoTRACE"]:
        out["rows"]["CytoTRACE"]["trend_over_units"] = d["rows"]["CytoTRACE"]["sample_test"] | {"supported": supported(d["rows"]["CytoTRACE"])}
    units = json.loads(UNIT_RESULT.read_text())["data_sets"].get(geo, {}).get("by_primitive", {})
    if "detected_genes" in units:
        out["over_units"] = {"source": "unit_level_controls, 19 December", "scores": {
            s: {k: r[k] for k in ("tau", "p", "controls_p975", "exceeds", "at_or_above_the_score", "controls")} for s, r in units["detected_genes"]["scores"].items() if s in SCORES}}
    # stored in November on the thinned cells: cells and stages are lined up if CytoTRACE's row returns it
    out["cytotrace_at_1000_counts"] = d["depth"]["thinned"]["1000"].get("cytotrace_conditional_skill_on_thinned_gene_count")
    return out


def outcomes(arm):
    """Every outcome of an arm that a prediction names, or could have named, as yes or no."""
    out = {f"random sets|{q}|more than half above the floor": v["share"] > 0.5 for q, v in arm.get("above_floor", {}).items()}
    for s, r in arm.get("rows", {}).items():
        out |= {f"{s}|{where}": r[where]["exceeds"] for where in ("on_primitive", "jointly") if where in r}
        out |= {f"{s}|trend_over_units": r["trend_over_units"]["supported"]} if "trend_over_units" in r else {}
    return out | {f"{s}|over_units": r["exceeds"] for s, r in arm.get("over_units", {}).get("scores", {}).items()}


def changes(d):
    """What accounts for a thinned outcome other than November's: depth only if the raw arm kept it, and only if that arm can be trusted."""
    nov, raw, thin = (outcomes(d.get(k, {})) for k in ("november", "raw", "thinned"))
    sound = d.get("raw", {}).get("against_november", {}).get("returns_november", True)
    return {k: "none" if thin[k] == nov[k] else "not attributed: the raw arm does not return the November values" if not sound
            else "not attributed: the raw arm was not finished" if k not in raw
            else "depth" if raw[k] == nov[k] else "the cell filter or the missing fourth primitive" for k in thin if k in nov}


def all_above(floors):
    """E1: False as soon as one finished share is one half or less, True only with all three, None while neither is known."""
    above = [s["share"] > 0.5 for s in floors.values()]
    return False if False in above else True if len(above) == len(PRIMS) else None


def predictions(d):
    void = {g: v["void"] for g, v in d.items() if "void" in v}
    thin = {g: v.get("thinned", {}) for g, v in d.items()}
    exceeds = lambda score, where: {g: v["rows"][score][where]["exceeds"] for g, v in thin.items() if where in v.get("rows", {}).get(score, {})}  # noqa: E731
    only = lambda yes, among=c.GEOS: {g: g in yes for g in among}  # noqa: E731
    e1 = {g: all_above(v.get("above_floor", {})) for g, v in thin.items()}
    rows = c.score_rows("E1", "more than half of the 200 sets are above the floor on each of the three primitives", only(c.GEOS),
                        {g: v for g, v in e1.items() if v is not None}, void)
    for pid, score, where, yes, among in (("E2", "CytoTRACE", "on_primitive", (Z1, Z2, MM), c.GEOS), ("E3", "CytoTRACE", "jointly", (Z1, Z2, XE), c.GEOS),
                                          ("E4", "SR", "jointly", (Z1, Z2, XE), c.GEOS), ("E5", "CCAT", "jointly", (), c.GEOS),
                                          ("E6", "MCE", "jointly", (), (Z1, Z2))):
        rows += c.score_rows(pid, f"{score} exceeds the controls, {where.replace('_', ' ')}", only(yes, among), exceeds(score, where), void)
    trend = {g: v["rows"]["CytoTRACE"]["trend_over_units"]["supported"] for g, v in thin.items() if "trend_over_units" in v.get("rows", {}).get("CytoTRACE", {})}
    rows += c.score_rows("E7", "CytoTRACE's residual trend is supported over units", only((Z1, Z2, S1, S2), (Z1, Z2, S1, S2, MM)), trend, void)
    tau = {g: v["over_units"]["scores"]["CytoTRACE"]["exceeds"] for g, v in thin.items() if "over_units" in v}
    return rows + c.score_rows("E8", "over units, CytoTRACE's tau on gene count exceeds the 97.5th percentile of the sets'",
                               only((Z1, Z2), (Z1, Z2, S1, S2, MM)), tau, void)


if __name__ == "__main__":
    c.main(__doc__, HERE, blind, analyse, extra=[UNITS / "unit_level_controls.py", UNITS / "unit_stats.py"])
