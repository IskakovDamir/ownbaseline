#!/usr/bin/env python3
"""Part C of PLAN.md, second half: every CytoTRACE value of the main text, with the port and with the R steps.

  python3 impact.py GSE223922     one data set, kept in <scratch>/cytotrace_r_check
  python3 impact.py               the missing ones, then the table of all six

The random sets, their stored conditional skills, the primitives, the strata and the permutation streams are those of
November and December. The port's values are computed here as well and have to return the stored ones, which shows that
only the score changes. Writes results/impact.json and prints a table.
"""
import json, sys
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare  # noqa: E402,F401  (sets the import paths)
sys.path.insert(0, str(compare.REPO / "experiments" / "equal_depth_controls"))   # the module, not the folder of its name

SAME = 1e-9


def rho(a, b):
    return float(spearmanr(a, b).statistic)


def data_set(geo):
    import sprint12_common as c
    from analyse import JOINT, conditional_skill, kang_taub, m_for, residual, rng_for, strata_1d
    from breadth_analyse import sample_trend_test
    sid, new = c.sid_of(geo), c.scratch_root() / "cytotrace_r_check"
    stage, unit, batch = c.read_stage(geo)
    prim, stored, nov = c.primitives(geo), c.raw_scores(geo), json.loads(c.sources(geo)["november"].read_text())["rows"]
    val = np.load(c.sources(geo)["control_values"])
    dec = np.load(compare.REPO / "experiments/equal_depth_controls/results/equal_depth_controls_values.npz")
    dec_rows = json.loads((compare.REPO / "experiments/equal_depth_controls/results/equal_depth_controls.json").read_text())["data_sets"][geo]
    out = {"series": geo}
    for arm in ("all", "kept", "thinned"):
        z = np.load(new / f"{geo}_{arm}.npz")
        keep = z["keep"]
        if arm == "all":
            fr, sets = prim, {"detected_genes": val["full|a1_g200|detected_genes"], "joint": val["full|a1_g200|joint"], "nothing": np.abs(val["full|a1_g200|marginal_tau"])}
            old = {"CytoTRACE": stored["CytoTRACE"], "GCS": stored["GCS"]}
            covs = list(JOINT)
        else:
            e = np.load(c.scratch_root() / "sprint12" / "equal_depth_controls" / f"{geo}_{'raw' if arm == 'kept' else 'thinned'}.npz")
            assert np.array_equal(e["keep"], keep)
            name = "raw" if arm == "kept" else "thinned"
            fr, sets = e, {k: dec[f"{geo}|{name}|{k}|skill"] for k in ("detected_genes", "joint")}
            old = {"CytoTRACE": e["CytoTRACE"], "GCS": e["GCS"]}
            covs = ["detected_genes", "pcc_x_degree", "shannon_entropy"]
        o = stage[keep]
        u, b = (None if v is None else np.asarray(v)[keep] for v in (unit, batch))
        p = np.asarray(fr["detected_genes"], dtype=np.float64)
        joint = [np.asarray(fr[q], dtype=np.float64) for q in covs]
        res = {"cells": len(keep)}
        for score, key in (("CytoTRACE", "cytotrace"), ("GCS", "gcs")):
            res[score] = {"spearman_port_with_r_steps": rho(old[score], z[key])}
            for who, s in (("port", old[score]), ("r_steps", z[key])):
                s = np.asarray(s, dtype=np.float64)
                r = {"spearman_with_stage": rho(s, o), "spearman_with_gene_count": rho(s, p),
                     "on_gene_count": c.against(conditional_skill(s, [p], o), sets["detected_genes"]), "jointly": c.against(conditional_skill(s, joint, o), sets["joint"])}
                if arm == "all":
                    t = kang_taub(s, o)
                    r["marginal_tau"], r["sets_with_larger_abs_marginal_tau"] = t, int(np.sum(sets["nothing"] > abs(t)))
                if u is not None and score == "CytoTRACE":
                    if arm == "all":        # strata and permutations of the November row
                        k = (sid, 0, 0) if geo in c.SERIES else (sid, 0)
                        strata, stream = strata_1d(p, m_for(len(o)), rng_for(7, *k)), rng_for(8, *k)
                    else:                   # those of equal_depth_controls
                        import equal_depth_controls as ed
                        strata, stream = strata_1d(p, m_for(len(o)), c.rng_for(ed.K_UNIT_STRATA, sid)), c.rng_for(ed.K_UNIT, sid)
                    t = sample_trend_test(residual(s, [p], o, strata, "stratum_mean"), u, o, b, n_perm=100_000, rng=stream)
                    t["supported"] = bool(t["p_two_sided"] < 0.05 and t["S"] * r["on_gene_count"]["conditional_skill"] > 0)
                    r["trend_over_units"] = {q: t[q] for q in ("tau", "p_two_sided", "supported", "samples")}
                res[score][who] = r
        was = nov["CytoTRACE"]["conditional_skill"], nov["CytoTRACE"]["conditional_skill_joint"]
        if arm != "all":
            w = dec_rows["raw" if arm == "kept" else "thinned"]["rows"]["CytoTRACE"]
            was = w["on_primitive"]["conditional_skill"], w["jointly"]["conditional_skill"]
        got = res["CytoTRACE"]["port"]
        gaps = [abs(a - b) for a, b in zip(was, (got["on_gene_count"]["conditional_skill"], got["jointly"]["conditional_skill"]))]
        res["port_returns_the_stored_values"] = {"largest_difference": max(gaps), "yes": max(gaps) <= SAME}
        if "trend_over_units" in got:
            s = nov["CytoTRACE"]["sample_test"] if arm == "all" else w["trend_over_units"]
            res["port_returns_the_stored_values"] |= {"stored_trend": {q: s[q] for q in ("tau", "p_two_sided")}}
        out[arm] = res
        print(geo, arm, json.dumps(res["port_returns_the_stored_values"]), flush=True)
    return out


def main():
    import sprint12_common as c
    done = lambda g: c.scratch_root() / "cytotrace_r_check" / f"impact_{g}.json"  # noqa: E731
    asked = sys.argv[1:]
    todo = asked or [g for g in c.GEOS if not done(g).exists()]
    if todo:
        with get_context("spawn").Pool(min(3, len(todo))) as pool:
            for r in pool.imap_unordered(data_set, todo, chunksize=1):
                done(r["series"]).write_text(json.dumps(r) + "\n")
    if asked:
        return
    rows = {g: json.loads(done(g).read_text()) for g in c.GEOS}
    (HERE / "results" / "impact.json").write_text(json.dumps({"plan": "PLAN.md", "data_sets": rows}, indent=1) + "\n")
    for score in ("CytoTRACE", "GCS"):
        print(f"\n{score}: port -> R steps; sets at or above out of 1,000; * exceeds, b at the boundary")
        for g, d in rows.items():
            for arm in ("all", "kept", "thinned"):
                a, b = d[arm][score]["port"], d[arm][score]["r_steps"]
                say = lambda r, k: f"{r[k]['conditional_skill']:+.3f} ({r[k]['at_or_above_the_score']}{'*' if r[k]['exceeds'] else ''}{'b' if r[k]['label'] else ''})"  # noqa: E731
                line = f"{g:11s}{arm:8s} same order {d[arm][score]['spearman_port_with_r_steps']:.3f} | stage {a['spearman_with_stage']:+.3f} -> {b['spearman_with_stage']:+.3f}"
                line += f" | gene count {say(a, 'on_gene_count')} -> {say(b, 'on_gene_count')} | joint {say(a, 'jointly')} -> {say(b, 'jointly')}"
                if "trend_over_units" in a:
                    line += " | units p " + " -> ".join(f"{r['trend_over_units']['p_two_sided']:.4f}{'+' if r['trend_over_units']['supported'] else '-'}" for r in (a, b))
                print(line)


if __name__ == "__main__":
    main()
