#!/usr/bin/env python3
"""
unit_level_controls.py: the trend test over embryo samples, run on the 1,000 random gene sets.

    python3 experiments/unit_level_controls/unit_level_controls.py analyse --procs 4
    python3 experiments/unit_level_controls/unit_level_controls.py cell-floor
    python3 experiments/unit_level_controls/unit_level_controls.py --dry-run --procs 2

Plan: PREREG_unit_level_controls.md. There is no blind stage: the sets, scores and primitives are the
files November hashed, and `analyse` refuses to start unless each of them still has that hash. The
strata are cut again from the November seed (5, data set, primitive), the strata of the permutation
floors, so no seed is chosen here. One stream per data set (1230, data set) permutes the stages, the
same for every set, score and primitive. The test itself is unit_stats.py.

The conditional skill of the sets is the one November stored. Those files are in no manifest, so they
must return the summary in the committed November results, and every 50th set is computed again.

A stopped run is resumed by the same command. The two-by-two count against the cell-level floor needs
the result of floor_all_sets. If that is not there yet the result says so, and `cell-floor` writes the
count to a file of its own later; it changes nothing that `analyse` wrote. `--dry-run` takes the first 1,500 cells, 12 sets and
random labels, and writes to results/dryrun.

results/unit_level_controls.json              shares, scores among the sets, the November values, the verdicts
results/unit_level_controls_values.npz        <data set>|<primitive>|<field>, one value per set, for the fields
                                              tau, p, S, sign and conditional_skill
results/unit_level_controls_cell_floor.json   what `cell-floor` writes
"""
import argparse
import hashlib
import json
import shutil
import sys
import time
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import sprint12_common as c  # noqa: E402  (before numpy: it sets one BLAS thread per process)
import numpy as np  # noqa: E402
import unit_stats  # noqa: E402
from analyse import summarise  # noqa: E402
from breadth_analyse import rho  # noqa: E402
from breadth_analyse import supported as supported_in_november  # noqa: E402
from own_baseline.conditional_null import m_for, strata_1d  # noqa: E402
from stats import conditional_skill  # noqa: E402

Z1, Z2, MM, S1, S2 = ORDER = ("GSE106474", "GSE112294", "GSE169210", "GSE223922", "GSE223922b")      # the five that name a unit
COUNT, PCC = PRIMS = c.JOINT[:2]
SCORES = {"CytoTRACE": COUNT, "SR": PCC, "CCAT": PCC, "MCE": PCC, "ORIGINS": PCC}     # the primitive November tested each one on
FIELDS = ("tau", "p", "S", "sign", "conditional_skill")
N_PERM, BLOCK, K_UNITS = 10_000, 50, 1230
TOLERANCE = 1e-9         # on values that November stored and that are computed again here without a random number
FLOORS = HERE.parent / "floor_all_sets" / "results"
MORE, FEWER = "more than half", "fewer than half"


def lock(run):
    """The shared lock, and what it does not know: unit_stats.py, the November results printed beside, and the November files."""
    run.lock(with_manifest=False)
    stats = HERE / "unit_stats.py"
    run.code = hashlib.sha256(run.code.encode() + stats.read_bytes()).hexdigest()[:12]
    if run.dry:
        return
    rel = [c.key_of(p) for p in (stats, *(c.sources(g)["november"] for g in ORDER))]
    if set(c.git("ls-files", "--", *rel).split()) != set(rel):
        raise SystemExit("commit these first: " + ", ".join(rel))
    dirty = c.git("status", "--porcelain", "--", *rel)
    if dirty:
        raise SystemExit("uncommitted changes:\n" + dirty)
    c.wait_for_mount()
    run.locked["november_files"] = november_files()


def november_files():
    """Every data file this analysis reads, with its SHA256, which must be the one recorded in November. Read as bytes."""
    known, out = c.recorded_hashes(), {}
    for path in dict.fromkeys(c.sources(g)[k] for g in ORDER for k in ("signatures", "scores", "cells", "labels")):
        key = c.key_of(path)
        out[key] = c.sha256(path)
        if known.get(key) != out[key]:
            raise SystemExit(f"{key} is not the file hashed in November")
    return out


def scores(geo, n):
    """The five scores of the plan, those the data set has."""
    out = c.raw_scores(geo)
    if geo == Z1:
        out["ORIGINS"] = c.columns(c.sources(geo)["scores"], ["origins"])["origins"]
    return {k: out[k][:n] for k in SCORES if k in out}


def block(args):
    """The test on a block of columns. The generator is made from the key, so every block has the same permutations."""
    columns, skill, p, o, unit, batch, strata, n_perm, key = args
    t = unit_stats.unit_table(columns, p, o, unit, batch, strata, n_perm, c.rng_for(*key), skill)
    return np.stack([t[f] for f in FIELDS])


def stored_skill(geo, q, sets, p, o, november):
    """The sets' conditional skill as November stored it, after two proofs that it is theirs. Returns (values, record)."""
    path = c.sources(geo)["control_values"]
    v = np.load(path)[f"full|a1_g200|{q}"]
    was, now = november["controls"]["a1_g200"][q]["conditional_skill"], summarise(v)
    gaps = [abs(now[k] - was[k]) for k in ("n", "mean", "fraction_positive")] + [abs(now["quantiles"][k] - x) for k, x in was["quantiles"].items()]
    some = range(0, sets.shape[1], 50)
    again = max(abs(conditional_skill(sets[:, j].astype(np.float64), [p], o) - v[j]) for j in some)
    if len(v) != sets.shape[1] or max(gaps) > TOLERANCE or again > TOLERANCE:
        raise SystemExit(f"{c.key_of(path)}: the stored conditional skills are not those of November's sets on {q}")
    return v, {"file": c.key_of(path), "sha256": c.sha256(path), "sets_computed_again": len(some), "largest_difference": float(again)}


def data_set(run, pool, geo, n_perm, values):
    """The results of one data set by primitive, as far as the stopping time lets them finish."""
    t0, sid = time.time(), c.sid_of(geo)
    frame, sc = c.primitives(geo, run.n), scores(geo, run.n)
    sets = np.load(c.sources(geo)["signatures"])["a1_g200"][:run.n, :12 if run.dry else None]
    o, unit, batch = run.stage(geo)
    unit, batch = (None if x is None else np.unique(x, return_inverse=True)[1] for x in (unit, batch))     # integers travel faster
    design = unit_stats.unit_design(o, unit, batch)
    november = run.november(geo)
    stored = november.get("rows", {})
    out = {"cells": len(o), "stages": len(np.unique(o)), "sets": sets.shape[1],
           **{k: design[k] for k in ("units", "units_dropped", "units_in_tested_batches", "batches_tested", "units_of_several_stages")},
           "pairs": int((design["stage"][design["pairs"][0]] != design["stage"][design["pairs"][1]]).sum()), "by_primitive": {}}
    if stored and (out["pairs"], out["units"]) != tuple(stored["CytoTRACE"]["sample_test"][k] for k in ("pairs", "samples")):
        raise SystemExit(f"{geo}: the units and pairs are not those of November")
    for q in PRIMS:
        strata = strata_1d(frame[q], m_for(len(o)), c.rng_for(5, sid, c.JOINT.index(q)))
        rest = (frame[q], o, unit, batch, strata, n_perm, (K_UNITS, sid))
        skill, record = (None, "computed here: a dry run") if run.dry else stored_skill(geo, q, sets, frame[q], o, november)
        ckpt = run.checkpoint(f"{geo}|{q}", (len(FIELDS), sets.shape[1]))
        todo = ckpt.todo(BLOCK)
        try:
            c.fill(pool, block, ckpt, todo, ((sets[:, sl], None if skill is None else skill[sl], *rest) for sl in todo), f"{geo} {q}")
        except c.OutOfTime:
            print(f"{geo} {q}: not finished by the stopping time, void", flush=True)
            continue
        by_set = dict(zip(FIELDS, ckpt.v))
        by_score = dict(zip(sc, block((np.column_stack(list(sc.values())), None, *rest)).T))
        values |= {f"{geo}|{q}|{f}": v for f, v in by_set.items()}
        out["by_primitive"][q] = {
            "sets": sets_row(by_set), "conditional_skill_of_the_sets": record,
            "scores": {k: score_row(dict(zip(FIELDS, v.tolist())), by_set["tau"], rho(sc[k], o), stored.get(k) if SCORES[k] == q else None)
                       for k, v in by_score.items()}}
    out["seconds"] = round(time.time() - t0, 1)
    return out


def sets_row(by_set):
    """How many sets pass over units, how many are supported in either direction, and how their tau is spread."""
    rule = [by_set[f] for f in ("p", "S", "conditional_skill")]

    def share(yes):
        r = c.share(int(yes.sum()), len(yes))
        return {"count": r.pop("above"), **r}
    return {"pass_over_units": share(unit_stats.passes(*rule)), "supported_in_either_direction": share(unit_stats.supported(*rule)),
            "p_below_0.05": int((by_set["p"] < 0.05).sum()), "tau": {str(x): float(np.quantile(by_set["tau"], x)) for x in (0.025, 0.25, 0.5, 0.75, 0.975)}}


def score_row(t, tau_of_sets, spearman, stored):
    """A score's test, its place among the sets, its direction by the shared rules and the November row."""
    place = c.against(t["tau"], tau_of_sets)
    del place["conditional_skill"]                                    # its name for the value; here the value is tau
    rule = [t[f] for f in ("p", "S", "conditional_skill")]
    out = t | {"supported": bool(unit_stats.supported(*rule)), "passes_over_units": bool(unit_stats.passes(*rule))} | place
    # the authors of all five call a higher value more potent (w6_direction/direction_check.py), so theirs falls with stage
    out |= {"spearman_with_stage": spearman, "authors_polarity": "higher = more potent", "runs_as_its_authors_state": spearman < 0,
            "exceeds_in_the_authors_direction": place["exceeds"] and spearman <= -0.1, "november": None}
    if stored:
        s = stored["sample_test"]
        if abs(stored["conditional_skill"] - t["conditional_skill"]) > TOLERANCE:
            raise SystemExit("a score does not return its November conditional skill: the cells or the stages are not those of November")
        out["november"] = {"tau": s["tau"], "p": s["p_two_sided"], "S": s["S"], "supported": supported_in_november(stored),
                           "conditional_skill": stored["conditional_skill"]}
    return out


def predictions(d):
    """U1 to U3, a row per data set. Nothing here is judged by eye."""
    done = lambda q: {g: v["by_primitive"][q] for g, v in d.items() if q in v["by_primitive"]}  # noqa: E731
    side = lambda x: MORE if x > 0.5 else FEWER if x < 0.5 else "one half"  # noqa: E731
    count, pcc = done(COUNT), done(PCC)
    exceeds = lambda by, score: {g: v["scores"][score]["exceeds"] for g, v in by.items() if score in v["scores"]}  # noqa: E731
    rows = c.score_rows("U1", "share of the random gene sets that pass over units on gene count", {g: FEWER if g == MM else MORE for g in ORDER},
                        {g: side(v["sets"]["pass_over_units"]["share"]) for g, v in count.items()})
    rows += c.score_rows("U2", "CytoTRACE's tau over units on gene count exceeds the 97.5th percentile of the sets'",
                         {g: g != MM for g in ORDER}, exceeds(count, "CytoTRACE"))
    for score, where in (("SR", ORDER), ("ORIGINS", (Z1,))):
        rows += c.score_rows("U3", f"{score}'s tau over units on PCC(x, degree) exceeds the 97.5th percentile of the sets'",
                             {g: False for g in where}, exceeds(pcc, score))
    return rows


def verdicts(rows):
    """One verdict per prediction, by the shared rule on missing parts, and whether GSE223922 holds on both of its draws."""
    out = {}
    for pid in dict.fromkeys(r["id"] for r in rows):
        mine = [r for r in rows if r["id"] == pid]
        got = [r["verdict"] for r in mine]
        held, void = got.count("held"), got.count("void")
        out[pid] = {"verdict": "failed" if "failed" in got else "held" if not void else "void" if not held else f"held on {held} of {len(got)}, the rest void",
                    "held": held, "failed": got.count("failed"), "void": void,
                    "GSE223922_held_on_both_draws": all(r["verdict"] == "held" for r in mine if r["data_set"] in (S1, S2))}
    return out


def for_the_paper(d):
    """Which sentence of the plan applies where, by point share. The last one speaks of every data set, so it waits for all five."""
    row = lambda q: {g: v["by_primitive"][q]["sets"]["pass_over_units"] for g, v in d.items() if q in v["by_primitive"]}  # noqa: E731
    shares = {f"{g}|{q}": r for q in PRIMS for g, r in row(q).items()}
    return {"more_than_half_pass": [k for k, r in shares.items() if r["share"] > 0.5],
            "elsewhere_pass": {k: f"{r['count']} of {r['sets']}" for k, r in shares.items() if r["share"] <= 0.5},
            "at_most_5_percent_pass_on_every_data_set": {q: all(r["share"] <= 0.05 for r in row(q).values()) if len(row(q)) == len(ORDER) else None for q in PRIMS}}


def cell_floor(run, values):
    """
    Per data set and primitive, the sets above the cell-level floor of floor_all_sets or not, by passing over units or not.
    That plan stores a floor for sets 1 to 50 and 201 to 1,000; November kept only counts for those between, so they are left out.
    """
    record, floors = (FLOORS / ("dryrun" if run.dry else "") / f for f in ("floor_all_sets.json", "floor_all_sets_values.npz"))
    if not record.is_file():
        return {"available": False, "reason": f"not available: {c.key_of(record)} does not exist. Once it does, `unit_level_controls.py cell-floor` "
                                              "writes this table to a file of its own."}
    d, z, rows = json.loads(record.read_text()), np.load(floors), {}
    for key in dict.fromkeys(k.rsplit("|", 1)[0] for k in values):
        geo, q = key.split("|")
        p, s, skill = (values[f"{key}|{f}"] for f in ("p", "S", "conditional_skill"))
        theirs = d["data_sets"].get(geo, {})
        if not theirs.get("finished"):
            rows[key] = {"available": False, "reason": "not available: floor_all_sets did not finish this data set"}
            continue
        floor, same = z[f"{key}|floor"][:len(p)], z[f"{key}|skill"][:len(p)]
        if len(same) != len(p) or np.abs(same - skill).max() > TOLERANCE:
            rows[key] = {"available": False, "reason": "not available: floor_all_sets holds other conditional skills for these sets"}
            continue
        has = np.isfinite(floor)
        above, over = (skill > floor)[has], unit_stats.passes(p, s, skill)[has]
        rows[key] = {"available": True, "sets_with_a_stored_floor": int(has.sum()), "above_the_floor_and_pass": int((above & over).sum()),
                     "above_the_floor_only": int((above & ~over).sum()), "pass_only": int((~above & over).sum()), "neither": int((~above & ~over).sum()),
                     "above_the_floor_on_all_sets": theirs["by_primitive"][q].get("all")}
    return {"available": any(r["available"] for r in rows.values()), "floor_all_sets": {k: d.get(k) for k in ("dry_run", "locked_at_commit", "head", "written")},
            "sha256": {c.key_of(f): c.sha256(f) for f in (record, floors)}, "by_data_set_and_primitive": rows}


def add_cell_floor(run):
    """The `cell-floor` command: the table above from the stored values, in a file beside the first result."""
    first, values, out = (run.out / f"{run.name}{end}" for end in (".json", "_values.npz", "_cell_floor.json"))
    if not first.is_file():
        raise SystemExit(f"{c.key_of(first)} does not exist: run analyse first")
    if out.exists():
        raise SystemExit(f"{c.key_of(out)} exists and is not overwritten")
    table = cell_floor(run, dict(np.load(values)))
    if not table["available"]:
        raise SystemExit(table.get("reason") or json.dumps(table["by_data_set_and_primitive"]))
    head = {k: run.locked.get(k) for k in ("ratified", "locked_at_commit", "head")}
    out.write_text(json.dumps({"plan": run.name, **head, "reads": {c.key_of(f): c.sha256(f) for f in (first, values)}, **table}, indent=1) + "\n")
    print(json.dumps(table), flush=True)


def analyse(run):
    n_perm = 1000 if run.dry else N_PERM
    res, values = {"permutations": n_perm, "min_cells_per_unit": unit_stats.MIN_CELLS, "data_sets": {}}, {}
    with Pool(run.procs) as pool:
        for geo in run.series(ORDER):
            c.wait_for_mount()
            res["data_sets"][geo] = r = data_set(run, pool, geo, n_perm, values)
            print(geo, json.dumps(r), flush=True)
    if not values:
        raise SystemExit("nothing was finished by the stopping time; no result file is written")
    res["predictions"] = predictions(res["data_sets"])
    res["verdicts"] = verdicts(res["predictions"])
    res["for_the_paper"] = for_the_paper(res["data_sets"])
    res["cell_floor"] = cell_floor(run, values)
    run.write_result(res, values)
    for k in ("verdicts", "for_the_paper", "cell_floor"):
        print(k, json.dumps(res[k]), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", choices=["analyse", "cell-floor"])
    ap.add_argument("--dry-run", action="store_true", help=f"the first {c.DRY_CELLS} cells, 12 sets, random labels, no lock")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--series", help="dry run only: comma-separated data sets")
    a = ap.parse_args()
    if (a.mode is None) != a.dry_run or (a.series and not a.dry_run):
        ap.error("give one of: analyse, cell-floor, --dry-run [--series ...]")
    run = c.Run(HERE, a)
    if a.dry_run:
        shutil.rmtree(run.out, ignore_errors=True)             # ends in /dryrun
    lock(run)
    if a.mode == "cell-floor":
        return add_cell_floor(run)
    run.refuse_overwrite()
    analyse(run)


if __name__ == "__main__":
    main()
