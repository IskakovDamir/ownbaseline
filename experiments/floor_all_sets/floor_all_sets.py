#!/usr/bin/env python3
"""
floor_all_sets.py: the permutation floor on the random gene sets that floor_extend.py left out.

    python3 experiments/floor_all_sets/floor_all_sets.py blind
    python3 experiments/floor_all_sets/floor_all_sets.py analyse --procs 8
    python3 experiments/floor_all_sets/floor_all_sets.py --dry-run --procs 2

Plan: PREREG_floor_all_sets.md. `blind` writes the strata of the four primitives and hashes every
file the analysis reads. `analyse` continues the strata (5, sid, primitive) and the streams
(6, sid, primitive, first set of the pair) of floor_extend.py on sets 201 to 1,000 (21 to 200 on
GSE113074), after it has recomputed the first sets and compared them with the November run. The
conditional skills are those November stored in files that no manifest lists, so before any floor
they must return the summaries in the committed November results, and every 50th is computed again
(unit_level_controls.stored_skill). At the shared stopping time it writes the data sets that are
complete.

results/floor_all_sets.json         shares, intervals, the check, the verdicts
results/floor_all_sets_values.npz   <data set>|<primitive>|floor and |skill, one value per set
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
UNITS = HERE.parent / "unit_level_controls"
sys.path[:0] = [str(HERE.parent), str(UNITS)]
import sprint12_common as c  # noqa: E402
import unit_level_controls as u  # noqa: E402
from own_baseline.conditional_null import m_for, strata_1d  # noqa: E402

ORDER = ("GSE106474", "GSE169210", "GSE112294", "GSE223922", "GSE223922b", "GSE113074")
LARGE, MOUSE = "GSE113074", "GSE169210"
TOLERANCE = 1e-9                  # the plan's, on the share and the three quantiles of the first sets
COUNT, PCC, SHANNON, LIBRARY = c.JOINT


def spans(geo, dry):
    """(sets recomputed as a check, first new set, one past the last new set), counted from 0."""
    if dry:
        return 4, 8, 16
    return (20, 20, 200) if geo == LARGE else (50, 200, 1000)


def blind(run):
    outputs, reads = [], [c.NOVEMBER / "floor_extended.json"]
    for geo in run.series(ORDER):
        c.wait_for_mount()
        src = c.sources(geo)
        frame = c.primitives(geo, run.n)
        m = m_for(len(frame[COUNT]))
        strata = {q: strata_1d(frame[q], m, c.rng_for(5, c.sid_of(geo), pi)) for pi, q in enumerate(c.JOINT)}
        outputs.append(run.kept(geo, "strata") or run.write_blind(geo, "strata", strata))
        reads += [src[k] for k in ("signatures", "cells", "labels", "november", "control_values")]
    run.write_manifest(outputs, reads, [], {})


def stored_skills(run, geo):
    """Per primitive the conditional skill of all 1,000 sets as November stored it, and the proof that it is theirs. Stops the run otherwise."""
    sets, frame, o = np.load(c.sources(geo)["signatures"])["a1_g200"], c.primitives(geo), run.stage(geo)[0]
    return {q: u.stored_skill(geo, q, sets, frame[q], o, run.november(geo)) for q in c.JOINT}


def same_as_november(skill, floor, stored):
    """The recomputed first sets against the stored share and floor quantiles. The streams are the same, so nothing should differ."""
    now = {"share": float(np.mean(skill > floor)), **{x: float(np.quantile(floor, float(x))) for x in stored["quantiles"]}}
    was = {"share": stored["share"], **stored["quantiles"]}
    return {"sets": len(floor), "recomputed": now, "november": was,
            "agrees": len(floor) == stored["sets"] and max(abs(now[x] - was[x]) for x in was) <= TOLERANCE}


def analyse(run):
    res, values = {"draws": 10 if run.dry else 200, "data_sets": {}}, {}
    c.wait_for_mount()
    proven = {geo: {} if run.dry else stored_skills(run, geo) for geo in run.series(ORDER)}
    print("stored conditional skills: " + ("a dry run computes its own" if run.dry else "those of the November sets, on every data set"), flush=True)
    with Pool(run.procs) as pool:
        for geo in run.series(ORDER):
            c.wait_for_mount()
            check, first, last = spans(geo, run.dry)
            sid, frame = c.sid_of(geo), c.primitives(geo, run.n)
            sets = np.load(c.sources(geo)["signatures"])["a1_g200"][:run.n, :last]
            strata = np.load(run.work / f"{geo}_strata.npz")
            o = run.stage(geo)[0]
            if run.dry:
                skill = {q: c.skills(pool, run.checkpoint(f"{geo}|{q}|skill", (last,)), sets, [frame[q]], o, f"{geo} {q} skill") for q in c.JOINT}
            else:
                skill = {q: v[:last] for q, (v, _) in proven[geo].items()}
            floors = {q: run.checkpoint(f"{geo}|{q}", (last,)) for q in c.JOINT}
            finished = True
            try:
                for part, a, b in (("check", 0, check), ("new sets", first, last)):
                    for pi, q in enumerate(c.JOINT):
                        c.perm_floors(pool, floors[q], sets, frame[q], o, strata[q], (6, sid, pi), res["draws"], f"{geo} {q} {part}", a, b)
            except c.OutOfTime:
                finished = False
            stored = None if run.dry else c.november_floors(run, geo)
            res["data_sets"][geo] = d = {"cells": len(o), **read(skill, {q: f.v for q, f in floors.items()}, stored, check, first, finished),
                                              "conditional_skill_of_the_sets": {q: record for q, (_, record) in proven[geo].items()}}
            for q in c.JOINT:
                values[f"{geo}|{q}|floor"], values[f"{geo}|{q}|skill"] = floors[q].v, skill[q]
            print(geo, json.dumps(d), flush=True)
    res["predictions"] = predictions(res["data_sets"])
    res["for_the_paper"] = {"all": kinds(res["data_sets"]), "without_the_mouse_series": kinds({g: d for g, d in res["data_sets"].items() if g != MOUSE})}
    run.write_result(res, values)


def read(skill, floor, stored, check, first, finished):
    """The shares of one data set. Old and new counts are pooled only if the first sets returned the November values on every primitive."""
    rows = {q: {} for q in c.JOINT}
    for q, r in rows.items():
        if stored and np.isfinite(floor[q][:check]).all():
            r["check"] = same_as_november(skill[q][:check], floor[q][:check], stored[q])
    pooled = stored is not None and all(r.get("check", {}).get("agrees", False) for r in rows.values())
    for q, r in rows.items():
        cs, fl = skill[q], floor[q]
        if finished:
            r["new"] = c.share(int(np.sum(cs[first:] > fl[first:])), len(fl) - first) | {"median_floor": float(np.median(fl[first:]))}
            r["all"] = c.share(stored[q]["above"] + r["new"]["above"], stored[q]["of"] + r["new"]["sets"]) if pooled else r["new"]
        elif stored:
            r["all"] = c.share(stored[q]["above"], stored[q]["of"])
    if stored and not pooled and finished:
        print("WARNING: the first sets do not return the November values; the new shares are reported alone", flush=True)
    return {"finished": finished, "pooled_with_november": pooled and finished, "by_primitive": rows}


def predictions(d):
    """G1 to G4 on the new sets. One failed cell fails a prediction; cells that did not finish are void."""
    above = lambda r: r["share"] > 0.5  # noqa: E731
    holds_half = lambda r: r["wilson95"][0] <= 0.5 <= r["wilson95"][1]  # noqa: E731
    five = [g for g in ORDER if g != LARGE]
    cells = {"G1": [(g, q, above) for g in five for q in (COUNT, PCC, LIBRARY)],
             "G2": [(g, SHANNON, above) for g in five if g != "GSE106474"],
             "G3": [("GSE106474", SHANNON, holds_half)],
             "G4": [(LARGE, q, above) for q in c.JOINT]}
    out = []
    for pid, named in cells.items():
        got = {}
        for g, q, rule in named:
            r = d.get(g, {"by_primitive": {}})["by_primitive"].get(q, {}).get("new")
            got[f"{g}|{q}"] = {"verdict": "void"} if r is None else {"verdict": "held" if rule(r) else "failed", "share": r["share"], "wilson95": r["wilson95"]}
        v = [x["verdict"] for x in got.values()]
        out.append({"id": pid, "verdict": "failed" if "failed" in v else "held" if "held" in v else "void",
                    "held_on": f"{v.count('held')} of {len(v)}", "void": v.count("void"), "cells": got})
    return out


def kinds(d):
    """The cells by the shared reading, on all sets, and the range the paper quotes."""
    cells = {f"{g}|{q}": r["all"] for g, v in d.items() for q, r in v["by_primitive"].items() if "all" in r}
    out = {k: [x for x, r in cells.items() if r["reading"] == k] for k in ("above one half", "undecided", "below one half")}
    order = sorted(cells, key=lambda x: cells[x]["share"])
    return {"cells": len(cells), **{f"number {k}": len(v) for k, v in out.items()}, "undecided": out["undecided"], "below one half": out["below one half"],
            "range": [{x: cells[x]["share"]} for x in (order[0], order[-1])] if order else []}


if __name__ == "__main__":
    c.main(__doc__, HERE, blind, analyse, extra=[UNITS / "unit_level_controls.py", UNITS / "unit_stats.py"])
