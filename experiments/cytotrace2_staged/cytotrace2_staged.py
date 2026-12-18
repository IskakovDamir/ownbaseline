#!/usr/bin/env python3
"""
cytotrace2_staged.py: CytoTRACE 2 on the staged series, at raw depth.

    python3 experiments/cytotrace2_staged/cytotrace2_staged.py blind [--series GSE169210,...]
    python3 experiments/cytotrace2_staged/cytotrace2_staged.py analyse --procs 4
    python3 experiments/cytotrace2_staged/cytotrace2_staged.py --dry-run --procs 2

Plan: PREREG_cytotrace2_staged.md. `blind` scores every cell with the installed tool (score_chunk.py, in
~/.ct2) and reads no label. The cells of a series are shuffled once and split into round(n / 5,000)
chunks; a chunk is written as dense text, scored and deleted, and its scores are kept, so a stopped run
continues at the chunk it was in, also after a commit to the shared module. A series that is not scored by
the plan's deadline, or is left out with --series, is void. `analyse` is the November statistics on the scores. The dry run takes the first
1,500 cells, random labels and a made-up score; the tool itself is tested in test_cytotrace2_staged.py.

results/cytotrace2_staged.json         rows, verdicts, the case of the paper that applies
results/cytotrace2_staged_values.npz   <data set>|gene_count and |joint, the conditional skill of every random set
"""
import argparse
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import sprint12_common as c  # noqa: E402
from breadth_analyse import rho, sample_trend_test, supported  # noqa: E402
from common import load_degree  # noqa: E402
from stats import conditional_skill, residual  # noqa: E402

from own_baseline.conditional_null import m_for, strata_1d  # noqa: E402

MOUSE = "GSE169210"
ORDER = (MOUSE, "GSE106474", "GSE112294", "GSE223922", "GSE113074")
CHUNK, MODEL_GENES, FEW_GENES, N_DRAWS, N_PERM = 5000, 14_271, 9000, 200, 100_000
DEADLINE = datetime(2026, 12, 20, 12, 0, tzinfo=c.STOP.tzinfo)                 # the plan's, for the scores
CT2 = Path.home() / ".ct2"
RESOURCES = CT2 / "lib/python3.12/site-packages/cytotrace2_py/resources"
ONE_THREAD = dict.fromkeys(("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"), "1")


# ---- what the tool receives ----------------------------------------------------------------------
def model_genes():
    return {line.rsplit(",", 1)[-1] for line in (RESOURCES / "features_model_training.csv").read_text().splitlines()[1:]}


def mouse_symbols(genes):
    """
    The original-case symbol of each prepared column of GSE169210, from the gene column of the first plate
    table. The preparation kept one alias of a row, upper-cased; the same alias is taken here as it was written.
    """
    with tarfile.open(c.paths(MOUSE)["run"] / "raw" / "GSE169210_RAW.tar", "r|") as tf:
        member = next(m for m in tf if m.name.endswith(".txt.gz"))
        with gzip.open(io.BytesIO(tf.extractfile(member).read()), "rt") as fh:
            fh.readline()
            rows = [line.split("\t", 1)[0].split(";") for line in fh]
    scaffold, model, seen = load_degree(), model_genes(), {}
    for alias in rows:
        pick = next((a for a in alias if a.upper() in scaffold), alias[0])
        if pick.upper() not in seen or pick in model:       # two columns were written in two ways: the model's spelling
            seen[pick.upper()] = pick
    if sorted(seen) != list(genes):
        raise SystemExit("the plate table does not give back the prepared columns of GSE169210")
    return [seen[g] for g in genes]


def symbols(geo, genes):
    """The species branch, and the name under which the tool sees each column."""
    return ("mouse", mouse_symbols(genes)) if geo == MOUSE else ("human", [g.upper() for g in genes])


def write_text(x, names, path):
    """Genes in rows, cells in columns, tab-delimited: the only input the tool takes. Of columns with one name the first is kept."""
    first = np.sort(np.unique(names, return_index=True)[1])
    x = x[:, first].astype(np.int64).tocsc()
    with open(path, "w") as fh:
        fh.write("\t".join(["", *(f"c{i}" for i in range(x.shape[0]))]) + "\n")
        for j, at in enumerate(first):
            row, col = ["0"] * x.shape[0], slice(x.indptr[j], x.indptr[j + 1])
            for i, v in zip(x.indices[col].tolist(), x.data[col].tolist()):
                row[i] = str(v)
            fh.write(names[at] + "\t" + "\t".join(row) + "\n")
    return len(names) - len(first)


def check_models():
    """The weights and gene tables of the installed tool are the ones recorded in models.sha256."""
    for line in (HERE / "models.sha256").read_text().splitlines():
        digest, name = line.split()
        if c.sha256(RESOURCES / name) != digest:
            raise SystemExit(f"{name} in ~/.ct2 is not the recorded file")


# ---- scoring -------------------------------------------------------------------------------------
def score_tag(run, x, names):
    """
    What a score depends on: this file and the three beside it, as the lock hashed them, the counts and the gene
    names. The plan and the shared code are left out: a commit to them between two calls must not void the scores.
    """
    h = hashlib.sha256("".join(run.own[c.key_of(p)] for p in (HERE / "cytotrace2_staged.py", *run.extra)).encode())
    for part in (x.data, x.indices, x.indptr, "\n".join(names).encode()):
        h.update(part)
    return h.hexdigest()[:12]


def run_tool(text, species, out, work):
    r = subprocess.run([CT2 / "bin" / "python", HERE / "score_chunk.py", text, species, out, work],
                       capture_output=True, text=True, env=os.environ | ONE_THREAD)
    if r.returncode:
        raise SystemExit(f"score_chunk.py failed on {text}:\n{r.stdout[-1500:]}\n{r.stderr[-3000:]}")


def score_cells(tag, x, names, species, key, folder, code="", procs=1, size=CHUNK, scorer=run_tool, deadline=None):
    """Both score columns for the rows of x, in their order, and the facts of the run. Chunks on disk are not redone."""
    folder.mkdir(parents=True, exist_ok=True)
    n, t0 = x.shape[0], time.time()
    todo = np.array_split(c.rng_for(*key).permutation(n), max(1, round(n / size)))
    late = lambda: deadline is not None and datetime.now(deadline.tzinfo) >= deadline  # noqa: E731

    def one(i):
        cells, kept = todo[i], folder / f"chunk_{i:03d}.npz"
        if not kept.is_file():
            if late():
                raise c.OutOfTime(tag)
            c.wait_for_mount()
            text, part, work = folder / f"chunk_{i:03d}.txt", folder / f"part_{i:03d}.npz", folder / f"work_{i:03d}"
            try:
                dropped = write_text(x[cells], names, text)
                scorer(text, species, part, work)
            finally:
                text.unlink(missing_ok=True)
                shutil.rmtree(work, ignore_errors=True)
            got = dict(np.load(part))
            if not all(len(got[k]) == len(cells) and np.isfinite(got[k]).all() for k in ("score", "pre_knn")):
                raise SystemExit(f"{tag} chunk {i}: missing or non-finite scores")
            c.save(kept, code=code, cells=cells, dropped=dropped, **got)
            part.unlink()
        z = dict(np.load(kept))
        if str(z["code"]) != code or not np.array_equal(z["cells"], cells):
            raise SystemExit(f"{kept} was written by other code or for other cells; move it away first")
        return cells, z

    out, metas = {k: np.full(n, np.nan) for k in ("score", "pre_knn")}, []
    with ThreadPoolExecutor(procs) as pool:
        for i, (cells, z) in enumerate(pool.map(one, range(len(todo))), 1):
            for k in out:
                out[k][cells] = z[k]
            metas.append(json.loads(str(z["meta"])) | {"dropped": int(z["dropped"])})
            spent = (time.time() - t0) / 60
            print(f"{datetime.now():%H:%M} {tag} chunk {i}/{len(todo)}: {metas[-1]['seconds']:.0f} s, {metas[-1]['peak_gb']} GB, "
                  f"{spent:.1f} min so far, about {spent / i * (len(todo) - i):.0f} min left", flush=True)
    if late():
        raise c.OutOfTime(tag)
    same = {k: metas[0][k] for k in ("matched_genes", "dropped", "settings", "versions")}
    if any(m[k] != v for m in metas for k, v in same.items()):
        raise SystemExit(f"{tag}: the chunks disagree on matched genes, settings or library versions")
    same["symbols_dropped"] = same.pop("dropped")
    return out, {"species": species, **same, "share_of_model_genes": same["matched_genes"] / MODEL_GENES, "below_9000": same["matched_genes"] < FEW_GENES,
                 "share_of_counts_reaching_the_model": sum(m["model_counts"] for m in metas) / float(x.sum(dtype=np.float64)),
                 "chunks": [len(t) for t in todo], "tool_seconds": round(sum(m["seconds"] for m in metas), 1),
                 "peak_gb": max(m["peak_gb"] for m in metas), "warnings": sorted({w for m in metas for w in m["warnings"]}),
                 "finished": datetime.now(DEADLINE.tzinfo).isoformat(timespec="seconds")}


def made_up(genes_per_cell, key):
    noise = c.rng_for(*key).normal(size=(2, len(genes_per_cell)))
    score = np.argsort(np.argsort(genes_per_cell)) / len(genes_per_cell) + noise[0]
    return {"score": score, "pre_knn": score + noise[1]}, {"made_up": True}


def blind(run):
    outputs, reads, inputs, facts, lock = [], [], [], {}, run.code
    if not run.dry:
        if run.manifest.is_file():
            raise SystemExit(f"{run.manifest} exists and is not overwritten")
        check_models()
    for geo in run.series(ORDER):
        c.wait_for_mount()
        key, src = (1240, c.sid_of(geo)), c.sources(geo)
        x, genes = c.counts(geo, run.n)
        if not np.array_equal(x.data, np.rint(x.data)):
            raise SystemExit(f"{geo}: the matrix does not hold raw counts")
        species, names = symbols(geo, genes)
        run.code = score_tag(run, x, names)                 # the tag of the chunks and of the series file
        path = run.kept(geo, "scores")
        if path is None:
            found = np.asarray((x > 0).sum(axis=1)).ravel()
            try:
                out, fact = made_up(found, key) if run.dry else score_cells(geo, x, names, species, key, run.work / geo, run.code, run.procs, deadline=DEADLINE)
            except c.OutOfTime:
                print(f"{geo}: not scored by {DEADLINE:%Y-%m-%d %H:%M}; this series and the ones after it are void in v1", flush=True)
                break
            fact["finished_at_commit"] = run.locked.get("head")
            path = run.write_blind(geo, "scores", {**out, "detected_genes": found, "facts": json.dumps(fact)})
        outputs.append(path)
        facts[geo] = json.loads(str(np.load(path)["facts"]))
        reads += [src[k] for k in ("signatures", "cells", "labels", "control_values")]
        inputs.append(src["counts"])
        print(geo, json.dumps(facts[geo]), flush=True)
    if not outputs:
        raise SystemExit("no series was scored; no manifest is written")
    run.code = lock                                         # the manifest carries the full state, shared code included
    run.write_manifest(outputs, reads, inputs, facts)


# ---- analysis ------------------------------------------------------------------------------------
def rows_of(pool, run, geo, sets, values):
    """The statistics of the plan for the score and, without a verdict, for the value before neighbour smoothing."""
    sc, frame = np.load(run.work / f"{geo}_scores.npz"), c.primitives(geo, run.n)
    o, sample, batch = run.stage(geo)
    sid, n, gc, joint = c.sid_of(geo), len(o), frame["detected_genes"], [frame[q] for q in c.JOINT]
    if not np.array_equal(sc["detected_genes"], gc) or len(sets) != n:
        raise SystemExit(f"{geo}: scores, random sets and labels do not hold the same cells in the same order")
    skill = {k: c.skills(pool, run.checkpoint(f"{geo}|{k}", (sets.shape[1],)), sets, covs, o, f"{geo} {k}")
             for k, covs in (("gene_count", [gc]), ("joint", joint))}
    values |= {f"{geo}|{k}": v for k, v in skill.items()}
    strata, rows = strata_1d(gc, m_for(n), c.rng_for(1241, sid)), {}
    jobs = [(sc[col][:, None], gc, o, strata, (1242, sid, ci), 10 if run.dry else N_DRAWS) for ci, col in enumerate(("score", "pre_knn"))]
    for ci, (col, floor) in enumerate(zip(("score", "pre_knn"), pool.map(c.perm_floor_block, jobs, chunksize=1))):
        s, floor = sc[col], float(floor[0])
        cs, r = conditional_skill(s, [gc], o), rho(s, o)
        row = {"spearman_with_stage": r, "direction": c.direction(r), "spearman_with_gene_count": rho(s, gc), "conditional_skill": cs,
               "permutation_floor": floor, "clears_floor": bool(cs > floor), "gene_count": c.against(cs, skill["gene_count"]),
               "joint": c.against(conditional_skill(s, joint, o), skill["joint"]), "trend": None}
        if sample is not None:                              # stratum means decide, least squares is the sensitivity, as in November
            for which, key in (("stratum_mean", "trend"), ("linear", "trend_linear")):
                res = residual(s, [gc], o, strata, which)
                row[key] = sample_trend_test(res, sample, o, batch, n_perm=2000 if run.dry else N_PERM, rng=c.rng_for(1243, sid, ci))
                row[key]["supported"] = supported(row, key)
        rows[col] = row
    return {"cells": n, "units": None if sample is None else len(np.unique(sample)), **rows}


def analyse(run):
    facts, data, values = json.loads(run.manifest.read_text())["checks"], {}, {}
    with Pool(run.procs) as pool:
        for geo in ORDER:
            family = "in species" if geo == MOUSE else "out of species: descriptive, no prediction"
            data[geo] = {"family": family, "void": None if geo in facts else "no scores in the manifest: left out, or not scored by the deadline of the plan"}
            if geo not in facts:
                continue
            c.wait_for_mount()
            t0, sets = time.time(), np.load(c.sources(geo)["signatures"])["a1_g200"][:run.n, :40 if run.dry else None]
            try:
                data[geo] |= {"blind": facts[geo], **rows_of(pool, run, geo, sets, values)}
            except c.OutOfTime:
                data[geo]["void"] = "not analysed by the stopping time of the shared rules"
                continue
            if not run.dry:
                z = np.load(c.sources(geo)["control_values"])
                data[geo]["max_difference_from_november_sets"] = max(
                    float(np.abs(values[f"{geo}|{k}"] - z[f"full|a1_g200|{q}"]).max()) for k, q in (("gene_count", "detected_genes"), ("joint", "joint")))
            print(f"{geo}: {len(sets):,} cells, {sets.shape[1]} sets, {time.time() - t0:.0f} s", flush=True)
    verdicts = predictions(data[MOUSE])
    run.write_result({"predictions": verdicts, "for_the_paper": paper_case(verdicts), "controls": "unsmoothed random gene sets", "data_sets": data}, values)


def predictions(d):
    """C1 to C4, on the CytoTRACE2_Score of GSE169210."""
    r = None if d["void"] else d["score"]
    rules = {"C1": ("the score falls with embryo time, Spearman -0.1 or below", lambda: r["spearman_with_stage"] <= -0.1, ("spearman_with_stage",)),
             "C2": ("conditional skill on gene count above its permutation floor", lambda: r["clears_floor"], ("conditional_skill", "permutation_floor")),
             "C3": ("above the 97.5th percentile of the random sets on the four primitives jointly", lambda: r["joint"]["exceeds"], ("joint",)),
             "C4": ("residual trend supported over embryos", lambda: r["trend"]["supported"], ("trend",))}
    return [{"id": pid, "data_set": MOUSE, "statement": text} | ({"verdict": "void", "reason": d["void"]} if r is None else
            {"verdict": "held" if rule() else "failed", "observed": {k: r[k] for k in shown}}) for pid, (text, rule, shown) in rules.items()]


def paper_case(verdicts):
    """Which sentence of "How the paper uses it" applies, with the erratum on a weak fall and the boundary label of the shared rules."""
    v, seen = {p["id"]: p["verdict"] for p in verdicts}, {p["id"]: p.get("observed") for p in verdicts}
    if v["C3"] == "void":
        return "no sentence: the row is void"
    if v["C3"] == "failed":
        say = "C3 fails: none of the five scores run on this series exceeds unsmoothed random gene sets on the four primitives jointly"
    elif v["C1"] == "held":
        say = ("C1 and C3 hold: it exceeds unsmoothed random gene sets at raw depth; the increment is "
               + ("supported" if v["C4"] == "held" else "not established") + " over embryos (C4)")
    elif seen["C1"]["spearman_with_stage"] < 0:
        say = "C3 holds and C1 fails: the score falls with embryo time by less than the registered 0.1; no claim that it adds"
    else:
        say = "C3 holds and C1 fails: the score runs against its authors' direction; no claim that it adds"
    label = seen["C3"]["joint"]["label"]
    return say + (f". {label}: the outcome depends on the sets drawn; no sentence in the abstract" if label else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", choices=["blind", "analyse"])
    ap.add_argument("--dry-run", action="store_true", help="both stages on the first 1,500 cells, random labels, made-up score, no lock")
    ap.add_argument("--procs", type=int, help="blind: chunks at a time, each several GB (default 1); otherwise workers (default 4)")
    ap.add_argument("--series", help="blind and dry run: comma-separated data sets")
    a = ap.parse_args()
    if (a.mode is None) != a.dry_run or (a.series and a.mode == "analyse"):
        ap.error("give one of: blind [--series ...], analyse, --dry-run [--series ...]")
    if a.series and (unknown := sorted(set(a.series.split(",")) - set(ORDER))):
        ap.error(f"not a data set of this plan: {', '.join(map(repr, unknown))}; they are {', '.join(ORDER)}")
    a.procs = a.procs or (1 if a.mode == "blind" else 4)
    run = c.Run(HERE, a)
    run.extra = [HERE / f for f in ("score_chunk.py", "models.sha256", "requirements-ct2.txt")]
    if a.dry_run:
        for old in (run.work, run.out):                     # both end in /dryrun
            shutil.rmtree(old, ignore_errors=True)
    if a.mode != "analyse":
        run.lock(with_manifest=False)
        blind(run)
    if a.mode != "blind":
        run.refuse_overwrite()
        run.lock(with_manifest=True)
        analyse(run)


if __name__ == "__main__":
    main()
