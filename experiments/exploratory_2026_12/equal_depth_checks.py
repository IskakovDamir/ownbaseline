#!/usr/bin/env python3
"""
equal_depth_checks.py: four checks on how the result of equal_depth_controls may be read.

    python3 experiments/exploratory_2026_12/equal_depth_checks.py <stage> [--series GSE106474,...]

NOT REGISTERED. Two reviewers made these checks after the registered result of equal_depth_controls was
known. They change no verdict of that plan, and the paper has to name every number from here as unregistered.

library_size   At 1,000 counts every cell has the same library size, so removing gene count there also
               holds library size fixed. At raw depth it does not. Here both are removed at raw depth.
matched        Random genes are lowly expressed, so their bar at 1,000 counts may be low for that reason.
               Here the sets are matched to CytoTRACE's signature by the rule of matched_controls, with
               detection rate and mean expression taken from the thinned matrix.
leave_one_out  CytoTRACE's registered trend over the samples of GSE106474, without one sample or one batch.
pipeline       CytoTRACE smooths its signature and the random sets of the plan are not smoothed. Here the
               first 300 of them pass through its own pipeline at 1,000 counts.

The statistics, the matching and the pipeline are the registered code, imported. Every data file is checked
against the hash in the plan's blind manifest, and whatever the plan stored and a stage computes again has
to come back. The data are read and never written. OWNBASELINE_EXPERIMENTS names the experiments folder of
the clone that holds them, if it is not this one.

Each stage writes results/equal_depth_<stage>.json after every data set. A data set that is in the file is
skipped, so the same line goes on where it stopped; delete the file to start over. One process, except for
the pipeline with its --procs workers. The pipeline takes about 1.3 CPU seconds per set and 1,000 cells,
which is 30 CPU hours for all six data sets, and keeps every ten finished sets under results/checkpoints.
"""
import argparse
import json
import os
import platform
import sys
import time
import zipfile
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = Path(os.environ.get("OWNBASELINE_EXPERIMENTS", HERE.parent))      # the folder with the plans, and the data beside it
sys.path[:0] = [str(EXP), str(EXP / "equal_depth_controls"), str(EXP / "matched_controls")]
import sprint12_common as c  # noqa: E402  (before numpy: it sets one BLAS thread)
import equal_depth_controls as plan  # noqa: E402
import matched_controls as matching  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from cytotrace_full import GCS_TOP_N  # noqa: E402

NOTE = "Not registered: made after the registered result of equal_depth_controls was known. It changes no verdict of that plan."
Z1, Z2, S1, S2 = plan.Z1, plan.Z2, plan.S1, plan.S2
SETS, PIPELINE_SETS, N_PERM = 1000, 300, 100_000
CONDITIONS = {"gene_count": ("detected_genes", "on_primitive"), "joint": ("joint", "jointly")}     # here -> (covariates, reading) in the plan
K_SETS = 9901                                                            # the reviewer's stream, so that no second draw was taken
READ, T0 = {}, time.time()


def say(*a):
    print(*a, f"[{time.time() - T0:.0f} s]", flush=True)


# ---------------------------------------------------------------------------------------
# What the plan stored
# ---------------------------------------------------------------------------------------
def checked(path):
    """The path, once the file has the hash that the plan recorded for it."""
    m = json.loads((EXP / "equal_depth_controls" / "blind_manifest.json").read_text())
    known, key = {v["path"]: v["sha256"] for v in m["files"].values()} | m["reads"] | m["blind_inputs"], c.key_of(path)
    READ[key] = c.sha256(path)
    if known.get(key) != READ[key]:
        raise SystemExit(f"{key} is not the file the plan hashed")
    return path


def blind(geo, arm):
    return np.load(checked(c.scratch_root() / "sprint12" / "equal_depth_controls" / f"{geo}_{arm}.npz"))


def stages(geo, keep):
    """Stage, sample and batch of the kept cells."""
    checked(c.sources(geo)["labels"])
    return [None if v is None else v[keep] for v in c.read_stage(geo)]


def registered(geo, arm):
    """The rows of the registered result, and a function that gives the conditional skills of its random sets."""
    folder = EXP / "equal_depth_controls" / "results"
    rows = json.loads((folder / "equal_depth_controls.json").read_text())["data_sets"][geo][arm]["rows"]
    values = np.load(folder / "equal_depth_controls_values.npz")
    return rows, lambda covariates: values[f"{geo}|{arm}|{covariates}|skill"]


def same(now, was, what):
    if not np.max(np.abs(np.asarray(now) - np.asarray(was))) <= 1e-9:
        raise SystemExit(f"{what} is not the registered value")


def skills(sets, covs, o):
    return np.array([plan.conditional_skill(s.astype(np.float64), covs, o) for s in sets.T])


# ---------------------------------------------------------------------------------------
# The matrix at 1,000 counts
# ---------------------------------------------------------------------------------------
def blocks_of(path, rows=8192):
    """The count matrix of an .npz of scipy.sparse, a block of cells at a time: GSE113074 takes more than 1 GB as a whole."""
    head = np.load(path)
    ptr, genes = head["indptr"], int(head["shape"][1])
    if head["format"].item() != b"csr":
        raise SystemExit(f"{path.name} does not hold cells by rows")
    with zipfile.ZipFile(path) as z, z.open("data.npy") as data, z.open("indices.npy") as indices:
        kinds = []
        for f in (data, indices):
            if np.lib.format.read_magic(f) != (1, 0):
                raise SystemExit(f"{path.name}: another version of the array format")
            kinds.append(np.lib.format.read_array_header_1_0(f)[2])
        for a in range(0, len(ptr) - 1, rows):
            p = ptr[a:a + rows + 1]
            v, i = (np.frombuffer(f.read(int(p[-1] - p[0]) * kind.itemsize), kind) for f, kind in zip((data, indices), kinds))
            yield sp.csr_matrix((v.astype(np.float32), i, p - p[0]), shape=(len(p) - 1, genes))


def draw(blocks, keep, detected, depth, rng):
    """
    controls.thin_counts, cell by cell with the same generator, on blocks of cells and into arrays of the known size.
    Stops unless the cells and their detected genes are the ones given.
    """
    ptr = np.concatenate([[0], np.cumsum(detected)]).astype(np.int32)
    data, indices = np.empty(ptr[-1], np.float32), np.empty(ptr[-1], np.int32)
    i = first = genes = 0
    for x in blocks:
        for cell in np.flatnonzero(np.asarray(x.sum(axis=1)).ravel() >= depth):
            of = slice(x.indptr[cell], x.indptr[cell + 1])
            drawn = rng.multivariate_hypergeometric(x.data[of].astype(np.int64), depth)
            nz = drawn > 0
            if i == len(keep) or keep[i] != first + cell or nz.sum() != detected[i]:
                raise SystemExit("the thinned matrix is not the registered draw")
            data[ptr[i]:ptr[i + 1]], indices[ptr[i]:ptr[i + 1]] = drawn[nz], x.indices[of][nz]
            i += 1
        first, genes = first + x.shape[0], x.shape[1]
    if i != len(keep):
        raise SystemExit("another set of cells was kept")
    return sp.csr_matrix((data, indices, ptr), shape=(len(keep), genes))


def signature_of(x, detected, rows=8192):
    """controls.gene_count_signature with its sums taken over blocks of cells, because it squares the whole matrix.
    Returns the signature's value per cell, its genes, and for every gene the number of cells that hold it and its mean expression."""
    (total, square, cross, cells), n = np.zeros((4, x.shape[1])), x.shape[0]
    for a in range(0, n, rows):
        b = x[a:a + rows]                                                # a copy
        cells += np.bincount(b.indices, minlength=x.shape[1])
        total += np.asarray(b.sum(axis=0)).ravel()
        cross += b.T @ detected[a:a + rows]
        b.data **= 2
        square += np.asarray(b.sum(axis=0)).ravel()
    spread = np.sqrt((n * square - total ** 2) * (n * (detected @ detected) - detected.sum() ** 2))
    r = np.where(spread > 0, (n * cross - total * detected.sum()) / np.where(spread > 0, spread, 1), 0)
    top = np.argsort(r)[-GCS_TOP_N:]
    return np.exp(x[:, top].toarray().mean(axis=1)), top, cells, total / n


def thinned(geo, z):
    """The log-normalised matrix of the thinned arm, what signature_of finds in it, and how far that signature is from the stored one."""
    x = draw(blocks_of(checked(c.sources(geo)["counts"])), z["keep"], z["detected_genes"], plan.DEPTH, c.rng_for(4, c.sid_of(geo), plan.DEPTH))
    x.data = np.log1p(x.data, dtype=np.float64)                          # common.lognorm: every library is the median one, so its factor is 1
    found = signature_of(x, z["detected_genes"])
    say(geo, "thinned", x.shape, x.nnz)
    return x, found, matching.rerun(geo, "signature", found[0], z["GCS"])


def scores_of(x, sets, dtype=np.float32, rows=2048):
    """The registered score_sets, its blocks of cells written into one array: a list of them and the joined copy would take GSE113074 over 2 GB."""
    out = np.empty((x.shape[0], len(sets)), dtype)
    for a in range(0, len(out), rows):
        out[a:a + rows] = c.score_sets(x[a:a + rows], sets, dtype)
    return out


# ---------------------------------------------------------------------------------------
# The stages: one function of a data set each, its docstring goes into the result file
# ---------------------------------------------------------------------------------------
def library_size(geo, _):
    """CytoTRACE and the 1,000 random sets at raw depth on the cells kept at 1,000 counts, gene count and log library size removed."""
    z, (rows, stored) = blind(geo, "raw"), registered(geo, "raw")
    o, genes, score, sets = stages(geo, z["keep"])[0], z["detected_genes"], z["CytoTRACE"], z["a1_g200"]
    checked(c.sources(geo)["cells"])
    covs = [genes, c.primitives(geo)["log10_library_size"][z["keep"]]]
    alone = rows["CytoTRACE"]["on_primitive"]
    same(plan.conditional_skill(score, [genes], o), alone["conditional_skill"], f"{geo}: CytoTRACE on gene count")
    same(skills(sets[:, ::50], [genes], o), stored("detected_genes")[::50], f"{geo}: the random sets on gene count")
    return {"cells": len(o), "gene_count_and_library_size": c.against(plan.conditional_skill(score, covs, o), skills(sets, covs, o)),
            "gene_count_alone_registered": alone}


def matched(geo, _):
    """CytoTRACE and its unsmoothed signature at 1,000 counts among 1,000 unsmoothed sets matched to the signature on detection rate and mean expression in the thinned matrix."""
    z, (rows, _) = blind(geo, "thinned"), registered(geo, "thinned")
    x, (_, signature, detected_in, expression), gap = thinned(geo, z)
    detection = detected_in / x.shape[0]
    near = matching.neighbours(detection, expression, np.flatnonzero(detected_in >= matching.MIN_CELLS), signature)
    genes = matching.matched_sets(near, SETS, (K_SETS, c.sid_of(geo)))
    sets = scores_of(x, genes)
    del x
    say(geo, "sets drawn and scored")
    o = stages(geo, z["keep"])[0]
    out = {"cells": len(o), "signature_max_abs_diff_vs_stored": gap, "balance": matching.balance(detection, expression, signature, genes, near),
           "rows": {"signature": {}, "CytoTRACE": {}}}
    for cond, (covariates, reading) in CONDITIONS.items():
        covs = [z[q] for q in plan.COVS[covariates]]
        of_sets = skills(sets, covs, o)
        for name, key in (("signature", "GCS"), ("CytoTRACE", "CytoTRACE")):
            value = plan.conditional_skill(z[key], covs, o)
            same(value, rows[key][reading]["conditional_skill"], f"{geo}: {name}, {cond}")
            out["rows"][name][cond] = c.against(value, of_sets)
    return out


def without_each(of, trend):
    """The trend on the cells left when one value of `of` is taken out, for every value."""
    return {str(v): trend(of != v) for v in np.unique(of)}


def leave_one_out(geo, _):
    """The registered trend of CytoTRACE over samples at 1,000 counts, with one sample or one batch left out. The residual on gene count and its strata stay those of all cells."""
    z, (rows, _) = blind(geo, "thinned"), registered(geo, "thinned")
    (o, sample, batch), genes, sid = stages(geo, z["keep"]), z["detected_genes"], c.sid_of(geo)
    strata = plan.strata_1d(genes, plan.m_for(len(o)), c.rng_for(plan.K_UNIT_STRATA, sid))
    resid, skill = plan.residual(z["CytoTRACE"], [genes], o, strata, "stratum_mean"), plan.conditional_skill(z["CytoTRACE"], [genes], o)

    def trend(cells):
        t = plan.sample_trend_test(resid[cells], sample[cells], o[cells], batch[cells], n_perm=N_PERM, rng=c.rng_for(plan.K_UNIT, sid))
        return t | {"supported": plan.supported({"t": t, "conditional_skill": skill}, "t")}

    whole, was = trend(np.ones(len(o), bool)), rows["CytoTRACE"]["trend_over_units"]
    same([whole["tau"], whole["p_two_sided"]], [was["tau"], was["p_two_sided"]], f"{geo}: the trend over all samples")
    return {"cells": len(o), "all_samples": whole, "without_sample": without_each(sample, trend), "without_batch": without_each(batch, trend)}


def pipeline(geo, a):
    """CytoTRACE at 1,000 counts among random sets that took the place of its signature and passed through its pipeline: similarity matrix, non-negative least squares, diffusion, chunk seed."""
    z, (rows, stored) = blind(geo, "thinned"), registered(geo, "thinned")
    x, (value, *_), gap = thinned(geo, z)
    sets = scores_of(x, np.load(checked(c.sources(geo)["signatures"]))["a1_g200_sets"][:a.sets], np.float64)
    out = {"signature_max_abs_diff_vs_stored": gap, "sets_max_abs_diff_vs_stored": matching.rerun(geo, "random sets", sets, z["a1_g200"][:, :a.sets])}
    through = np.column_stack([value, np.exp(sets)])                     # column 0 is the signature: its way through the pipeline is CytoTRACE
    del sets
    ckpt = c.Checkpoint(a.out / "checkpoints" / f"equal_depth_pipeline_{geo}_{a.sets}_{c.sha256(__file__)[:12]}.npz", through.shape)
    done = matching.through_pipeline(x, through, a.procs, ckpt, f"{geo} pipeline")
    del x, through
    out["cytotrace_max_abs_diff_vs_stored"] = matching.rerun(geo, "CytoTRACE", done[:, 0], z["CytoTRACE"])
    o = stages(geo, z["keep"])[0]
    out |= {"cells": len(o), "in_its_pipeline": {}, "same_sets_unsmoothed": {}}
    for cond, (covariates, reading) in CONDITIONS.items():
        covs = [z[q] for q in plan.COVS[covariates]]
        ours = plan.conditional_skill(z["CytoTRACE"], covs, o)
        same(ours, rows["CytoTRACE"][reading]["conditional_skill"], f"{geo}: CytoTRACE, {cond}")
        out["in_its_pipeline"][cond] = c.against(ours, skills(done[:, 1:], covs, o))
        out["same_sets_unsmoothed"][cond] = c.against(ours, stored(covariates)[:a.sets])
    return out


STAGES = {"library_size": (library_size, (Z1, Z2, S1, S2)), "matched": (matched, plan.ORDER), "leave_one_out": (leave_one_out, (Z1,)),
          "pipeline": (pipeline, plan.ORDER)}


def run(stage, check, series, order, a):
    """One data set after the other, each written when it is done. What the file already holds is kept and not computed again."""
    path, sets = a.out / f"equal_depth_{stage}.json", a.sets if stage == "pipeline" else SETS
    head = {"check": stage, "registered": False, "plan": "equal_depth_controls", "note": NOTE, "what": " ".join(check.__doc__.split()),
            "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}}
    head |= {} if stage == "leave_one_out" else {"sets": sets, "genes_per_set": 200}
    out = json.loads(path.read_text()) if path.is_file() else head | {"data_sets": {}}
    if {k: out.get(k) for k in head} != head:
        raise SystemExit(f"{path.name} was written with other settings; move it away first")
    for geo in series:
        if geo in out["data_sets"]:
            say(geo, "is in", path.name)
            continue
        READ.clear()
        t0, d = time.time(), check(geo, a)
        d |= {"written": datetime.now().astimezone().isoformat(timespec="seconds"), "seconds": round(time.time() - t0), "read": dict(READ)}
        done = out["data_sets"] | {geo: d}
        out["data_sets"] = {g: done[g] for g in order if g in done}
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(out, indent=1) + "\n")
        os.replace(tmp, path)
        say(geo, json.dumps({k: v for k, v in d.items() if k != "read"}))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=STAGES)
    ap.add_argument("--series", help="comma-separated data sets; all of the stage by default")
    ap.add_argument("--out", type=Path, default=HERE / "results")
    ap.add_argument("--sets", type=int, default=PIPELINE_SETS, help="pipeline: the first so many random sets")
    ap.add_argument("--procs", type=int, default=1, help="pipeline: workers")
    a = ap.parse_args()
    check, order = STAGES[a.stage]
    series = a.series.split(",") if a.series else order
    if set(series) - set(order):
        ap.error(f"{a.stage} is made on {', '.join(order)}")
    run(a.stage, check, series, order, a)


if __name__ == "__main__":
    main()
