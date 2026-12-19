#!/usr/bin/env python3
"""
sprint12_common.py: what the plans of 19 December 2026 share.

Every statistic is the one of experiments/specificity, imported and not copied. This module adds

  - the six data sets behind one interface. A stage label is read by `read_stage` and nowhere
    else; dry runs call `random_stage` in its place;
  - the lock: nothing runs before the plan carries a ratification time and is committed with the
    shared rules, and no label is read before the blind manifest is committed and every file in
    it matches its hash;
  - checkpoints per block of gene sets, kept on the internal disk, and the shared stopping time;
  - the permutation floor loop of floor_extend.py, resumable at any pair of sets;
  - the readings of PREREG_common_rules_2026_12.md: exceeds, above one half, void.

A plan is a folder experiments/<name>/ with PREREG_<name>.md and <name>.py, which has

    python3 experiments/<name>/<name>.py blind      # reads no label; writes blind_manifest.json
    python3 experiments/<name>/<name>.py analyse    # after the manifest is committed
    python3 experiments/<name>/<name>.py --dry-run  # first 1,500 cells, few sets, random labels
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one BLAS thread per worker: the pool is the parallelism

import argparse
import csv
import gzip
import hashlib
import json
import platform
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timedelta, timezone
from multiprocessing import TimeoutError as NothingYet
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp

SPEC = Path(__file__).resolve().parent / "specificity"
sys.path.insert(0, str(SPEC))
from analyse import SCORE_FILE, chunks, cs_block, perm_floor_block  # noqa: E402
from breadth_analyse import read_labels  # noqa: E402
from breadth_blind import SID, load_counts, paths  # noqa: E402
from common import (DEPOSIT, JOINT, REPO, SERIES, WORK, load_cells, load_genes, load_matrix, num,  # noqa: E402
                    rng_for, sha256)
from floor_extend import wilson  # noqa: E402

from own_baseline.paths import scratch_root  # noqa: E402

GEOS = (*SERIES, *SID)
NOVEMBER = SPEC / "results"                                     # read-only
VERSIONS = {"numpy": "2.4.3", "scipy": "1.18.0"}                # what November ran on, and requirements.txt pins
PRIMITIVE_KEYS = {"detected_genes": "gene_count", "pcc_x_degree": "pcc_string_v12",
                  "shannon_entropy": "shannon_H", "log10_library_size": "log10_lib"}
RULES = "PREREG_common_rules_2026_12.md"
STOP = datetime(2026, 12, 21, 12, 0, tzinfo=timezone(timedelta(hours=5)))       # the stopping time of the shared rules
DRY_CELLS = 1500
POLL = 10                                                       # seconds between looks at the clock and the workers while a block runs


# ---------------------------------------------------------------------------------------
# The six data sets
# ---------------------------------------------------------------------------------------
def sid_of(geo):
    return SERIES.index(geo) if geo in SERIES else SID[geo]


def sources(geo):
    """The files of a data set, by what they hold. On the deposit's series `cells` and `labels` are one table."""
    kind = "breadth" if geo in SID else "specificity"
    out = {"november": NOVEMBER / f"{kind}_{geo}.json", "control_values": NOVEMBER / f"{kind}_{geo}_control_values.npz"}
    if geo in SID:
        p = paths(geo)
        out |= {"counts": p["prep"] / "X_cells_genes.npz", "cells": p["prep"] / "primitives.npz", "labels": p["labels"],
                "signatures": p["blind"] / "signatures.npz", "thinned": p["blind"] / "thinned.npz", "scores": p["blind"] / "scores.npz"}
    else:
        table = DEPOSIT / "datasets" / geo / "cells.csv.gz"
        out |= {"counts": WORK / f"{geo}_counts_csr.npz", "cells": table, "labels": table,
                "signatures": WORK / f"{geo}_signatures.npz", "thinned": WORK / f"{geo}_thinned.npz",
                "scores": DEPOSIT / "scores" / f"{SCORE_FILE[geo]}.csv.gz",
                "pcc_depth2": WORK / f"{geo}_pcc_depth2.npz", "scores_depth3": WORK / f"{geo}_scores_depth3.npz"}
    return out


def wait_for_mount(minutes=30):
    """The data sit on an external volume. Wait for it to come back, then give up; a rerun resumes."""
    root = scratch_root().resolve()
    volume = Path(*root.parts[:3]) if root.parts[1] == "Volumes" else Path("/")
    for _ in range(2 * minutes):
        if os.path.ismount(volume) and DEPOSIT.is_dir():
            return
        print(f"{volume} is not mounted; trying again in 30 s", flush=True)
        time.sleep(30)
    raise SystemExit(f"{volume} did not come back in {minutes} minutes. Run the same command again to resume.")


def columns(path, names):
    """The named columns of a csv.gz as floats. The other columns, the stage among them, are not kept."""
    with gzip.open(path, "rt", newline="") as fh:
        r = csv.reader(fh)
        head = next(r)
        at = [head.index(k) for k in names if k in head]
        rows = [[row[i] for i in at] for row in r]
    return {head[i]: num([row[k] for row in rows]) for k, i in enumerate(at)}


def counts(geo, n=None):
    """Counts of the first n cells (all by default) as CSR float32, and the gene names."""
    x, genes = load_counts(geo) if geo in SID else (load_matrix(geo).tocsr(), load_genes(geo))
    return (x if n is None else x[:n]), genes


def primitives(geo, n=None):
    """The four primitives of November at raw depth."""
    f = sources(geo)["cells"]
    if geo in SID:
        z = np.load(f)
        return {q: z[k][:n] for q, k in PRIMITIVE_KEYS.items()}
    return {q: v[:n] for q, v in columns(f, JOINT).items()}


def raw_scores(geo):
    """The scores of November at raw depth, under the names the plans use. MCE is absent on GSE113074."""
    names = {"CytoTRACE": "cytotrace_v1", "GCS": "cytotrace_gene_count_signature", "SR": "scent_sr", "CCAT": "scent_ccat", "MCE": "mce"}
    f = sources(geo)["scores"]
    z = np.load(f) if geo in SID else columns(f, names.values())
    return {k: np.asarray(z[c], dtype=np.float64) for k, c in names.items() if c in z}


def read_stage(geo):
    """Stage, sample and batch of every cell, as analyse.py and breadth_analyse.py read them. The only reader of a label."""
    if geo in SID:
        lab = read_labels(paths(geo)["labels"])
        return lab["ordinal"].astype(float), lab["sample"], lab["batch"] if len(np.unique(lab["batch"])) > 1 else None
    cells = load_cells(geo)
    sample = batch = None
    if geo == "GSE106474":
        sample = np.array([b.rsplit("_", 1)[0] for b in cells["barcode"]])
        batch = np.array([s.split("_")[2][:3] for s in sample])
    elif geo == "GSE112294":
        sample = np.array(cells["sample"])
    return num(cells["ordinal"]), sample, batch


def random_stage(geo, n):
    """Labels for a dry run: 40 units in 4 batches, each unit at one of 12 stages, all drawn at random."""
    rng = rng_for(1200, sid_of(geo))
    unit = rng.integers(0, 40, n)
    return rng.integers(1, 13, 40)[unit].astype(float), unit, unit % 4


def score_sets(xn, sets, dtype=np.float32, rows=8192):
    """Mean log-normalised expression of given gene sets (m x g indices): controls.gene_set_scores without its draw."""
    m, g = sets.shape
    w = sp.csr_matrix((np.full(m * g, 1.0 / g), (sets.ravel(), np.repeat(np.arange(m), g))), shape=(xn.shape[1], m))
    return np.concatenate([(xn[a:a + rows] @ w).toarray().astype(dtype) for a in range(0, xn.shape[0], rows)])


# ---------------------------------------------------------------------------------------
# The lock
# ---------------------------------------------------------------------------------------
def ratification(plan_text):
    """The time entered after "Ratified by the author:", as YYYY-MM-DD HH:MM and any remark, or None."""
    m = re.search(r"^Ratified by the author: *(20\d\d-\d\d-\d\d[ T,]+\d\d:\d\d.*)$", plan_text, re.M)
    return m.group(1).strip() if m and "PENDING" not in m.group(1) else None


def git(*args):
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, check=True).stdout


def key_of(path):
    return os.path.relpath(path, REPO)


def recorded_hashes():
    """SHA256 of every file that the November manifests and the deposit list."""
    out = {}
    for name in ("blind_manifest.json", "blind_manifest_depth_2.json", "blind_manifest_depth_3.json"):
        out |= {key_of(WORK / k): v["sha256"] for k, v in json.loads((SPEC / name).read_text()).items()}
    for k, v in json.loads((SPEC / "blind_manifest_breadth.json").read_text()).items():
        geo, name = k.split("/")
        p = paths(geo)
        out[key_of({"labels.tsv": p["labels"], "primitives.npz": p["prep"] / name}.get(name, p["blind"] / name))] = v["sha256"]
    for line in (DEPOSIT / "SHA256SUMS").read_text().splitlines():
        sha, name = line.split(maxsplit=1)
        out[key_of(DEPOSIT / name)] = sha
    return out


class Run:
    """Where a plan reads and writes, its lock and its record."""

    def __init__(self, plan_dir, args):
        self.dir, self.name, self.dry, self.procs = Path(plan_dir), Path(plan_dir).name, args.dry_run, args.procs
        self.only = args.series.split(",") if args.series else None
        self.n = DRY_CELLS if self.dry else None
        self.work = scratch_root() / "sprint12" / self.name / ("dryrun" if self.dry else "")
        self.out = self.dir / "results" / ("dryrun" if self.dry else "")
        self.manifest = (self.out if self.dry else self.dir) / "blind_manifest.json"
        self.t0, self.locked, self.own = time.time(), {}, {}
        self.reuse = Path(args.reuse).resolve() if getattr(args, "reuse", None) else None
        self.extra = []                       # code of another folder that this plan runs through; locked with it

    def series(self, order):
        return [g for g in order if self.only is None or g in self.only]

    def lock(self, with_manifest):
        """Refuse to go on unless the plan is ratified, plan and code are committed, and every blind file is the hashed one."""
        shared = Path(__file__).resolve()
        own = [self.dir / f"PREREG_{self.name}.md", shared.parent / RULES, self.dir / f"{self.name}.py", shared, *self.extra]
        own += [self.manifest] if with_manifest else []
        for p in own:
            if not p.is_file():
                raise SystemExit(f"{key_of(p)} does not exist")
        self.code = hashlib.sha256(b"".join(p.read_bytes() for p in own)).hexdigest()[:12]
        self.own = {key_of(p): sha256(p) for p in own}
        if self.dry:
            return
        when = ratification(own[0].read_text())
        if when is None:
            raise SystemExit(f"{own[0].name} carries no ratification time: nothing runs")
        if (np.__version__, scipy.__version__) != tuple(VERSIONS.values()):
            raise SystemExit(f"numpy {np.__version__} and scipy {scipy.__version__}, the plans run on {VERSIONS}")
        rel = [key_of(p) for p in own]
        if set(git("ls-files", "--", *rel).split()) != set(rel):
            raise SystemExit("commit these first: " + ", ".join(rel))
        dirty = git("status", "--porcelain", "--", *rel, "experiments/specificity/*.py", "experiments/specificity/blind_manifest*.json",
                    "own_baseline", "scores")
        if dirty:
            raise SystemExit("uncommitted changes in the plan or its code:\n" + dirty)
        if with_manifest:
            wait_for_mount()
            m = json.loads(self.manifest.read_text())
            for name, sha in {**{v["path"]: v["sha256"] for v in m["files"].values()}, **m["reads"]}.items():
                if sha256(REPO / name) != sha:
                    raise SystemExit(f"{name} is not the file hashed in {self.manifest.name}")
        self.locked = {"ratified": when, "locked_at_commit": git("log", "-1", "--format=%H", "--", *rel).strip(),
                       "head": git("rev-parse", "HEAD").strip()}
        if with_manifest:           # a correction between the stages is allowed and is never silent: the result names the files
            changed = [k for k, sha in m.get("plan_and_code", {}).items() if self.own.get(k) != sha]
            self.locked["blind_stage"] = m.get("locked", {}) | {"plan_or_code_changed_since": changed}
            if changed:
                print("WARNING: changed and committed after the blind stage: " + ", ".join(changed), flush=True)
        print(json.dumps(self.locked), flush=True)

    # ---- blind stage
    def kept(self, geo, part):
        """The blind file an earlier, stopped call of the same code wrote, or None."""
        path = self.work / f"{geo}_{part}.npz"
        if not path.is_file():
            return None
        if str(np.load(path)["code"]) != self.code:
            raise SystemExit(f"{path} was written by other code; move it away first")
        return path

    def write_blind(self, geo, part, arrays):
        path = self.work / f"{geo}_{part}.npz"
        save(path, code=self.code, **arrays)
        print(f"{path.name} written, {time.time() - self.t0:.0f} s since the start", flush=True)
        return path

    def write_manifest(self, outputs, reads, inputs, checks):
        """
        Hash the blind files (`files`) and whatever else the analysis reads (`reads`); the lock checks both again.
        What this stage itself read is under `blind_inputs`. A file that November recorded must still be that
        file; the files it did not record are listed, so that their plan can prove them another way. Labels are
        hashed as bytes; a dry run hashes its own outputs only.
        """
        if self.manifest.is_file() and not self.dry:
            raise SystemExit(f"{self.manifest} exists and is not overwritten")
        known = recorded_hashes()

        def hashes(paths):
            out = {key_of(p): sha256(p) for p in sorted(set(paths))}
            wrong = [k for k, v in out.items() if known.get(k, v) != v]
            if wrong:
                raise SystemExit("not the files of November: " + ", ".join(wrong))
            return out

        files = {p.name: {"path": key_of(p), "sha256": sha256(p), "shapes": {k: list(v.shape) for k, v in np.load(p).items()}} for p in outputs}
        out = {"plan": self.name, "code": self.code, "locked": self.locked, "plan_and_code": self.own, "files": files,
               "reads": {} if self.dry else hashes(reads), "blind_inputs": {} if self.dry else hashes(inputs)}
        out["not_recorded_in_november"] = [k for k in out["reads"] | out["blind_inputs"] if k not in known]
        out |= {"checks": checks, "seconds": round(time.time() - self.t0, 1)}
        self.out.mkdir(parents=True, exist_ok=True)
        self.manifest.write_text(json.dumps(out, indent=1) + "\n")
        print(f"{len(files)} blind files and {len(out['reads'])} others hashed in {self.manifest}", flush=True)
        print("no hash of November to compare with: " + (", ".join(out["not_recorded_in_november"]) or "none"), flush=True)

    # ---- analysis
    def stage(self, geo):
        return random_stage(geo, self.n) if self.dry else read_stage(geo)

    def november(self, geo):
        """The November result file of a data set. It holds real stages, so a dry run gets an empty one."""
        return {} if self.dry else json.loads(sources(geo)["november"].read_text())

    def checkpoint(self, tag, shape):
        """Named after the code and the manifest, so a block computed under another lock is never picked up."""
        out = Checkpoint(self.out / "checkpoints" / self.code / f"{tag.replace('|', '_')}.npz", shape, None if self.dry else STOP)
        if self.reuse and np.isnan(out.v).all():
            self.fill_from_earlier(tag, out)
        return out

    def fill_from_earlier(self, tag, out):
        """
        With --reuse: the values of the random sets from an earlier result of this plan, <folder>/<plan>_values.npz. They do not
        depend on any score, so a correction of a score leaves them as they are. A tag the file does not hold is computed.
        """
        z = np.load(self.reuse / f"{self.name}_values.npz")
        if tag.endswith("|units"):
            keys = [f"{tag}|{f}" for f in ("tau", "p", "S", "sign", "conditional_skill")]
        else:
            keys = [tag if tag.endswith("|floor") else f"{tag}|skill"]
        if not all(k in z for k in keys):
            return
        v = np.stack([z[k] for k in keys]) if len(keys) > 1 else z[keys[0]]
        if v.shape != out.v.shape:
            raise SystemExit(f"{self.reuse}: {tag} has shape {v.shape}, expected {out.v.shape}")
        out.v[...] = v
        self.reused = getattr(self, "reused", []) + [tag]

    def refuse_overwrite(self):
        if not self.dry and (self.out / f"{self.name}.json").exists():
            raise SystemExit(f"{self.out / self.name}.json exists and is not overwritten")

    def write_result(self, res, arrays):
        """results/<name>.json, and beside it <name>_values.npz with one value per gene set."""
        self.refuse_overwrite()
        save(self.out / f"{self.name}_values.npz", **arrays)
        head = {"plan": self.name, "dry_run": self.dry, **self.locked, "written": datetime.now().astimezone().isoformat(timespec="seconds"),
                "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
                "values_of_random_sets_reused": getattr(self, "reused", []), "procs": self.procs, "seconds_this_call": round(time.time() - self.t0, 1), "seconds_in_blocks": round(Checkpoint.total, 1)}
        verdicts = [p["verdict"] for p in res["predictions"]]
        head["tally"] = {v: verdicts.count(v) for v in ("held", "failed", "void")}
        (self.out / f"{self.name}.json").write_text(json.dumps(head | res, indent=1) + "\n")
        for p in res["predictions"]:
            print(json.dumps(p), flush=True)
        print(json.dumps(head["tally"]), flush=True)


# ---------------------------------------------------------------------------------------
# Checkpoints and the two loops
# ---------------------------------------------------------------------------------------
def save(path, **arrays):
    """np.savez that leaves either the old file or the whole new one."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez(tmp, **arrays)
    os.replace(tmp, path)


class OutOfTime(Exception):
    """The stopping time came before the blocks were done. What is finished is on disk and counts; the rest is void."""


class Checkpoint:
    """An array over gene sets (its last axis), NaN where nothing is computed yet, with the seconds spent on it."""
    total = 0.0                               # seconds over every checkpoint of this process, earlier calls included

    def __init__(self, path, shape, deadline=None):
        self.path, self.deadline, self.t = Path(path), deadline, time.time()
        z = np.load(self.path) if self.path.is_file() else {"v": np.full(shape, np.nan), "seconds": 0.0}
        self.v, self.seconds = z["v"], float(z["seconds"])
        if self.v.shape != tuple(np.atleast_1d(shape)):
            raise SystemExit(f"{self.path} holds shape {self.v.shape}, expected {shape}")
        Checkpoint.total += self.seconds

    def todo(self, size, first=0, last=None):
        """The blocks of `size` sets that start in [first, last) and are not finished."""
        return [sl for sl in chunks(self.v.shape[-1], size) if first <= sl.start < (last or self.v.shape[-1]) and np.isnan(self.v[..., sl]).any()]

    def save(self):
        now = time.time()
        self.seconds, Checkpoint.total, self.t = self.seconds + now - self.t, Checkpoint.total + now - self.t, now
        save(self.path, v=self.v, seconds=self.seconds)


def fill(pool, func, ckpt, todo, jobs, tag, every=30):
    """
    Run func on one job per block of todo and keep what returns, on disk every 30 s. OutOfTime at the checkpoint's deadline.
    A pool replaces a worker that the system killed and never returns its block, so the workers are looked at while nothing comes.
    """
    late = lambda: ckpt.deadline is not None and datetime.now(timezone.utc) >= ckpt.deadline  # noqa: E731
    if not todo:
        return ckpt.v
    if late():
        raise OutOfTime(tag)
    t0 = shown = ckpt.t = time.time()
    now_at_work = lambda: {w.pid for w in pool._pool}  # noqa: E731
    workers = vars(pool).setdefault("first_workers", now_at_work())
    results, done = pool.imap(func, jobs, chunksize=1), 0
    try:
        while done < len(todo):
            if late():
                raise OutOfTime(tag)
            try:
                out = results.next(timeout=POLL)
            except NothingYet:
                if now_at_work() != workers:
                    ckpt.save()
                    leave(pool, f"{tag}: a worker was killed, perhaps for want of memory. The finished blocks are saved; run the same line again, with fewer --procs")
                continue
            ckpt.v[..., todo[done]] = out[0] if isinstance(out, tuple) else out
            done, now = done + 1, time.time()
            if now - ckpt.t > every:
                ckpt.save()
            if now - shown > 60 or done == len(todo):
                shown = now
                print(f"  {tag}: block {done}/{len(todo)}, {now - t0:.0f} s, {(now - t0) / done * (len(todo) - done) / 60:.1f} min left here", flush=True)
    finally:
        ckpt.save()
    return ckpt.v


def leave(pool, why):
    """End the process at once. Closing a pool can wait for ever on a lock that its killed worker held."""
    print(why, flush=True)
    for w in list(pool._pool):
        w.kill()
    os._exit(1)


def perm_floors(pool, ckpt, sets, p, o, labels, key, n_draws, tag, first=0, last=None):
    """
    Permutation floors of sets first to last - 1. Pairs of sets, the stream of a pair keyed by the number
    of its first set, as floor_extend.py runs them: which pairs run in which call changes no floor.
    """
    todo = ckpt.todo(2, first, last)
    return fill(pool, perm_floor_block, ckpt, todo, ((sets[:, sl], p, o, labels, (*key, sl.start), n_draws) for sl in todo), tag)


def skills(pool, ckpt, sets, covs, o, tag):
    """Conditional skill of every set on the covariates."""
    todo = ckpt.todo(25)
    return fill(pool, cs_block, ckpt, todo, ((sets[:, sl], covs, o, False) for sl in todo), tag)


def november_floors(run, geo):
    """The permutation floors of November: share and floor quantiles of the first sets, and the count above the floor over all it did."""
    d = run.november(geo)["controls_permutation_floor"]
    ext = json.loads((NOVEMBER / "floor_extended.json").read_text()).get(geo, {})
    return {q: {"sets": d["controls"], "share": v["fraction_above"], "quantiles": v["floor_quantiles"],
                "above": ext[q]["above"] if q in ext else round(v["fraction_above"] * d["controls"]),
                "of": ext[q]["sets"] if q in ext else d["controls"]} for q, v in d["by_primitive"].items()}


# ---------------------------------------------------------------------------------------
# The readings of the shared rules
# ---------------------------------------------------------------------------------------
def share(above, sets):
    """Sets above a floor, as a count with its Wilson interval and the word the paper may use."""
    lo, hi = wilson(above, sets)
    return {"sets": int(sets), "above": int(above), "share": above / sets, "wilson95": [float(lo), float(hi)],
            "reading": "above one half" if lo > 0.5 else "below one half" if hi < 0.5 else "undecided"}


def direction(spearman, authors=-1):
    """
    A score's direction beside its authors'. Those of CytoTRACE, SR, CCAT and MCE call a higher value more potent
    (w6_direction/direction_check.py), so theirs falls with stage, -1. An exceedance is support for the score only
    in that direction, at an absolute Spearman correlation of 0.1 or more.
    """
    say = {1: "rises with stage", -1: "falls with stage"}
    return {"authors": say[authors], "observed": say[1 if spearman >= 0 else -1], "an_exceedance_is_support": bool(spearman * authors >= 0.1)}


def against(value, controls):
    """A score among the random sets on the same covariates and cells: does it exceed them, and how many reach it."""
    p975, reach = float(np.quantile(controls, 0.975)), int(np.sum(controls >= value))
    lo, hi = wilson(reach, len(controls))
    return {"conditional_skill": float(value), "controls_p975": p975, "exceeds": bool(value > p975), "controls": len(controls),
            "controls_median": float(np.median(controls)), "at_or_above_the_score": reach, "wilson95": [float(lo), float(hi)],
            "depends_on_the_sets_drawn": bool(lo <= 0.025 <= hi), "label": "at the boundary" if lo <= 0.025 <= hi else None}


def score_rows(pid, statement, predicted, observed, void=None):
    """One verdict per data set. Void where a reason is given or nothing was observed before the stopping time."""
    out = []
    for g, want in predicted.items():
        why = (void or {}).get(g) or (None if g in observed else "not finished by the stopping time")
        out.append({"id": pid, "data_set": g, "statement": statement, "predicted": want, "observed": observed.get(g),
                    "verdict": "void" if why else "held" if observed[g] == want else "failed"} | ({"reason": why} if why else {}))
    return out


def main(doc, plan_dir, blind, analyse, extra=()):
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", choices=["blind", "analyse"])
    ap.add_argument("--dry-run", action="store_true", help=f"both stages on the first {DRY_CELLS} cells, random labels, no lock")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--series", help="dry run only: comma-separated data sets")
    ap.add_argument("--reuse", help="a folder with an earlier result of this plan: take what does not depend on a score from it")
    a = ap.parse_args()
    if (a.mode is None) != a.dry_run or (a.series and not a.dry_run):
        ap.error("give one of: blind, analyse, --dry-run [--series ...]")
    run = Run(plan_dir, a)
    run.extra = list(extra)
    if a.dry_run:
        for old in (run.work, run.out):             # both end in /dryrun
            shutil.rmtree(old, ignore_errors=True)
    if a.mode != "analyse":
        run.lock(with_manifest=False)
        blind(run)
    if a.mode != "blind":
        run.lock(with_manifest=True)
        run.refuse_overwrite()
        analyse(run)
