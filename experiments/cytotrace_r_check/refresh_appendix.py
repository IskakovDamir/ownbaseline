#!/usr/bin/env python3
"""Every CytoTRACE v1 number typed by hand in the appendices, with the port and with the R steps. See PLAN.md, part C.

  python3 refresh_appendix.py compute <folder> [--procs 1]        the runs, kept in <folder>; a finished one is skipped
  python3 refresh_appendix.py write <folder> --paper <repository>  compare with the manuscript of 19 December, write the two result files
  python3 refresh_appendix.py install <folder>                     CytoTRACE's rows into conditional_null.json and the run record of July
  python3 refresh_appendix.py check <folder> --paper <repository>  the corrected numbers, looked up in the manuscript as it is now

No statistic is written here. Each run calls the script that made the printed number, on two mirrors of its inputs in
<folder>. One holds the port's scores, from the first version of the data deposit, the other the scores of rescore.py;
every other file is a link. The port's run has to return the printed number before the other one is read.

`write` makes results/appendix_typed.json, conditional_null_cytotrace.json and sorted_blood.json. The manuscript is only read. The
pictures, direction_check.py and stage_gap.py read what `install` writes and are run by hand after it.
"""
import argparse, csv, importlib.util, json, os, re, subprocess, sys, time
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EXP = REPO / "experiments"
sys.path[:0] = [str(REPO), str(EXP / "conditional_null"), str(EXP / "null_calibration"), str(HERE)]
import conditional_null as cn  # noqa: E402
import run_missing_cells as design  # noqa: E402
from own_baseline.paths import data_root, scratch_root  # noqa: E402

assert Path(cn.__file__).parent == EXP / "conditional_null"
DEPOSIT = REPO / "data/deposit/ownbaseline-data-v1"
ARMS = ("port", "r_steps")
NPZ = {"GSE106474": "track2/results/cytotrace_scores.npz", "GSE113074": "fix3/results/cytotrace_scores.npz",
       "GSE112294": "wagner2018/root/track2/results/cytotrace_scores.npz"}
TABLE = {"GSE106474": "GSE106474_scores.csv.gz", "GSE113074": "GSE113074_audit_scores.csv.gz", "GSE112294": "GSE112294_scores.csv.gz"}
BEFORE, AFTER = "1620ab2", "9017e60"            # the last commit with the port's results, and the November analyses on the R steps
PAPER = "3a7aad4"                               # the manuscript with the port's numbers
OLD = "port_until_2026_12_20"                   # new_inputs.py keeps the port's files under this name
RECORD = "data/run_record/track2/gate2_conditional_skill.json"
CONTROL = "SR"                                  # a row that must not move


def module(path, name):
    """A script of another folder under a name of its own; three folders hold a report.py."""
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def direction():
    return module(EXP / "w6_direction/direction_check.py", "direction_check")


# ---------------------------------------------------------------- inputs
def mirror(src, dst, changed):
    """dst looks like src. `changed` maps relative paths to functions that write the file; the rest are links."""
    dst.mkdir(parents=True, exist_ok=True)
    below = {}
    for rel, write in changed.items():
        head, _, tail = rel.partition("/")
        below.setdefault(head, {})[tail] = write
    for p in src.iterdir():
        if p.name not in below:
            if not (dst / p.name).exists():
                (dst / p.name).symlink_to(p.resolve())
        elif "" in below[p.name]:
            below[p.name][""](p, dst / p.name)
        else:
            mirror(p, dst / p.name, below[p.name])


def scores_of(arm, geo):
    """CytoTRACE and its signature on all cells, for an arm. The second place they are kept in has to hold the same."""
    if arm == "r_steps":
        from scipy.stats import rankdata
        z, r = np.load(data_root() / NPZ[geo]), np.load(scratch_root() / "cytotrace_r_check" / f"{geo}_all.npz")
        assert all(np.array_equal(rankdata(z[k]), rankdata(r[q])) for k, q in (("ct_v1", "cytotrace"), ("gcs", "gcs"))), geo
        return z["ct_v1"], z["gcs"]
    import pandas as pd
    t = pd.read_csv(DEPOSIT / "scores" / TABLE[geo], float_precision="round_trip", usecols=["cytotrace_v1", "cytotrace_gene_count_signature"])
    ct, gcs = t["cytotrace_v1"].to_numpy(), t["cytotrace_gene_count_signature"].to_numpy()
    kept = (data_root() / NPZ[geo]).with_name(f"cytotrace_scores.{OLD}.npz")
    if kept.exists():
        z = np.load(kept)
        assert np.array_equal(z["ct_v1"], ct) and np.array_equal(z["gcs"], gcs), geo
    return ct, gcs


def inputs(work, arm):
    """(data root, deposit) of an arm."""
    top = work / arm / "inputs"
    runs, deposit = top / "runs", top / "deposit"
    if (top / "done").exists():
        return runs, deposit

    def npz(geo):
        def write(old, new):
            ct, gcs = scores_of(arm, geo)
            n = np.load(old)["gene_counts"]
            assert len(n) == len(ct)
            np.savez(new, gene_counts=n, ct_v1=ct, gcs=gcs)
        return write

    def table(old, new):
        import pandas as pd
        t = pd.read_csv(old, float_precision="round_trip")
        t["cytotrace_v1"], t["cytotrace_gene_count_signature"] = scores_of(arm, "GSE106474")
        t.to_csv(new, index=False)

    mirror(data_root(), runs, {f: npz(g) for g, f in NPZ.items()})
    mirror(DEPOSIT, deposit, {"scores/GSE106474_scores.csv.gz": table})
    (top / "done").write_text("")
    return runs, deposit


# ---------------------------------------------------------------- runs
def workers(procs):
    """A pool that gives every task a fresh process, so that nothing a task leaves in memory stays."""
    return get_context("spawn").Pool(procs, maxtasksperchild=1)


class RowsOf:
    """The pool of conditional_null.real, handed only the tasks of the named scores."""

    def __init__(self, *names):
        self.names = set(names)

    def __call__(self, procs):
        self.pool = workers(procs)
        return self

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.pool.terminate()

    def keep(self, tasks):
        return [t for t in tasks if self.names & set(t[0].split())]

    def imap(self, f, tasks, chunksize=1):
        return self.pool.imap(f, self.keep(tasks), chunksize)

    def map(self, f, tasks, chunksize=1):
        return self.pool.map(f, self.keep(tasks), chunksize)


def run_conditional_null(work, arm, procs):
    """conditional_null.py real, CytoTRACE's rows only; on the R steps also those of one score that must not move."""
    runs, deposit = inputs(work, arm)
    cn.Pool = RowsOf("CytoTRACE", *([CONTROL] if arm == "r_steps" else []))
    cn.real(deposit, runs / "fix3/results", runs / "wagner2018/root", work / arm / "conditional_null", procs, cn.N_DRAWS, cn.N_BOOT)


class Units:
    """
    The pool of the July decider. One bootstrap unit at a time, each in a process of its own and kept on disk: weightedtau of
    scipy 1.18 loses about 2 MB a call at 39,505 cells. A unit without CytoTRACE is taken from the port's run, which is the record.
    """

    def __init__(self, work, arm):
        self.folder, self.known = work / arm / "units", {}
        self.folder.mkdir(exist_ok=True)
        if arm == "r_steps":
            rec = json.loads((work / "port/gate2_conditional_skill.json").read_text())
            rows = {v["unit"]: {k: x for k, x in v.items() if k != "unit"} for v in rec["conditional_skill"].values()}
            self.known = {k: v for k, v in (rows | rec["depth_robustness_cond_given_primitive_AND_loglib"]).items() if not k.startswith("CytoTRACE")}

    def __enter__(self):
        return self

    def __exit__(self, *_):
        pass

    def file(self, label):
        return self.folder / (re.sub(r"\W+", "_", label) + ".json")

    def map(self, f, tasks):
        for t in tasks:
            if t[0] not in self.known and not self.file(t[0]).exists():
                with workers(1) as pool:
                    self.file(t[0]).write_text(json.dumps(pool.apply(f, (t,))[1]))
        return [(t[0], self.known.get(t[0]) or json.loads(self.file(t[0]).read_text())) for t in tasks]


def run_decider(work, arm, procs):
    """own_baseline/conditional_skill.py, the decider of July, as it stands: every row, both kernels, with its intervals."""
    from own_baseline import conditional_skill as cs
    root, out = inputs(work, arm)[0], work / arm / "gate2_conditional_skill.json"
    cs.PREP, cs.RES, cs.OUT, cs.Pool = root / "track2/data/prepared", root / "track2/results", out, lambda _: Units(work, arm)
    cs.main()
    rec, row = json.loads(out.read_text()), "CytoTRACE_v1 | gene_count"
    if arm == "r_steps":        # the script describes the port
        rec["score_provenance"]["CytoTRACE_v1"] = "the steps of the authors' R function, version 0.3.3 (scores/cytotrace_full.py; experiments/cytotrace_r_check)"
        out.write_text(json.dumps(rec, indent=2))
    p = np.load(cs.PREP / "primitives.npz")
    with open(cs.PREP / "cells.tsv") as fh:
        loglib = np.log10(np.array([float(r["lib_size"]) for r in csv.DictReader(fh, delimiter="\t")]))
    stage, four = p["rank_kimmel"].astype(float), [p["gene_count"], p["pcc_string_v12"], p["shannon_H"], loglib]
    scores = {"CytoTRACE": np.load(cs.RES / "cytotrace_scores.npz")["ct_v1"], "ORIGINS": np.load(cs.RES / "origins_scores.npz")["origins"]}
    return {"single": rec["conditional_skill"][row], "with_library_size": rec["depth_robustness_cond_given_primitive_AND_loglib"][f"{row} + log10(lib)"],
            "locked_order": rec["conditional_skill_shield_sensitivity_pointest"][row]["kang_wdm_taub"],
            "weighted_joint": {n: cs.scipy_wtau(cs.rank_resid_multi(cs.align(v, stage), four), stage) for n, v in scores.items()}}


def rho_with_gene_count(work, arm, geo):
    from scipy.stats import spearmanr
    z = np.load(inputs(work, arm)[0] / NPZ[geo])
    return float(spearmanr(z["ct_v1"], z["gene_counts"]).statistic)


def design_points(n, rho, levels, ks, procs):
    """Floors of run_missing_cells.py --design: the largest 97.5th percentile over the coupling strengths, per k."""
    tasks = [(f"n={n},rho={rho},levels={levels},k={k}", n, rho, levels, k, c, 200, design.design_id("B", n, rho, levels, c, k))
             for k in ks for c in (design.NULLB_STRENGTH if k == 1 else (design.COV_STRENGTH,))]
    with workers(procs) as pool:
        rows = [r for rs in pool.imap_unordered(design.run_design, tasks) for r in rs if r["kernel"] == "kendalltau"]
    return {"rho": rho, "floor": {str(k): max(r["p97.5"] for r in rows if r["k_covariates"] == k) for k in ks}, "rows": rows}


def run_design(work, arm, procs):
    """The floors of GSE112294: design points at its cells, its seven levels and the score's own correlation with gene count."""
    return design_points(36749, round(rho_with_gene_count(work, arm, "GSE112294"), 3), 7, (1, 4), procs)


def run_sorted_floor(work, arm, procs):
    """A floor the manuscript does not have: the sorted blood atlas at its ranked cells, four levels and the signature's correlation."""
    r = json.loads((work / arm / "sorted.json").read_text())["GSE117498h"]
    return design_points(r["n_ranked_cells"], round(r["spearman_with_gene_count"], 3), 4, (1,), procs)


def fig2(work, arm):
    """figures/fig2_values.json with CytoTRACE's row as the decider and the grid give it. The two checks below read it."""
    d, dc = direction(), json.loads((work / arm / "decider.json").read_text())
    v = json.loads(d.FIG2_VALUES.read_text())
    rho = rho_with_gene_count(work, arm, "GSE106474")
    row = next(r for r in v["rows"] if r["score"] == "CytoTRACE v1")
    row |= {"tau": dc["single"]["kang_wdm_taub"]["tau"], "ci95": dc["single"]["kang_wdm_taub"]["CI95"], "rho": rho,
            "null_p97_5": d.cell(d.null_rows(), row["n"], rho, True)["p97_5_max"]}
    path = work / arm / "fig2_values.json"
    path.write_text(json.dumps(v, indent=1))
    return path


def run_direction(work, arm, procs):
    """direction_check.py as it stands. The value it checks CytoTRACE against is the one of this arm."""
    d, root = direction(), inputs(work, arm)[0]
    d.HERE, d.data_root, d.FIG2_VALUES = work / arm / "direction", lambda: root, fig2(work, arm)
    d.HERE.mkdir(exist_ok=True)
    joint = json.loads((work / arm / "conditional_null/conditional_null.json").read_text())["gcm"]
    d.JOINT_FROZEN["CytoTRACE v1"] = next(r["cs_linear"] for r in joint if r["row"] == "GSE106474 CytoTRACE joint")
    d.main()


def run_stage_gap(work, arm, procs):
    g, root = module(EXP / "stage_gap/stage_gap.py", "stage_gap"), inputs(work, arm)[0]
    g.data_root, g.FIG2_VALUES = lambda: root, fig2(work, arm)
    g.main(["--out", str(work / arm / "stage_gap")])


def run_report(work, arm, procs):
    """The tables of Appendix J by report.py, on the stored file with this arm's CytoTRACE rows in place."""
    r, d = module(EXP / "conditional_null/report.py", "conditional_null_report"), direction()
    runs, deposit = inputs(work, arm)
    des, stored, out = json.loads((work / arm / "design.json").read_text()), r.design_floors(), work / arm / "report"
    assert {k: stored[des["rho"], int(k)] for k in des["floor"]} == des["floor"], "the stored design points are other ones"
    out.mkdir(exist_ok=True)
    (out / "conditional_null.json").write_text(json.dumps(merged(work, arm)))
    r.design_floors, r.RES = lambda: stored, out
    r.REGISTERED_FLOOR["CytoTRACE"] = d.cell(d.null_rows(), 39505, rho_with_gene_count(work, arm, "GSE106474"), True)["p97_5_max"]
    argv, sys.argv = sys.argv, ["report.py", "--deposit", str(deposit), "--xenopus", str(runs / "fix3/results"), "--wagner", str(runs / "wagner2018/root")]
    try:
        r.main()
    finally:
        sys.argv = argv


@lru_cache(maxsize=None)
def committed(commit, path):
    return subprocess.run(["git", "-C", str(REPO), "show", f"{commit}:{path}"], capture_output=True, text=True, check=True).stdout


def at_commit(commit, path):
    return json.loads(committed(commit, path))


def stored_null():
    """conditional_null.json as November wrote it."""
    return at_commit(BEFORE, "experiments/conditional_null/results/conditional_null.json")


def merged(work, arm):
    """conditional_null.json with the CytoTRACE rows of an arm in the places of the stored ones."""
    old = stored_null()
    new = json.loads((work / arm / "conditional_null/conditional_null.json").read_text())
    key = lambda r: (r["row"], r.get("m"))  # noqa: E731
    for part in ("floors", "gcm", "leave_one_stage_out", "sample_bootstrap"):
        mine = {key(r): r for r in new[part] if "CytoTRACE" in r["row"].split()}
        assert {k for k in map(key, old[part]) if "CytoTRACE" in k[0].split()} == set(mine), part
        old[part] = [mine.get(key(r), r) for r in old[part]]
    return old


def run_isotonic(work, arm, procs):
    """Values and explained variance of the two fits on the seven rows of September. Its script is not in the repository."""
    import pandas as pd
    from scipy.stats import rankdata
    from own_baseline.conditional_null import resid_isotonic
    from own_baseline.conditional_skill import align, kang_taub, rank_resid_multi
    cells, scores, sub = cn.load(inputs(work, arm)[1])
    z, out = cells["GSE106474"], {}
    zi = z.iloc[sub["cell_index"]].reset_index(drop=True)
    for rows, frame, ss in ((cn.ROWS_FULL, z, scores["GSE106474"]), (cn.ROWS_SUB, zi, sub)):
        for name, col, prim, _, _ in rows:
            if name in ("StemFinder", "MCE"):
                continue
            o, p = frame["ordinal"].to_numpy(float), frame[prim].to_numpy(float)
            s = align(ss[col].to_numpy(float), o)
            fits = {"linear": rank_resid_multi(s, [p]), "isotonic": resid_isotonic(s, p)}
            total = float(np.var(rankdata(s)))
            out[name] = {k: {"value": kang_taub(r, o), "r2": 1 - float(np.mean(r ** 2)) / total} for k, r in fits.items()}
    assert isinstance(sub, pd.DataFrame)
    return out


def sorted_task(job):
    os.environ["OWNBASELINE_KERNEL"] = "kendalltau"        # the kernel of the run record
    sys.path[:0] = [str(EXP / "w4/scripts"), str(REPO / "own_baseline"), str(REPO / "own_baseline/atlas_run")]
    import w4_gate2_run as w4
    from scipy.stats import spearmanr
    from own_baseline.conditional_skill import kang_taub, rank_resid_multi
    score, primitive, rank, top, bottom = job
    m, r = np.isfinite(rank), w4.own_baseline_stats(score, primitive, rank, top, [bottom])
    return r | {"verdict": w4.verdict_from_delta(r["marginal_delta"], *r["conditional_skill_CI95"]),
                "spearman_with_gene_count": float(spearmanr(score[m], primitive[m]).statistic),
                "conditional_skill_multi_covariate": kang_taub(rank_resid_multi(score[m], [primitive[m]]), rank[m])}


def run_sorted(work, arm, procs):
    """The signature on the sorted blood atlas, names merged (h) and not, by the functions of w4_gate2_run.py."""
    import pandas as pd
    import compare
    import common                                             # experiments/specificity
    common.DEPOSIT, common.WORK = DEPOSIT, work / "cache"     # its cache of the counts stays in our folder
    jobs, names = [], ("GSE117498h", "GSE117498")
    for geo in names:
        t = pd.read_csv(DEPOSIT / "scores" / f"{geo}_sorted_atlas_section2_scores.csv.gz", float_precision="round_trip")
        s, p = t["cytotrace_gene_count_signature"].to_numpy(float), t["gene_count_primitive"].to_numpy(float)
        if arm == "r_steps":
            x = common.load_matrix(geo)
            assert np.array_equal(np.asarray((x > 0).sum(1)).ravel(), p)
            genes = common.load_genes(geo)
            if any("ERCC-" in g for g in genes):
                x, genes = compare.without_spikes(x, genes)
            s = compare.r_steps(x, [])["gcs"]                 # no chunk: the steps up to the signature
        jobs.append((s, p, t["w4_rank"].to_numpy(float), 5, 2))
    with workers(procs) as pool:
        return dict(zip(names, pool.map(sorted_task, jobs, chunksize=1)))


RUNS = {"conditional_null": run_conditional_null, "design": run_design, "decider": run_decider, "direction": run_direction,
        "stage_gap": run_stage_gap, "report": run_report, "isotonic": run_isotonic, "sorted": run_sorted, "sorted_floor": run_sorted_floor}


def compute(work, procs, only=None):
    log = work / "seconds.json"
    for name, f in RUNS.items():
        for arm in ARMS:
            done = work / arm / f"{name}.json"
            if done.exists() or (only and name not in only):
                continue
            done.parent.mkdir(parents=True, exist_ok=True)
            t0 = time.time()
            r = f(work, arm, procs)
            done.write_text(json.dumps(r) + "\n")
            secs = json.loads(log.read_text()) if log.exists() else {}
            log.write_text(json.dumps(secs | {f"{name}, {arm}": round(time.time() - t0)}, indent=1) + "\n")
            print(f"== {name}, {arm}: {time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------- the manuscript
NUM = r"(\$?[-+]?\$?\d+(?:\.\d+)?\$?)"
FILES = ("p_appx", "p_appx_k", "p_appx_l", "p_appx_m", "p_appx_n", "p_appx_o")
CN, DIR, GAP, DEC = ("experiments/conditional_null/conditional_null.py", "experiments/w6_direction/direction_check.py",
                     "experiments/stage_gap/stage_gap.py", "own_baseline/conditional_skill.py")
BREADTH, SPEC = "experiments/specificity/breadth_analyse.py", "experiments/specificity/analyse.py"
A3 = ("percentile", "joint_percentile")
W4, IMPACT, DES = "experiments/w4/scripts/w4_gate2_run.py", "experiments/cytotrace_r_check/impact.py", "experiments/null_calibration/run_missing_cells.py"


def plain(p):
    return p.replace("$", "").lstrip("+")


def like(p, v):
    """A value written as the printed number p is: its decimals, its plus, its way of setting a minus."""
    t = f"{abs(v):.{len(plain(p).partition('.')[2])}f}"
    if v < 0 and float(t):
        return f"$-{t}$" if p.startswith("$-") and p.endswith("$") else f"$-${t}"
    return "+" + t if "+" in p or "-" in p else t


class Book:
    def __init__(self, paper):
        show = lambda f: subprocess.run(["git", "-C", str(paper), "show", f"{PAPER}:{f}.tex"], capture_output=True, text=True, check=True).stdout  # noqa: E731
        self.lines, self.rows, self.texts = {f: show(f).split("\n") for f in FILES}, [], []

    def find(self, file, pattern):
        hits = [(i, m) for i, line in enumerate(self.lines[file], 1) for m in re.finditer(pattern, line)]
        if len(hits) != 1:
            raise SystemExit(f"{file}: {len(hits)} places for {pattern[:90]}")
        return hits[0]

    def numbers(self, file, text, labels, old, new, source, note=""):
        """One entry for every @ of `text`, which stands for a printed number."""
        line, m = self.find(file, re.escape(text).replace("@", NUM))
        assert len(m.groups()) == len(old) == len(new) == len(labels), text
        self.texts.append((file, text, [like(p, v) for p, v in zip(m.groups(), new)]))
        for p, label, a, b in zip(m.groups(), labels, old, new):
            was, now = like(p, a), like(p, b)
            self.rows.append({"file": f"{file}.tex", "line": line, "label": label, "kind": "number", "old_printed": p, "old_recomputed": was,
                              "new": now, "unchanged_digits": plain(now) == plain(p), "reproduced": plain(was) == plain(p),
                              "old_value": a, "new_value": b, "source_script": source, "note": note})

    def sentence(self, file, text, label, f, source, note=""):
        """A statement over several values. f(arm) gives what it rests on and whether the sentence holds."""
        line, _ = self.find(file, re.escape(text))
        (was, held), (now, holds) = f("port"), f("r_steps")
        self.rows.append({"file": f"{file}.tex", "line": line, "label": label, "kind": "statement", "old_printed": text, "old_recomputed": was,
                          "new": now, "unchanged_digits": was == now, "reproduced": bool(held), "holds": bool(holds),
                          "source_script": source, "note": note})


def apart(a, b):
    """Numbers compared and the largest difference between two results of one structure; the seconds are left out."""
    if isinstance(a, dict):
        assert set(a) == set(b)
        got = [apart(a[k], b[k]) for k in a if k != "seconds"]
    elif isinstance(a, list):
        assert len(a) == len(b)
        got = [apart(x, y) for x, y in zip(a, b)]
    elif isinstance(a, (int, float)) and not isinstance(a, bool):
        return 1, abs(a - b)
    else:
        assert a == b, (a, b)
        return 0, 0.0
    return sum(n for n, _ in got), max((d for _, d in got), default=0.0)


def check(work, paper):
    """Every text with typed numbers, with the corrected ones in it, looked up in the manuscript as it is now."""
    book, missing = write(work, paper, files=False), 0
    for file, text, new in book.texts:
        want = text
        for v in new:
            want = want.replace("@", v, 1)
        n = (paper / f"{file}.tex").read_text().replace("$", "").count(want.replace("$", ""))
        if n != 1:
            missing += 1
            print(f"{file}: {n} times: {want}")
    print(f"{len(book.texts) - missing} of {len(book.texts)} texts with corrected numbers stand in the manuscript as written here")


def install(work):
    """CytoTRACE's rows into conditional_null.json and the decider's run into the record. Everything else has to be what it was."""
    target, was, now = EXP / "conditional_null/results/conditional_null.json", stored_null(), merged(work, "r_steps")
    others = lambda d: {k: [r for r in v if "CytoTRACE" not in r["row"].split()] if isinstance(v, list) else v for k, v in d.items()}  # noqa: E731
    assert others(was) == others(now) and [[r["row"] for r in was[k]] for k in ("floors", "gcm")] == [[r["row"] for r in now[k]] for k in ("floors", "gcm")]
    target.write_text(json.dumps(now, indent=1))
    print(target, "entries kept:", sum(len(v) for v in others(now).values() if isinstance(v, list)), "replaced:", sum(len(now[k]) - len(others(now)[k]) for k in now if isinstance(now[k], list)))
    was, port, now = at_commit(BEFORE, RECORD), json.loads((work / "port/gate2_conditional_skill.json").read_text()), json.loads((work / "r_steps/gate2_conditional_skill.json").read_text())
    assert was == port, "the port's run is not the stored record"
    other = lambda d: {k: {a: b for a, b in v.items() if not a.startswith("CytoTRACE")} if isinstance(v, dict) else v for k, v in d.items() if k != "K2_equivalence_check"}  # noqa: E731
    assert other(was) == other(now)
    (REPO / RECORD).write_text(json.dumps(now, indent=2))
    print(REPO / RECORD, "written; every row but CytoTRACE's is the stored one")


def write(work, paper, files=True):
    load = lambda arm, f: json.loads((work / arm / f).read_text())  # noqa: E731
    both = lambda f: ([*f("port")], [*f("r_steps")])  # noqa: E731
    full = {a: merged(work, a) for a in ARMS}
    gap = {a: {r["score"]: r for r in load(a, "stage_gap/stage_gap.json")["rows"]} for a in ARMS}
    dirs = {a: load(a, "direction/results/direction.json") for a in ARMS}
    dec, des, iso, srt, own = ({a: load(a, f"{n}.json") for a in ARMS} for n in ("decider", "design", "isotonic", "sorted", "sorted_floor"))
    marg = {a: load(a, "report/summary.json")["marginals"] for a in ARMS}
    imp = json.loads((HERE / "results/impact.json").read_text())["data_sets"]
    b, ct = Book(paper), "CytoTRACE"

    # ---- readers of the runs
    def rows_of(arm, part):
        return {(r["row"], r.get("m")): r for r in full[arm][part]}

    def floor_row(arm, row, m=100):
        return rows_of(arm, "floors")[row, m]

    def gcm(arm, row):
        return rows_of(arm, "gcm")[row, None]

    def one_out(arm, row):
        return rows_of(arm, "leave_one_stage_out")[row, None]

    def ci(arm, row):
        return rows_of(arm, "sample_bootstrap")[row, None]["CI95"]

    def placed(arm):
        return {r["score"].replace(" v1", "").replace("SCENT ", ""): r for r in dirs[arm]["rows"]}

    def primary(arm, geo="GSE106474"):
        return {r["row"].split()[1]: r["registered"] for r in full[arm]["floors"]
                if "isotonic" in r["registered"] and r["row"].startswith(geo)}

    def sets(arm, geo, cells="all", score=ct):
        return imp[geo][cells][score][arm]

    def reach(arm, geo, cells, key, score=ct):
        return sets(arm, geo, cells, score)[key]["at_or_above_the_score"]

    def above(arm, geo, cells, key, score=ct):
        return sets(arm, geo, cells, score)[key]["exceeds"]

    GC, J = "on_gene_count", "jointly"
    F, W, X, M, S, T = "GSE106474", "GSE112294", "GSE113074", "GSE169210", "GSE223922", "GSE223922b"
    stage = lambda arm, geo, cells="all", score=ct: sets(arm, geo, cells, score)["spearman_with_stage"]  # noqa: E731
    trend = lambda arm, geo, cells="all": sets(arm, geo, cells)["trend_over_units"]  # noqa: E731

    # ---- Appendix A
    b.sentence("p_appx", "Six of the nine carry skill beyond their primitive, each above its own measured null", "rows above the registered floor",
               lambda a: (dirs[a]["clear_registered"], len(dirs[a]["clear_registered"]) == 6), DIR)
    b.numbers("p_appx", "against a floor of @, signalling entropy from", ["joint floor"],
              *both(lambda a: [placed(a)[ct]["joint4"]["floor_registered_k4"]]), DIR, "grid point at k = 4 nearest the correlation with gene count")
    rho = {a: placed(a)[ct]["rho_score_primitive"] for a in ARMS}

    # ---- Appendix B
    g = lambda a: gap[a]["CytoTRACE v1"]  # noqa: E731
    b.numbers("p_appx", "single stage gap is @ for CytoTRACE, and it rises with separation to @ four stages apart and @ or above from eight",
              ["gap 1", "gap 4", "smallest from gap 8"], *both(lambda a: [g(a)["gaps"][0], g(a)["gaps"][3], min(g(a)["gaps"][7:])]), GAP)
    b.sentence("p_appx", "For CytoTRACE, signalling entropy and ORIGINS concordance rises with separation and saturates", "CytoTRACE by gap",
               lambda a: ([round(v, 4) for v in g(a)["gaps"]], min(np.diff(g(a)["gaps"])) > -0.001), GAP)
    b.numbers("p_appx", "CytoTRACE's concordance is negative at three: @ at 3.3 to 3.7 hours, @ at 3.7 to 4.3 and @ at 5.3 to 6",
              ["3.3 to 3.7 h", "3.7 to 4.3 h", "5.3 to 6 h"], *both(lambda a: [g(a)["transitions"][i] for i in (0, 1, 4)]), GAP)
    hours = load("port", "stage_gap/stage_gap.json")["transition_labels_hpf"]
    b.sentence("p_appx", "CytoTRACE's concordance is negative at three", "negative transitions of CytoTRACE",
               lambda a: ({h: round(v, 4) for h, v in zip(hours, g(a)["transitions"]) if v < 0}, sum(v < 0 for v in g(a)["transitions"]) == 3), GAP)
    b.numbers("p_appx", "the concordance is @ for CytoTRACE and +0.461 for signalling entropy, above the reported @ and 0.430",
              ["all cross-stage pairs", "reported value"], *both(lambda a: [g(a)["all_cross_stage"], g(a)["taub_scipy"]]), GAP)
    b.numbers("p_appx", "CytoTRACE retains @ of its @ and signalling entropy", ["retention", "all cross-stage pairs"],
              *both(lambda a: [g(a)["retention"], g(a)["all_cross_stage"]]), GAP)
    b.numbers("p_appx", "with 95\\% intervals of $[@, @]$ and", ["retention, 2.5%", "retention, 97.5%"], *both(lambda a: g(a)["retention_ci95"]), GAP)
    b.numbers("p_appx", "CytoTRACE v1 & " + " & ".join("@" * 11) + " \\\\", [f"table tab:gap, g{k}" for k in range(1, 12)], *both(lambda a: g(a)["gaps"]), GAP)

    # ---- Appendix C
    b.numbers("p_appx", "CytoTRACE reads @ against @, signalling entropy", ["locked order of July", "registered value"],
              *both(lambda a: [dec[a]["locked_order"], dec[a]["single"]["kang_wdm_taub"]["tau"]]), DEC)
    b.sentence("p_appx", "Re-running on that ordinal moves every value and changes no verdict", "CytoTRACE on the locked order against its floor",
               lambda a: ([dec[a]["locked_order"], placed(a)[ct]["floor_registered"]], dec[a]["locked_order"] > placed(a)[ct]["floor_registered"]), DEC)

    # ---- Appendix D
    run = json.loads((HERE / "results/compare.json").read_text())
    b.sentence("p_appx", "it was not compared numerically with the R package", "lowest Spearman with the R function on 30 chunks: port, R steps",
               lambda a: ((run["lowest"]["port"], a == "port") if a == "port" else (run["lowest"]["transcription"], False)),
               "experiments/cytotrace_r_check/compare.py", "the description of the port in this paragraph has to change")

    def half_widths(a):
        v = [r["floor_registered"] / ((r["cs_registered_CI95"][1] - r["cs_registered_CI95"][0]) / 2) for r in dirs[a]["rows"] if r["n"] == 39505]
        return [round(min(v), 2), round(max(v), 2), round(placed(a)[ct]["floor_registered"] / np.diff(placed(a)[ct]["cs_registered_CI95"])[0] * 2, 2)], round(min(v)) == 2 and round(max(v)) == 7
    b.sentence("p_appx", "floors sit two to seven interval half-widths above zero", "smallest and largest over six rows, and CytoTRACE's", half_widths, DIR)

    # ---- Appendix E, the sorted blood atlas
    h, u = "GSE117498h", "GSE117498"
    note = "R's steps up to the signature (census, mean of log2) on the deposit's counts, " + "{} gene names; then the functions of the run record"
    b.numbers("p_appx", "then read @ for the marginal gap and @ for the conditional skill", ["gap, names not merged", "conditional skill, names not merged"],
              *both(lambda a: [srt[a][u]["marginal_delta"], srt[a][u]["conditional_skill"]]), W4, note.format("unmerged"))
    b.sentence("p_appx", "for the conditional skill, and no verdict changes", "verdict of the run record, names merged and not",
               lambda a: ([srt[a][k]["verdict"] for k in (h, u)], srt[a][h]["verdict"] == srt[a][u]["verdict"]), W4)
    b.numbers("p_appx", "The conditional skill of @ in Appendix", ["conditional skill"], *both(lambda a: [srt[a][h]["conditional_skill"]]), W4, note.format("merged"))
    b.numbers("p_appx", "and the @ was produced by the single-covariate", ["conditional skill"], *both(lambda a: [srt[a][h]["conditional_skill"]]), W4, note.format("merged"))
    b.numbers("p_appx", "On these cells both return @", ["both estimators"], *both(lambda a: [srt[a][h]["conditional_skill"]]), W4, note.format("merged"))
    b.sentence("p_appx", "On these cells both return", "single- and multi-covariate estimator",
               lambda a: ([srt[a][h]["conditional_skill"], srt[a][h]["conditional_skill_multi_covariate"]],
                          round(srt[a][h]["conditional_skill"], 4) == round(srt[a][h]["conditional_skill_multi_covariate"], 4)), W4)

    # ---- Appendix G, direction
    b.numbers("p_appx", "the two floors differ by at most @ across the nine rows", ["largest difference of the two floors"],
              *both(lambda a: [max(abs(r["floor_registered"] - r["floor_align_off"]) for r in dirs[a]["rows"])]), DIR)
    b.sentence("p_appx", "Six rows clear under each reading, and four clear under both: CytoTRACE, NCG, dpath and StemFinder", "rows above their floors",
               lambda a: ({k: dirs[a][k] for k in ("clear_registered", "clear_authors_polarity", "clear_both")},
                          [len(dirs[a][k]) for k in ("clear_registered", "clear_authors_polarity", "clear_both")] == [6, 6, 4]), DIR)
    b.sentence("p_appx", "Four rows reverse.", "rows whose order runs against their authors",
               lambda a: (dirs[a]["runs_against_authors"], len(dirs[a]["runs_against_authors"]) == 4), DIR)
    b.sentence("p_appx", "CytoTRACE's direction does not replicate on a second zebrafish series", "Spearman with stage on the two series",
               lambda a: ([marg[a][F][ct], marg[a][W][ct]], marg[a][F][ct] * marg[a][W][ct] < 0), "experiments/conditional_null/report.py")
    b.sentence("p_appx", "CCAT, SLICE and MCE lie below it, outside the values the null produces", "rows below the null's 2.5th percentile",
               lambda a: ([r["score"] for r in dirs[a]["rows"] if r["below_null_p2_5_align_on"]],
                          {r["score"] for r in dirs[a]["rows"] if r["below_null_p2_5_align_on"]} == {"CCAT", "SLICE", "MCE"}), DIR)

    def direction_row(a):
        r = placed(a)[ct]
        return [r["rhoS_score_stage"], r["cs_registered"], r["floor_registered"], *r["cs_registered_CI95"], r["cs_authors_polarity"], r["floor_align_off"],
                r["null_cell_align_on"]["p2_5_min"], r["joint4"]["cs_registered"], r["joint4"]["cs_authors_polarity"]]
    b.numbers("p_appx", "CytoTRACE & 39,505 & @ & potent & with & @ / @ & [@, @] & @ / @ & @ & @ / @ \\\\",
              [f"table tab:direction, {k}" for k in ("Spearman with stage", "registered", "floor", "CI low", "CI high", "authors'", "floor, alignment off", "null 2.5%",
                                                     "joint, registered", "joint, authors'")], *both(direction_row), DIR)
    b.numbers("p_appx", "floors move by at most @; no verdict depends on the change", ["table tab:deviation"],
              *both(lambda a: [max(abs(r["floor_registered"] - r["floor_align_off"]) for r in dirs[a]["rows"])]), DIR)
    b.sentence("p_appx", "four of nine verdicts differ: signalling entropy and ORIGINS fail, CCAT and MCE clear; the count stays six; four rows clear under both",
               "rows whose verdict differs", lambda a: (dirs[a]["verdict_differs"], len(dirs[a]["verdict_differs"]) == 4), DIR)

    # ---- Appendix I, robustness
    moved = lambda a: {k: v["isotonic"]["value"] - v["linear"]["value"] for k, v in iso[a].items()}  # noqa: E731
    gain = lambda a: {k: v["isotonic"]["r2"] - v["linear"]["r2"] for k, v in iso[a].items()}  # noqa: E731
    src = "own_baseline/conditional_null.py"
    lost = "the script of 3 September is not in the repository; recomputed with the package's isotonic fit, its record is in the author's notes"
    b.numbers("p_appx", "moves least of the three largest rows, at @", ["isotonic against least squares"], *both(lambda a: [abs(moved(a)[ct])]), src, lost)
    b.sentence("p_appx", "no value moves by more than 0.034 in Kendall", "largest change over seven rows",
               lambda a: (max((abs(v), k) for k, v in moved(a).items())[::-1], max(map(abs, moved(a).values())) <= 0.034), src, lost)
    b.sentence("p_appx", "no verdict changes including CCAT's and SLICE's", "CytoTRACE above its floor under the isotonic fit",
               lambda a: (iso[a][ct]["isotonic"]["value"], iso[a][ct]["isotonic"]["value"] > placed(a)[ct]["floor_registered"]), src, lost)
    b.numbers("p_appx", "the largest gain in explained variance from dropping linearity is @, on NCG", ["largest gain"], *both(lambda a: [max(gain(a).values())]), src, lost)
    b.sentence("p_appx", "the largest gain in explained variance from dropping linearity is", "gain of every row",
               lambda a: ({k: round(v, 4) for k, v in gain(a).items()}, max(gain(a), key=gain(a).get) == "NCG"), src, lost)
    b.sentence("p_appx", "CytoTRACE, the most nonlinear pipeline over its primitive, moves least of the three largest rows", "changes of the three largest rows",
               lambda a: ({k: round(moved(a)[k], 4) for k in (ct, "SR", "ORIGINS")}, min((ct, "SR", "ORIGINS"), key=lambda k: abs(moved(a)[k])) == ct), src, lost)

    def drop_by_curve(a):
        from scipy.stats import spearmanr
        k = list(moved(a))
        r = float(spearmanr([gain(a)[i] for i in k], [-moved(a)[i] for i in k]).statistic)
        return r, r <= 0.3
    b.sentence("p_appx", "The plan for this check had predicted the largest drops where the relation is least linear, and that prediction failed",
               "Spearman over seven rows between the gain and the drop; the prediction needs a clearly positive one", drop_by_curve, src, lost)
    b.sentence("p_appx", "the grid point of CytoTRACE and ORIGINS, in 40 of 40", "correlation with gene count and the grid point nearest it",
               lambda a: ([rho[a], placed(a)[ct]["null_cell_align_on"]["rho"]], placed(a)[ct]["null_cell_align_on"]["rho"] == 0.5), DIR)
    verdicts = lambda a: [dec[a][k][n]["verdict"] for k in ("single", "with_library_size") for n in ("scipy_weightedtau", "kang_wdm_taub")]  # noqa: E731
    b.sentence("p_appx", "Under that rule the same five of the first seven rows were substantive", "CytoTRACE under the earlier rule, both kernels, without and with library size",
               lambda a: (verdicts(a), set(verdicts(a)) == {"ADDS-BEYOND"}), DEC)
    from own_baseline.floors import floor as grid_floor
    single = lambda a: dec[a]["single"]["scipy_weightedtau"]["tau"]  # noqa: E731
    wfloor = lambda a, k: grid_floor(39505, rho[a], "weighted", k)  # noqa: E731
    b.sentence("p_appx", "would fall from six of nine to five", "CytoTRACE's weighted tau and its floor",
               lambda a: ([single(a), wfloor(a, 1)["floor"]], single(a) > wfloor(a, 1)["floor"]), DEC)
    b.sentence("p_appx", "ORIGINS carries the same cost one stage later: its joint-4 residual under weighted tau, 0.155, sits below that grid point's null mean of 0.175",
               "joint residuals under weighted tau, CytoTRACE and ORIGINS, and the null mean",
               lambda a: ([*dec[a]["weighted_joint"].values(), wfloor(a, 4)["null_mean"]],
                          dec[a]["weighted_joint"][ct] > wfloor(a, 4)["null_mean"] > dec[a]["weighted_joint"]["ORIGINS"]), DEC)

    # ---- Appendix J, text
    b.sentence("p_appx", "no verdict moves across the three", "rows that clear at every stratum size, least squares and stratum mean",
               lambda a: (sorted({r["row"] for r in full[a]["floors"] if ct in r["row"] and r["registered"]["linear"]["clears"] and r["registered"]["stratum_mean"]["clears"]}),
                          all(len({r["registered"][w]["clears"] for r in full[a]["floors"] if r["row"] == f"{s} CytoTRACE"}) == 1 for s in (F, W, X) for w in ("linear", "stratum_mean"))), CN)
    b.sentence("p_appx", "no row of the audit is affected: their values sit far above their floors or below zero", "distance of CytoTRACE's correlation from the grid point; marked distant above 0.15",
               lambda a: ([grid_floor(39505, rho[a])["rho_offset"], grid_floor(39505, rho[a])["distant"]], not grid_floor(39505, rho[a])["distant"]), "own_baseline/floors.py")

    def clears(a, which="linear"):
        return {k for k, r in primary(a).items() if r[which]["clears"]}
    six = {ct, "SR", "ORIGINS", "NCG", "dpath", "StemFinder"}
    b.sentence("p_appx", "All six rows that clear the registered floor clear the permutation floor too, and it sits above the simulated one for CytoTRACE, signalling entropy and ORIGINS",
               "of the six, rows whose permutation floor is the higher one",
               lambda a: (sorted(k for k in six if primary(a)[k]["linear"]["floor_perm"] > placed(a)[k]["floor_registered"]),
                          clears(a) == six and {k for k in six if primary(a)[k]["linear"]["floor_perm"] > placed(a)[k]["floor_registered"]} == {ct, "SR", "ORIGINS"}), CN)
    b.sentence("p_appx", "stays above its own floor for the same six", "rows above the floor of the stratum mean",
               lambda a: (sorted(clears(a, "stratum_mean")), clears(a, "stratum_mean") == six), CN)
    batches = ("DS2", "DS3", "DS4", "DS5")
    inside = lambda a: [floor_row(a, f"{F} {d} CytoTRACE")["registered"]["linear"] for d in batches]  # noqa: E731
    b.sentence("p_appx", "Inside each of the four batches CytoTRACE, signalling entropy, ORIGINS and NCG stay above their floors", "batches in which CytoTRACE clears",
               lambda a: (sum(r["clears"] for r in inside(a)), all(r["clears"] for r in inside(a))), CN)
    b.numbers("p_appx", "gives intervals of @ to @, 0.285 to 0.493", ["over samples, 2.5%", "over samples, 97.5%"], *both(lambda a: ci(a, f"{F} CytoTRACE")), CN)
    b.sentence("p_appx", "it supports NCG and does not support signalling entropy", "CytoTRACE's trend over samples, p", lambda a: (trend(a, F)["p_two_sided"], trend(a, F)["supported"]), IMPACT)
    b.numbers("p_appx", "The joint rows read $T$ of @ for CytoTRACE", ["joint T"], *both(lambda a: [gcm(a, f"{F} CytoTRACE joint")["registered"]["T"]]), CN)
    b.sentence("p_appx", "All four verdicts hold, read against floors at this series' own", "CytoTRACE on GSE112294 and its floor",
               lambda a: ([floor_row(a, f"{W} CytoTRACE")["registered"]["linear"]["value"], des[a]["floor"]["1"]],
                          floor_row(a, f"{W} CytoTRACE")["registered"]["linear"]["value"] > des[a]["floor"]["1"]), CN)
    b.numbers("p_appx", "\\rowWCytoTRACECs{} against @, signalling entropy", ["registered floor on GSE112294"], *both(lambda a: [des[a]["floor"]["1"]]), DES,
              "a design point at the row's own correlation, rounded to three decimals as before")
    b.numbers("p_appx", "in its authors' direction it reads @ and does not replicate, and its gene-count signature turns with it, @ to @.",
              ["authors' direction", "signature with stage, GSE106474", "signature with stage, GSE112294"],
              *both(lambda a: [floor_row(a, f"{W} CytoTRACE")["authors"]["linear"]["value"], marg[a][F]["gene-count signature"], marg[a][W]["gene-count signature"]]),
              "experiments/conditional_null/report.py")
    b.sentence("p_appx", "At 1,000 counts per cell the gene count and CytoTRACE fall with stage on both series", "CytoTRACE with stage at 1,000 counts",
               lambda a: ([stage(a, F, "thinned"), stage(a, W, "thinned")], max(stage(a, F, "thinned"), stage(a, W, "thinned")) < -0.1), IMPACT)
    b.numbers("p_appx", "$\\rho$ is @, 0.923, 0.998 and 0.890", ["correlation with gene count, GSE112294"], *both(lambda a: [des[a]["rho"]]), DES)
    b.numbers("p_appx", "The joint floors are @, 0.0219 and 0.0239 for CytoTRACE, SR and MCE, whose joint values are @, +0.191", ["joint floor, GSE112294", "joint value, GSE112294"],
              *both(lambda a: [des[a]["floor"]["4"], gcm(a, f"{W} CytoTRACE joint")["cs_linear"]]), DES + ", " + CN)
    b.numbers("p_appx", "the sample intervals are @ to @ for CytoTRACE", ["over libraries, 2.5%", "over libraries, 97.5%"], *both(lambda a: ci(a, f"{W} CytoTRACE")), CN)
    b.sentence("p_appx", "no stage removal changes a sign", "CytoTRACE on GSE112294, smallest and largest with one stage out",
               lambda a: ([one_out(a, f"{W} CytoTRACE")[k] for k in ("min", "max")], one_out(a, f"{W} CytoTRACE")["min"] > 0), CN)
    b.sentence("p_appx", "Of the seven registered predictions, W1 to W4 and W7 hold.", "W7 for CytoTRACE: joint value, joint floor, T",
               lambda a: ([gcm(a, f"{W} CytoTRACE joint")["cs_linear"], des[a]["floor"]["4"], gcm(a, f"{W} CytoTRACE joint")["registered"]["T"]],
                          gcm(a, f"{W} CytoTRACE joint")["cs_linear"] > des[a]["floor"]["4"] and gcm(a, f"{W} CytoTRACE joint")["registered"]["T"] > 3.5), CN)
    b.sentence("p_appx", "W6 holds for SR and fails for CytoTRACE", "CytoTRACE with stage on GSE112294", lambda a: (marg[a][W][ct], marg[a][W][ct] > 0), CN)
    x1 = lambda a: floor_row(a, f"{X} CytoTRACE")["registered"]["linear"]  # noqa: E731
    b.sentence("p_appx", "each above its floor, and CCAT", "CytoTRACE on GSE113074 and its permutation floor", lambda a: ([x1(a)["value"], x1(a)["floor_perm"]], x1(a)["clears"]), CN)
    b.sentence("p_appx", "CytoTRACE and its gene-count signature change sign between the two zebrafish series", "with stage: CytoTRACE, signature, on each",
               lambda a: ([marg[a][s][k] for k in (ct, "gene-count signature") for s in (F, W)],
                          all(marg[a][F][k] * marg[a][W][k] < 0 for k in (ct, "gene-count signature"))), "experiments/conditional_null/report.py")

    # ---- Appendix J, tables
    def offsim(a):
        r, f = placed(a)[ct], floor_row(a, f"{F} CytoTRACE")["registered"]
        lo = one_out(a, f"{F} CytoTRACE")
        return [f["linear"]["value"], r["floor_registered"], f["linear"]["floor_perm"], f["stratum_mean"]["value"], f["stratum_mean"]["floor_perm"], f["isotonic"]["value"],
                gcm(a, f"{F} CytoTRACE")["registered"]["T"], sum(x["clears"] for x in inside(a)), *ci(a, f"{F} CytoTRACE"), lo["min"], lo["max"]]
    b.numbers("p_appx", "CytoTRACE & @ & @ & @ & @ / @ & @ & @ & @/4 & [@, @] & @ to @ \\\\",
              [f"table tab:offsim, {k}" for k in ("CS", "registered floor", "permutation floor", "stratum mean", "its floor", "isotonic", "T", "batches", "sample CI low",
                                                  "sample CI high", "one stage out, smallest", "one stage out, largest")], *both(offsim), CN)
    b.numbers("p_appx", "CytoTRACE & @ / @ & @ / @ & @ / @ & @ / @ \\\\", [f"table tab:batch, {d}, {k}" for d in batches for k in ("value", "floor")],
              *both(lambda a: [v for r in inside(a) for v in (r["value"], r["floor_perm"])]), CN)

    def series(a, geo):
        f, j = floor_row(a, f"{geo} CytoTRACE"), gcm(a, f"{geo} CytoTRACE joint")
        r, t = f["registered"], f["authors"]["linear"]
        v = [r["linear"]["value"], r["linear"]["floor_perm"], r["stratum_mean"]["value"], r["stratum_mean"]["floor_perm"], t["value"], t["floor_perm"], j["cs_linear"], j["registered"]["T"]]
        return v if geo == X else [v[0], des[a]["floor"]["1"], *v[1:]]
    names = ["CS", "permutation floor", "stratum mean", "its floor", "authors'", "its floor", "joint", "T"]
    b.numbers("p_appx", "GSE112294 & CytoTRACE & gene count & 36,749 & 7 & @ & @ & @ & @ / @ & @ / @ & @, @ \\\\",
              [f"table tab:series, GSE112294, {k}" for k in ("CS", "registered floor", *names[1:])], *both(lambda a: series(a, W)), CN)
    b.numbers("p_appx", "GSE113074 & CytoTRACE & gene count & 127,607 & 10 & @ & n/a & @ & @ / @ & @ / @ & @, @ \\\\",
              [f"table tab:series, GSE113074, {k}" for k in names], *both(lambda a: series(a, X)), CN)

    def rest(a, geo):
        f, m, lo = floor_row(a, f"{geo} CytoTRACE"), gcm(a, f"{geo} CytoTRACE")["registered"], one_out(a, f"{geo} CytoTRACE")
        return [f["registered"]["isotonic"]["value"], f["registered"]["isotonic"]["floor_perm"], m["T"], m["partial_rank_correlation"],
                f["authors"]["linear"]["value"], f["authors"]["linear"]["floor_perm"], lo["min"], lo["max"]]
    for geo in (F, W, X):
        b.numbers("p_appx", f"{geo} & CytoTRACE & @ / @ & @ & @ & @ / @ & @ to @ \\\\",
                  [f"table tab:offsim-all, {geo}, {k}" for k in ("isotonic", "its floor", "T", "r", "authors'", "its floor", "one stage out, smallest", "one stage out, largest")],
                  *both(lambda a: rest(a, geo)), CN)
    b.sentence("p_appx", "all six rows that clear stay above it, and the three that do not stay below", "rows above the permutation floor", lambda a: (sorted(clears(a)), clears(a) == six), CN)
    b.sentence("p_appx", "an isotonic fit and the stratum mean beside it; no row changes side", "rows above the floor of the isotonic fit",
               lambda a: (sorted(clears(a, "isotonic")), clears(a, "isotonic") == clears(a, "stratum_mean") == six), CN)
    five = (ct, "SR", "ORIGINS", "StemFinder", "dpath")
    b.sentence("p_appx", "the five joint rows that clear exceed $T = 3.5$", "joint T",
               lambda a: ({k: round(gcm(a, f"{F} {k} joint")["registered"]["T"], 1) for k in five}, all(gcm(a, f"{F} {k} joint")["registered"]["T"] > 3.5 for k in five)), CN)
    b.sentence("p_appx", "of the six rows that clear, it includes zero for NCG, dpath and StemFinder", "rows whose interval over samples includes zero",
               lambda a: (sorted(k for k in six if ci(a, f"{F} {k}")[0] <= 0 <= ci(a, f"{F} {k}")[1]),
                          {k for k in six if ci(a, f"{F} {k}")[0] <= 0 <= ci(a, f"{F} {k}")[1]} == {"NCG", "dpath", "StemFinder"}), CN)
    b.sentence("p_appx", "StemFinder and dpath fall below their registered floors, without the 6-somite stage and without bud", "of the six, rows below their floor with one stage out",
               lambda a: (sorted(k for k in six if one_out(a, f"{F} {k}")["min"] <= placed(a)[k]["floor_registered"]),
                          {k for k in six if one_out(a, f"{F} {k}")["min"] <= placed(a)[k]["floor_registered"]} == {"dpath", "StemFinder"}), CN)

    # ---- Appendix K
    def november(arm, file):
        """A result file of the November plans, before and after the correction."""
        return at_commit(BEFORE if arm == "port" else AFTER, f"experiments/specificity/results/{file}")
    ctl = np.load(EXP / "specificity/results/breadth_GSE223922b_control_values.npz")["full|a1_g200|joint"]
    b.sentence("p_appx_k", "The joint comparisons of CytoTRACE and MCE on the later zebrafish series are close calls", "sets at or above CytoTRACE jointly on the two draws; 97.5th percentile at 25",
               lambda a: ([reach(a, g, "all", J) for g in (S, T)], all(15 <= reach(a, g, "all", J) <= 40 for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "on the second draw both fall below the percentile when it is taken over the first 200 controls instead of all", "CytoTRACE jointly, the percentile over 200 and over all sets",
               lambda a: ([sets(a, T)[J]["conditional_skill"], float(np.quantile(ctl[:200], 0.975)), float(np.quantile(ctl, 0.975))],
                          np.quantile(ctl[:200], 0.975) > sets(a, T)[J]["conditional_skill"] > np.quantile(ctl, 0.975)), IMPACT)
    b.sentence("p_appx_k", "On GSE112294 CytoTRACE's increment over gene count lies above all \\ctlSets{} controls and its joint increment does too", "sets at or above it",
               lambda a: ([reach(a, W, "all", k) for k in (GC, J)], [reach(a, W, "all", k) for k in (GC, J)] == [0, 0]), IMPACT)
    b.sentence("p_appx_k", "On GSE113074 CytoTRACE's increment over gene count lies inside the controls", "sets at or above it, on gene count and jointly",
               lambda a: ([reach(a, X, "all", k) for k in (GC, J)], not above(a, X, "all", GC) and above(a, X, "all", J)), IMPACT)
    b.sentence("p_appx_k", "The joint increments of CytoTRACE and signalling entropy exceed the controls on all three series of the table, against their authors' direction for signalling entropy on each and for CytoTRACE on GSE112294",
               "sets at or above CytoTRACE jointly; its correlation with stage",
               lambda a: ([[reach(a, g, "all", J) for g in (F, W, X)], [round(stage(a, g), 4) for g in (F, W, X)]],
                          all(above(a, g, "all", J) for g in (F, W, X)) and [stage(a, g) > 0 for g in (F, W, X)] == [False, True, False]), IMPACT)
    b.sentence("p_appx_k", "both exceed them again, and CytoTRACE then runs in its authors' direction on all three", "at 1,000 counts: sets at or above it jointly, and with stage",
               lambda a: ([[reach(a, g, "thinned", J) for g in (F, W, X)], [round(stage(a, g, "thinned"), 4) for g in (F, W, X)]],
                          all(above(a, g, "thinned", J) and stage(a, g, "thinned") < 0 for g in (F, W, X))), IMPACT)
    b.sentence("p_appx_k", "That is what Table~\\ref{tab:spec-depth} shows.", "with stage, GSE106474 and GSE112294: 1,000 counts, then the same cells at raw depth",
               lambda a: ([round(stage(a, g, c), 4) for c in ("thinned", "kept") for g in (F, W)],
                          stage(a, F, "thinned") * stage(a, W, "thinned") > 0 > stage(a, F, "kept") * stage(a, W, "kept")), IMPACT)
    b.sentence("p_appx_k", "both inside the controls, whose 97.5th percentile is \\mouJointHi", "mouse, CytoTRACE jointly: value and sets at or above it",
               lambda a: ([sets(a, M)[J]["conditional_skill"], reach(a, M, "all", J)], not above(a, M, "all", J) and reach(a, M, "all", J) < 975), IMPACT,
               "on the R steps the value lies below every set, so inside is the wrong word")
    b.sentence("p_appx_k", "Over the embryos no residual trend is supported at that depth", "mouse, CytoTRACE's trend: tau and p, and the sign of its conditional skill",
               lambda a: ([trend(a, M)["tau"], trend(a, M)["p_two_sided"], np.sign(sets(a, M)[GC]["conditional_skill"])], trend(a, M)["p_two_sided"] >= 0.05), IMPACT,
               "not supported by the rule, because the trend runs against the sign of the conditional skill; the p is small, so the sentence needs that reason")
    b.sentence("p_appx_k", "At that depth it lies above all \\ctlSets{} unsmoothed controls, on gene count and jointly, and its residual trend over the embryos is supported, all against its authors' direction",
               "mouse at 1,000 counts: sets at or above it, p, with stage",
               lambda a: ([reach(a, M, "thinned", GC), reach(a, M, "thinned", J), trend(a, M, "thinned")["p_two_sided"], stage(a, M, "thinned")],
                          reach(a, M, "thinned", GC) == reach(a, M, "thinned", J) == 0 and trend(a, M, "thinned")["supported"] and stage(a, M, "thinned") > 0), IMPACT)
    b.sentence("p_appx_k", "at the boundary of the unsmoothed controls, whose 97.5th percentile is \\surJointHi", "GSE223922, CytoTRACE jointly: value, sets at or above it",
               lambda a: ([sets(a, S)[J]["conditional_skill"], reach(a, S, "all", J)], sets(a, S)[J]["depends_on_the_sets_drawn"]), IMPACT)
    b.sentence("p_appx_k", "and its residual trend holds over the \\surUnits{} pools", "GSE223922, p of CytoTRACE's trend", lambda a: (trend(a, S)["p_two_sided"], trend(a, S)["supported"]), IMPACT)
    b.sentence("p_appx_k", "so the selection does not account for the change at equal depth", "GSE223922, CytoTRACE with stage: all cells, kept cells, 1,000 counts",
               lambda a: ([round(stage(a, S, c), 4) for c in ("all", "kept", "thinned")], abs(stage(a, S, "kept")) > 0.1 > abs(stage(a, S, "thinned"))), IMPACT)
    b.sentence("p_appx_k", "At that depth it lies inside the controls on both draws, on gene count and jointly, and its residual trend over the pools is not supported", "both draws at 1,000 counts: sets at or above it, p",
               lambda a: ([[reach(a, g, "thinned", k) for g in (S, T) for k in (GC, J)], [trend(a, g, "thinned")["p_two_sided"] for g in (S, T)]],
                          not any(above(a, g, "thinned", k) for g in (S, T) for k in (GC, J)) and not any(trend(a, g, "thinned")["supported"] for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "Jointly it lies inside them on these cells at raw depth as well", "both draws, kept cells at raw depth, sets at or above it jointly",
               lambda a: ([reach(a, g, "kept", J) for g in (S, T)], not any(above(a, g, "kept", J) for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "against a 97.5th percentile of \\surbJointHi, and holds over the pools", "second draw, CytoTRACE jointly: value, percentile, p of the trend",
               lambda a: ([sets(a, T)[J]["conditional_skill"], sets(a, T)[J]["controls_p975"], trend(a, T)["p_two_sided"]], above(a, T, "all", J) and trend(a, T)["supported"]), IMPACT)
    G = "GCS"
    b.sentence("p_appx_k", "At raw depth on the later zebrafish series it exceeds the random sets on gene count, and with four primitives removed it lies below every one of them on both draws",
               "signature: sets at or above it on gene count, jointly, on both draws",
               lambda a: ([reach(a, g, "all", k, G) for k in (GC, J) for g in (S, T)],
                          all(above(a, g, "all", GC, G) for g in (S, T)) and all(reach(a, g, "all", J, G) == 1000 for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "where CytoTRACE lies just above their 97.5th percentile", "CytoTRACE jointly on both draws, sets at or above it",
               lambda a: ([reach(a, g, "all", J) for g in (S, T)], all(above(a, g, "all", J) for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "On mouse it lies inside them on both comparisons", "signature on mouse, sets at or above it on gene count and jointly",
               lambda a: ([reach(a, M, "all", k, G) for k in (GC, J)], all(25 < reach(a, M, "all", k, G) < 975 for k in (GC, J))), IMPACT)
    b.sentence("p_appx_k", "At 1,000 counts the signature lies inside the sets on both draws of the later zebrafish series", "signature at 1,000 counts, both draws, gene count and jointly",
               lambda a: ([reach(a, g, "thinned", k, G) for g in (S, T) for k in (GC, J)], not any(above(a, g, "thinned", k, G) for g in (S, T) for k in (GC, J))), IMPACT)
    b.sentence("p_appx_k", "With gene count removed it already does on the same cells at raw depth, so that change comes with the dropped cells", "signature on the kept cells at raw depth, both draws, on gene count",
               lambda a: ([reach(a, g, "kept", GC, G) for g in (S, T)], not any(above(a, g, "kept", GC, G) for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "Jointly it still lies below nearly all of the sets there", "signature on the kept cells at raw depth, both draws, jointly",
               lambda a: ([reach(a, g, "kept", J, G) for g in (S, T)], all(reach(a, g, "kept", J, G) > 975 for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "On mouse it lies above all of them at 1,000 counts, where it rises with time", "signature on mouse at 1,000 counts: sets at or above it, with time",
               lambda a: ([reach(a, M, "thinned", GC, G), reach(a, M, "thinned", J, G), stage(a, M, "thinned", G)],
                          reach(a, M, "thinned", GC, G) == reach(a, M, "thinned", J, G) == 0 and stage(a, M, "thinned", G) > 0), IMPACT)
    gcs = lambda a: november(a, "breadth_GSE169210.json")["rows"][G]  # noqa: E731
    b.sentence("p_appx_k", "which fails for the signature on mouse", "signature on mouse: conditional skill on gene count, tau and p of its trend",
               lambda a: ([gcs(a)["conditional_skill"], *(gcs(a)["sample_test"][q] for q in ("tau", "p_two_sided"))], gcs(a)["conditional_skill"] * gcs(a)["sample_test"]["tau"] < 0),
               BREADTH, "the signs still differ; on the R steps p is above 0.05 as well")
    early = lambda a, g: november(a, f"specificity_{g}.json")  # noqa: E731
    b.sentence("p_appx_k", "CytoTRACE lies above all \\ablSets{} random-gene controls on both early zebrafish series", "share of the controls through its own pipeline below it, on gene count and jointly, GSE106474 then GSE112294",
               lambda a: ([early(a, g)["rows"][ct]["vs_controls"]["a3"][k] for g in (F, W) for k in A3], all(early(a, g)["rows"][ct]["vs_controls"]["a3"][k] == 1 for g in (F, W) for k in A3)), SPEC)
    hours = lambda a: [early(a, g)["depth"]["shared_window"][k]["spearman_cytotrace_with_stage"] for k in ("window", "window_thinned") for g in (F, W)]  # noqa: E731
    b.sentence("p_appx_k", "and the shared hours do not account for the reversal", "CytoTRACE with stage on the shared hours, GSE106474 and GSE112294: raw depth, 1,000 counts",
               lambda a: (hours(a), hours(a)[0] * hours(a)[1] < 0 and min(map(abs, hours(a))) >= 0.1), SPEC)
    b.sentence("p_appx_k", "that code returns the audit's CytoTRACE values exactly on both series", "largest difference, GSE106474 and GSE112294",
               lambda a: ([november(a, "blind_cytotrace.json")[g]["max_abs_diff_rerun_vs_deposit"] for g in (F, W)],
                          max(november(a, "blind_cytotrace.json")[g]["max_abs_diff_rerun_vs_deposit"] for g in (F, W)) == 0), SPEC)
    b.sentence("p_appx_k", "at raw depth all six rows that clear exceed the unsmoothed controls jointly", "CytoTRACE on GSE106474, sets at or above it on gene count and jointly",
               lambda a: ([reach(a, F, "all", k) for k in (GC, J)], above(a, F, "all", GC) and above(a, F, "all", J)), IMPACT)
    b.sentence("p_appx_k", "at raw depth the joint increments of CytoTRACE and signalling entropy lie inside the controls and no trend holds over embryos", "mouse: CytoTRACE jointly, sets at or above it, p of its trend",
               lambda a: ([reach(a, M, "all", J), trend(a, M)["p_two_sided"]], not above(a, M, "all", J) and not trend(a, M)["supported"]), IMPACT,
               "holds as a verdict; on the R steps the joint value is below every set and the trend has a small p in the other direction")
    b.sentence("p_appx_k", "at raw depth CytoTRACE exceeds the unsmoothed controls and holds over hashed pools", "both draws: sets at or above it on gene count, jointly, p",
               lambda a: ([[reach(a, g, "all", k) for k in (GC, J) for g in (S, T)], [trend(a, g)["p_two_sided"] for g in (S, T)]],
                          all(above(a, g, "all", k) for k in (GC, J) for g in (S, T)) and all(trend(a, g)["supported"] for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "though on those cells it has lost the joint place at raw depth already", "both draws jointly, sets at or above it: all cells, kept cells",
               lambda a: ([reach(a, g, c, J) for c in ("all", "kept") for g in (S, T)], all(above(a, g, "all", J) and not above(a, g, "kept", J) for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "at 1,000 counts neither gene count nor CytoTRACE reaches a Spearman of 0.1 with stage", "CytoTRACE with stage at 1,000 counts, both draws",
               lambda a: ([stage(a, g, "thinned") for g in (S, T)], all(abs(stage(a, g, "thinned")) < 0.1 for g in (S, T))), IMPACT)
    b.sentence("p_appx_k", "at 1,000 counts per cell CytoTRACE runs in its authors' direction on both early zebrafish series", "CytoTRACE with stage at 1,000 counts",
               lambda a: ([stage(a, g, "thinned") for g in (F, W)], all(stage(a, g, "thinned") < -0.1 for g in (F, W))), IMPACT)

    # ---- Appendix L
    near = {"mouse, gene count": (M, GC), "GSE223922, joint": (S, J), "second draw, joint": (T, J), "mouse, joint": (M, J), "GSE106474, gene count": (F, GC), "GSE106474, joint": (F, J),
            "GSE112294, gene count": (W, GC), "GSE112294, joint": (W, J), "GSE113074, gene count": (X, GC), "GSE113074, joint": (X, J), "GSE223922, gene count": (S, GC),
            "second draw, gene count": (T, GC)}
    at = lambda a: {k: reach(a, g, "all", c) for k, (g, c) in near.items() if 20 <= reach(a, g, "all", c) <= 30}  # noqa: E731
    b.sentence("p_appx_l", "CytoTRACE on gene count on mouse, and CytoTRACE and MCE jointly on GSE223922", "CytoTRACE's comparisons at raw depth within half a point of the 97.5th percentile (20 to 30 of 1,000 sets)",
               lambda a: (at(a), {"mouse, gene count", "GSE223922, joint"} <= set(at(a))), IMPACT)

    # ---- Appendix M
    b.numbers("p_appx_m", "by a marginal gap of @ and reads as evidence", ["marginal gap"], *both(lambda a: [srt[a][h]["marginal_delta"]]), W4, note.format("merged"))
    b.numbers("p_appx_m", "It is positive here, @ with a bootstrap interval of @ to @, and it clears", ["conditional skill", "2.5%", "97.5%"],
              *both(lambda a: [srt[a][h]["conditional_skill"], *srt[a][h]["conditional_skill_CI95"]]), W4, note.format("merged"))
    d = direction()
    ceiling = max(float(r["p97.5"]) for r in d.null_rows() if r["kernel"] == "kendalltau" and r["null"] == "B" and float(r["rho_target"]) < 1)
    b.sentence("p_appx_m", "it clears every floor this calibration measured under $\\tau_b$ below $\\rho = 1$, with alignment on or off, the largest of which is 0.0841",
               "conditional skill against the largest floor", lambda a: ([srt[a][h]["conditional_skill"], round(ceiling, 4)], srt[a][h]["conditional_skill"] > ceiling), W4)
    b.sentence("p_appx_m", "The marginal gap and the conditional skill both read, taken alone, as skill beyond the primitive", "gap, conditional skill, and a floor not in the manuscript: a design point at 12,354 cells, four levels and the signature's correlation",
               lambda a: ([srt[a][h]["marginal_delta"], srt[a][h]["conditional_skill"], own[a]["floor"]["1"], own[a]["rho"]],
                          srt[a][h]["verdict"] == "SCORE-BEATS-PRIMITIVE" and srt[a][h]["conditional_skill"] > own[a]["floor"]["1"]), W4 + ", " + DES)
    ends = lambda a: [srt[a][h][k] for k in ("skill_score", "skill_primitive", "AUROC_score_top_vs_bot", "AUROC_primitive_top_vs_bot")]  # noqa: E731
    b.sentence("p_appx_m", "both below 0.5, so between the stem compartment and the bottom tier the ordering they agree on is the reversed one", "AUROC of signature and gene count",
               lambda a: (ends(a)[2:], max(ends(a)[2:]) < 0.5), W4)
    b.sentence("p_appx_m", "although it ranks stem cells below the bottom tier, because the primitive points the wrong way", "tau_b of signature and gene count over four tiers",
               lambda a: (ends(a)[:2], ends(a)[0] > ends(a)[1] and ends(a)[1] < 0), W4)
    b.sentence("p_appx_m", "What it adds, in $\\tau_b$ over all four tiers, is a sign correction", "tau_b of signature and gene count over four tiers",
               lambda a: (ends(a)[:2], ends(a)[0] > 0 > ends(a)[1]), W4)
    b.sentence("p_appx_m", "the score sits at $+$\\dtwoBloodGcsTauRaw{} in marginal skill", "tau_b of the signature over four tiers; the plus is typed before the macro",
               lambda a: (ends(a)[0], ends(a)[0] > 0), W4, "the typed plus has to go, here and in line 19")
    b.sentence("p_appx_m", "the two measures part ways, $\\tau_b$ $+$\\dtwoBloodGcsTauRaw{} over all four tiers against AUROC", "signature: tau_b over four tiers, AUROC of the two ends",
               lambda a: ([ends(a)[0], ends(a)[2]], ends(a)[0] > 0 and ends(a)[2] < 0.5), W4, "on the R steps both point the wrong way")
    b.sentence("p_appx_m", "CytoTRACE is the strongest of the nine placed scores at raw depth", "the row with the largest conditional skill",
               lambda a: (max(placed(a), key=lambda k: placed(a)[k]["cs_registered"]), max(placed(a), key=lambda k: placed(a)[k]["cs_registered"]) == ct), DIR)

    # ---- Appendix N
    keep = lambda a: [gap[a][k]["retention"] for k in ("CytoTRACE v1", "SCENT SR")]  # noqa: E731
    b.sentence("p_appx_n", "the result fell in the middle band", "share of concordance that adjacent stages keep, CytoTRACE and SR; fine at 0.50 in both, coarse below 0.25 in either",
               lambda a: (keep(a), min(keep(a)) < 0.5 and min(keep(a)) >= 0.25), GAP, "the bands are in the plan of 4 September in the author's notes")
    b.numbers("p_appx_n", "keeps \\rowFCytoTRACECs{} against a floor of @, and \\rowFCytoTRACEJoint{} against @ after four", ["registered floor", "joint floor"],
              *both(lambda a: [placed(a)[ct]["floor_registered"], placed(a)[ct]["joint4"]["floor_registered_k4"]]), DIR)
    b.sentence("p_appx_n", "above all \\ctlSets{} unsmoothed random sets on both", "at 1,000 counts on gene count, sets at or above it", lambda a: ([reach(a, g, "thinned", GC) for g in (F, W)],
               [reach(a, g, "thinned", GC) for g in (F, W)] == [0, 0]), IMPACT)
    b.sentence("p_appx_n", "At raw depth CytoTRACE is the one row that clears under both directions, exceeds the random gene sets on its own primitive and jointly, and holds over samples", "sets at or above it, p of its trend",
               lambda a: ([reach(a, F, "all", GC), reach(a, F, "all", J), trend(a, F)["p_two_sided"]],
                          "CytoTRACE v1" in dirs[a]["clear_both"] and above(a, F, "all", GC) and above(a, F, "all", J) and trend(a, F)["supported"]), IMPACT)
    b.sentence("p_appx_n", "On the mouse series at raw depth neither CytoTRACE nor signalling entropy exceeds the controls jointly or holds over embryos", "sets at or above it jointly, tau and p of its trend",
               lambda a: ([reach(a, M, "all", J), trend(a, M)["tau"], trend(a, M)["p_two_sided"]], not above(a, M, "all", J) and not trend(a, M)["supported"]), IMPACT,
               "holds as a verdict; the small p belongs to a trend against the sign of the conditional skill")
    b.sentence("p_appx_n", "CytoTRACE holds over the pools and lies at the boundary of the unsmoothed sets jointly", "sets at or above it jointly on both draws, p",
               lambda a: ([[reach(a, g, "all", J) for g in (S, T)], [trend(a, g)["p_two_sided"] for g in (S, T)]],
                          all(trend(a, g)["supported"] and sets(a, g)[J]["depends_on_the_sets_drawn"] for g in (S, T))), IMPACT)
    b.sentence("p_appx_n", "where on the cells kept it has lost the joint place at raw depth already, and both on mouse, where it runs against its authors' direction", "both draws jointly, sets at or above it: all cells, kept cells",
               lambda a: ([reach(a, g, c, J) for c in ("all", "kept") for g in (S, T)], all(above(a, g, "all", J) and not above(a, g, "kept", J) for g in (S, T))), IMPACT)

    # ---- Appendix O
    b.numbers("p_appx_o", "with @ sets at or above it on each draw", ["later series, first draw"], *both(lambda a: [reach(a, S, "all", J)]), IMPACT)
    b.sentence("p_appx_o", "The November value was itself at the boundary, with 20 sets at or above it on each draw", "sets at or above it jointly, on each draw",
               lambda a: ([reach(a, g, "all", J) for g in (S, T)], all(sets(a, g)[J]["depends_on_the_sets_drawn"] for g in (S, T))), IMPACT)
    b.sentence("p_appx_o", "On the later zebrafish series the rule above credits the change on gene count to depth", "both draws on gene count, sets at or above it: kept cells at raw depth, 1,000 counts",
               lambda a: ([reach(a, g, c, GC) for c in ("kept", "thinned") for g in (S, T)], all(above(a, g, "kept", GC) and not above(a, g, "thinned", GC) for g in (S, T))), IMPACT)
    b.sentence("p_appx_o", "The same holds for its trend over the pools, which the kept cells still show at raw depth", "both draws, p: kept cells at raw depth, 1,000 counts",
               lambda a: ([trend(a, g, c)["p_two_sided"] for c in ("kept", "thinned") for g in (S, T)],
                          all(trend(a, g, "kept")["supported"] and not trend(a, g, "thinned")["supported"] for g in (S, T))), IMPACT)
    b.sentence("p_appx_o", "Jointly it already lies inside the sets on the kept cells at raw depth", "both draws jointly, sets at or above it: all cells, kept cells, 1,000 counts",
               lambda a: ([reach(a, g, c, J) for c in ("all", "kept", "thinned") for g in (S, T)], all(above(a, g, "all", J) and not above(a, g, "kept", J) for g in (S, T))), IMPACT,
               "the sentence explains a change against November; on the R steps CytoTRACE is inside on all cells too, so there is none")
    b.sentence("p_appx_o", "E2 failed on GSE113074, where CytoTRACE exceeds the sets on gene count", "GSE113074 on gene count, sets at or above it: kept cells at raw depth, 1,000 counts",
               lambda a: ([reach(a, X, c, GC) for c in ("kept", "thinned")], above(a, X, "kept", GC) and above(a, X, "thinned", GC)), IMPACT)
    b.sentence("p_appx_o", "E3 failed on GSE169210, where CytoTRACE exceeds the sets jointly", "mouse at 1,000 counts jointly, sets at or above it", lambda a: (reach(a, M, "thinned", J), above(a, M, "thinned", J)), IMPACT)
    b.sentence("p_appx_o", "E7 failed on three data sets.", "p of CytoTRACE's trend at 1,000 counts, both draws and mouse",
               lambda a: ([trend(a, g, "thinned")["p_two_sided"] for g in (S, T, M)], [trend(a, g, "thinned")["supported"] for g in (F, W, S, T, M)] == [True, True, False, False, True]), IMPACT)
    b.sentence("p_appx_o", "CytoTRACE's unsmoothed signature exceeds the sets on the same series as the score does", "at 1,000 counts, series where the signature exceeds them on gene count and jointly",
               lambda a: ([[g for g in imp if above(a, g, "thinned", k, G)] for k in (GC, J)],
                          all([above(a, g, "thinned", k, G) for g in imp] == [above(a, g, "thinned", k) for g in imp] for k in (GC, J))), IMPACT)

    b.sentence("p_appx_k", "CytoTRACE is supported there on GSE106474", "trend over samples at 1,000 counts, p on GSE106474 and GSE112294",
               lambda a: ([trend(a, g, "thinned")["p_two_sided"] for g in (F, W)], all(trend(a, g, "thinned")["supported"] for g in (F, W))), IMPACT)
    b.sentence("p_appx_k", "equal depth reverses CytoTRACE, which then exceeds the unsmoothed controls and holds over embryos against its authors' direction", "mouse, CytoTRACE with time: raw depth, 1,000 counts",
               lambda a: ([stage(a, M), stage(a, M, "thinned")], stage(a, M) < -0.1 and stage(a, M, "thinned") > 0.1), IMPACT, "on the R steps the raw correlation is below 0.1 in size, so there is hardly a direction to reverse")
    b.sentence("p_appx_o", "CytoTRACE and signalling entropy do not exceed the random sets jointly; no trend over embryos for any of four scores",
               "mouse, prediction M12, held in November: CytoTRACE falls with time at raw depth, Spearman -0.1 or below", lambda a: (stage(a, M), stage(a, M) <= -0.1), IMPACT,
               "M12 now fails: one more in this list, and the counts behind mouPredHeld and predMHeld change")
    b.sentence("p_appx_o", "signalling entropy does not exceed the random sets and MCE does; no trend over pools for three of four scores",
               "GSE223922, prediction Z2, held in November: CytoTRACE exceeds the random sets jointly; sets at or above it", lambda a: (reach(a, S, "all", J), above(a, S, "all", J)), IMPACT,
               "Z2 now fails: one more in this list, and the counts behind surPredHeld and predZHeld change")
    b.sentence("p_appx_o", "under half of 50 random sets pass on PCC(x, degree); CCAT's trend is supported", "CytoTRACE's four outcomes (jointly, trend, direction at raw depth, at 1,000 counts) on the two draws",
               lambda a: ([[above(a, g, "all", J), trend(a, g)["supported"], stage(a, g) <= -0.1, stage(a, g, "thinned") <= -0.1] for g in (S, T)],
                          len({(above(a, g, "all", J), trend(a, g)["supported"], stage(a, g) <= -0.1, stage(a, g, "thinned") <= -0.1) for g in (S, T)}) == 1), IMPACT)

    if not files:
        return b

    # ---- files
    (HERE / "results/appendix_typed.json").write_text(json.dumps(b.rows, indent=1) + "\n")
    stored = stored_null()
    out, check = {k: stored[k] for k in ("n_draws", "n_boot", "seed")}, {}
    for part in ("floors", "gcm", "leave_one_stage_out", "sample_bootstrap"):
        out[part] = [r for r in full["r_steps"][part] if ct in r["row"].split()]
        for name, arm in ((ct, "port"), (CONTROL, "r_steps")):
            mine = {(r["row"], r.get("m")): r for r in load(arm, "conditional_null/conditional_null.json")[part]}
            was = {(r["row"], r.get("m")): r for r in stored[part] if name in r["row"].split()}
            n, far = zip(*[apart(was[k], mine[k]) for k in was])
            c = check.setdefault(f"{name}, {'scores of the port' if arm == 'port' else 'run beside the R steps'}", {"entries": 0, "numbers": 0, "largest_difference": 0.0})
            c["entries"], c["numbers"], c["largest_difference"] = c["entries"] + len(was), c["numbers"] + sum(n), max(c["largest_difference"], *far)
    (HERE / "results/conditional_null_cytotrace.json").write_text(json.dumps({"made_by": "refresh_appendix.py", "returns_the_stored_entries": check} | out, indent=1) + "\n")
    (HERE / "results/sorted_blood.json").write_text(json.dumps({
        "made_by": "refresh_appendix.py", "what": "CytoTRACE's gene-count signature on the ranked cells of GSE117498, by the functions of experiments/w4/scripts/w4_gate2_run.py under Kendall's tau_b; "
        "h: the gene names of the two groups of files merged", "floor": "not registered: a design point of run_missing_cells.py at these cells, four levels and the signature's correlation with gene count, run on "
        "20 December 2026 after the value was known", "port": srt["port"] | {"floor": own["port"]}, "r_steps": srt["r_steps"] | {"floor": own["r_steps"]}}, indent=1) + "\n")
    bad = [r for r in b.rows if not r["reproduced"]]
    print(f"manuscript {PAPER}: {len(b.rows)} entries, {sum(r['kind'] == 'number' for r in b.rows)} numbers; not returned by the port: {len(bad)}")
    print(json.dumps(check))
    for r in b.rows:
        if r in bad or not r["unchanged_digits"] or r.get("holds") is False:
            print(f"{'?' if r in bad else ' '} {r['file']}:{r['line']} {r['label']}: {r['old_printed'][:60]} -> {r['new']}" + ("" if r["kind"] == "number" else f"  (was {r['old_recomputed']}) holds={r['holds']}"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["compute", "write", "install", "check"])
    ap.add_argument("work", type=Path)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--only", help="comma-separated runs")
    ap.add_argument("--paper", type=Path)
    a = ap.parse_args()
    if a.mode == "compute":
        compute(a.work.resolve(), a.procs, a.only and a.only.split(","))
    elif a.mode == "install":
        install(a.work.resolve())
    else:
        {"write": write, "check": check}[a.mode](a.work.resolve(), a.paper.resolve())
