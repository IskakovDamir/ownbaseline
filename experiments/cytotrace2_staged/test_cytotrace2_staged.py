#!/usr/bin/env python3
"""
test_cytotrace2_staged.py: the runner and both stages on cells that do not exist. No count matrix and no label is opened.

    python3 experiments/cytotrace2_staged/test_cytotrace2_staged.py [order rules rehearsal names timing:GSE169210 timing:GSE106474]

order      a stand-in scorer returns each cell's own total, which must come back in the input order
rules      C1 to C4 and the case of the paper, on made-up rows
rehearsal  both stages from start to end in a throwaway repository: made-up data sets, a stand-in for the
           tool that returns a planted score, every refusal of the lock
names      60 synthetic cells under the real gene names of every series, through the tool (about 5 minutes)
timing     300 and 600 synthetic cells through the tool: seconds, memory, the same scores twice (about 4 minutes each)

Without arguments: order, rules, rehearsal.
"""
import gzip
import io
import json
import shutil
import subprocess
import sys
import tarfile
import tempfile
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import cytotrace2_staged as M  # (before numpy: one BLAS thread)
import numpy as np
import pandas as pd
import scipy.sparse as sp

c = M.c
TMP = c.scratch_root() / "sprint12" / "cytotrace2_staged_test"


def cells(n, n_genes, seed=0):
    """Poisson counts, two kinds of cell, about 2,500 detected genes a cell."""
    rng = np.random.default_rng(seed)
    mean = rng.lognormal(-2.5, 1.8, (2, n_genes))
    return sp.csr_matrix(np.vstack([rng.poisson(mean[i % 2] * 5000 / mean[i % 2].sum()) for i in range(n)]))


def fresh(name):
    shutil.rmtree(TMP / name, ignore_errors=True)
    return TMP / name


def stops(text, f, *a, kind=SystemExit, **kw):
    try:
        f(*a, **kw)
    except kind as e:
        assert text in str(e), e
    else:
        raise AssertionError(f"no stop: {text}")


def order():
    def total(text, species, out, work):
        d = pd.read_csv(text, sep="\t", index_col=0)
        assert d.index.is_unique
        np.savez(out, score=d.sum().to_numpy(float), pre_knn=(d > 0).sum().to_numpy(float), meta=json.dumps(
            {"matched_genes": 1, "model_counts": float(d.to_numpy().sum()), "seconds": 0, "peak_gb": 0, "warnings": [], "settings": {}, "versions": {}}))
    x, names = cells(260, 400), [f"G{i % 390}" for i in range(400)]            # ten names come twice: the first column counts
    args = ("order", x, names, "human", (98,), fresh("order"), "code")
    for _ in range(2):                                                         # the second pass reads the kept chunks
        out, fact = M.score_cells(*args, procs=2, size=100, scorer=total)
        assert np.array_equal(out["score"], np.asarray(x[:, :390].sum(axis=1)).ravel())
        assert fact["chunks"] == [87, 87, 86] and fact["symbols_dropped"] == 10
        assert np.isclose(fact["share_of_counts_reaching_the_model"], x[:, :390].sum() / x.sum())
    assert not list((TMP / "order").glob("*.txt")), "text chunks are left behind"
    stops("other code", M.score_cells, *args[:-1], "new code", size=100, scorer=total)
    run = SimpleNamespace(own={c.key_of(M.HERE / f): f for f in ("cytotrace2_staged.py", "score_chunk.py")}, extra=[M.HERE / "score_chunk.py"])
    more, renamed = x.copy(), ["other", *names[1:]]
    more.data[0] += 1
    assert M.score_tag(run, x, names) == M.score_tag(run, x.copy(), names)
    assert len({M.score_tag(run, *a) for a in ((x, names), (more, names), (x[::-1], names), (x, renamed))}) == 4
    past = datetime.now(M.DEADLINE.tzinfo) - timedelta(seconds=1)
    stops("late", M.score_cells, "late", *args[1:5], fresh("late"), scorer=total, deadline=past, kind=c.OutOfTime)
    sizes = {n: [len(t) for t in np.array_split(np.arange(n), round(n / M.CHUNK))] for n in (33700, 39505, 36749, 40108, 127607)}
    print("chunks:", {n: f"{len(s)} of {min(s)} to {max(s)}" for n, s in sizes.items()})


def rules():
    def d(rho, floor, joint, trend, label=None):
        return {"void": None, "score": {"spearman_with_stage": rho, "conditional_skill": 0.2, "permutation_floor": 0.1, "clears_floor": floor,
                                        "joint": {"exceeds": joint, "label": label}, "trend": {"supported": trend}}}
    verdicts = lambda x: "".join(p["verdict"][0] for p in M.predictions(x))  # noqa: E731
    case = lambda x: M.paper_case(M.predictions(x))  # noqa: E731
    assert verdicts(d(-0.1, True, True, True)) == "hhhh" and "supported over" in case(d(-0.1, True, True, True))
    assert verdicts(d(-0.09, False, False, False)) == "ffff" and case(d(-0.3, True, False, True)).startswith("C3 fails")
    assert "not established" in case(d(-0.3, True, True, False)) and "no claim" in case(d(0.3, True, True, True))
    weak, against = "by less than the registered 0.1; no claim", "against its authors' direction; no claim"
    for rho, text, other in ((-0.0999, weak, against), (-0.05, weak, against), (0.0, against, weak), (0.05, against, weak), (0.3, against, weak)):
        assert text in case(d(rho, True, True, True)) and other not in case(d(rho, True, True, True)), rho
    for rho, joint in ((-0.3, True), (-0.3, False), (-0.05, True), (0.3, True)):
        assert "at the boundary" not in case(d(rho, True, joint, True))
        assert "no sentence in the abstract" in case(d(rho, True, joint, True, "at the boundary"))
    assert verdicts({"void": "late"}) == "vvvv" and "void" in case({"void": "late"})


STAND_IN = """import json, sys
import numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\\t", index_col=0)
v = d.loc[[g for g in d.index if g.upper() == "GENE0"]].iloc[0].to_numpy(float)
np.savez(sys.argv[3], score=v, pre_knn=v, meta=json.dumps({"matched_genes": 8000, "model_counts": float(v.sum()), "seconds": 0, "peak_gb": 0,
                                                           "warnings": [], "settings": {}, "versions": {}}))
"""


def made_up_series(repo, geo, n=1200, genes=300):
    """The files November left for one series, in the same layout. GENE0 carries a score that falls with a random stage."""
    rng = np.random.default_rng(M.ORDER.index(geo))
    unit = rng.integers(0, 24, n)
    stage = rng.permutation(np.arange(24) % 12)[unit]
    x = cells(n, genes, M.ORDER.index(geo)).tolil()
    x[:, 0] = (100 - 5 * stage + rng.integers(0, 10, n))[:, None]
    x = x.tocsr().astype(np.int32)
    gc = np.diff(x.indptr).astype(float)
    prim = {"gene_count": gc, "pcc_string_v12": rng.random(n), "shannon_H": rng.random(n), "log10_lib": np.log10(np.asarray(x.sum(axis=1)).ravel())}
    sets = rng.random((n, 1000)).astype(np.float32)
    results, kind = repo / "experiments" / "specificity" / "results", "breadth" if geo in c.SID else "specificity"
    results.mkdir(exist_ok=True)
    np.savez(results / f"{kind}_{geo}_control_values.npz", **{f"full|a1_g200|{q}": np.zeros(1000) for q in ("detected_genes", "joint")})
    if geo in c.SID:
        run = repo / "data" / "runs" / "breadth" / geo
        prep = run / "root" / "track2" / "data" / "prepared"
        for d in (prep, run / "blind", run / "labels", run / "raw"):
            d.mkdir(parents=True)
        sp.save_npz(prep / "X_cells_genes.npz", x)
        (prep / "genes.txt").write_text("\n".join(sorted(f"GENE{j}" for j in range(genes))))     # GENE0 sorts first
        np.savez(prep / "primitives.npz", **prim)
        np.savez(run / "blind" / "signatures.npz", a1_g200=sets)
        pd.DataFrame({"cell_id": range(n), "sample": [f"u{u}" for u in unit], "batch": unit % 2, "ordinal": stage}).to_csv(
            run / "labels" / "labels.tsv", sep="\t", index=False)
        table = gzip.compress(("w1\n" + "".join(f"Gene{j};Other{j}\t0\n" for j in range(genes))).encode())
        with tarfile.open(run / "raw" / f"{geo}_RAW.tar", "w") as tf:
            info = tarfile.TarInfo("plate.txt.gz")
            info.size = len(table)
            tf.addfile(info, io.BytesIO(table))
        files = (run / "blind" / "signatures.npz", prep / "primitives.npz", run / "labels" / "labels.tsv")
        return {f"{geo}/{f.name}": {"sha256": c.sha256(f)} for f in files}, ""
    folder, work = repo / "data" / "deposit" / "ownbaseline-data-v2" / "datasets" / geo, repo / "data" / "scratch" / "specificity"
    folder.mkdir(parents=True)
    work.mkdir(parents=True, exist_ok=True)
    sp.save_npz(work / f"{geo}_counts_csr.npz", x.astype(np.float32))
    np.savez(work / f"{geo}_signatures.npz", a1_g200=sets)
    with gzip.open(folder / "features.tsv.gz", "wt") as fh:
        fh.write("\n".join(f"gene{j}" for j in range(genes)))
    pd.DataFrame({"barcode": [f"ZF_s_DS{u % 2}u{u}_{i}" for i, u in enumerate(unit)], "sample": unit, "ordinal": stage, "detected_genes": gc,
                  "pcc_x_degree": prim["pcc_string_v12"], "shannon_entropy": prim["shannon_H"], "log10_library_size": prim["log10_lib"]}
                 ).to_csv(folder / "cells.csv.gz", index=False)
    return ({f"{geo}_signatures.npz": {"sha256": c.sha256(work / f"{geo}_signatures.npz")}},
            f"{c.sha256(folder / 'cells.csv.gz')}  datasets/{geo}/cells.csv.gz\n")


def rehearsal():
    with tempfile.TemporaryDirectory() as tmp:
        repo = Path(tmp).resolve() / "repo"
        exp = repo / "experiments"
        here, november, deposit = exp / "cytotrace2_staged", exp / "specificity", repo / "data" / "deposit" / "ownbaseline-data-v2"
        keep = shutil.ignore_patterns("results", "__pycache__", "blind_manifest*")
        for d in ("experiments/cytotrace2_staged", "experiments/specificity", "own_baseline"):
            shutil.copytree(c.REPO / d, repo / d, ignore=keep)
        (repo / "scores").mkdir()
        for f in ("experiments/sprint12_common.py", "experiments/sprint12_queue.sh", f"experiments/{c.RULES}", "scores/cytotrace_full.py"):
            shutil.copy(c.REPO / f, repo / f)
        (repo / ".gitignore").write_text("data/\n**/results/\n__pycache__/\n*.npz\n")
        made = {g: made_up_series(repo, g) for g in M.ORDER}
        for f, geos in (("blind_manifest.json", c.SERIES), ("blind_manifest_breadth.json", c.SID), ("blind_manifest_depth_2.json", ()), ("blind_manifest_depth_3.json", ())):
            (november / f).write_text(json.dumps({k: v for g in geos if g in made for k, v in made[g][0].items()}))
        (deposit / "SHA256SUMS").write_text("".join(s for _, s in made.values()))
        (deposit / "scaffold").mkdir()
        with gzip.open(deposit / "scaffold" / "string_v12_human_thr700_lcc_degree.tsv.gz", "wt") as fh:
            fh.write("gene\tdegree\n" + "".join(f"GENE{j}\t{j + 1}\n" for j in range(300)))
        (here / "score_chunk.py").write_text(STAND_IN)
        plan, result, manifest = here / "PREREG_cytotrace2_staged.md", here / "results" / "cytotrace2_staged.json", here / "blind_manifest.json"
        head = plan.read_text().split("Ratified by the author: ")[0] + "Ratified by the author: "
        git = lambda *a: subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t", *a], check=True, capture_output=True)  # noqa: E731
        commit = lambda: (git("add", "-A"), git("commit", "-m", "t"))  # noqa: E731

        def run(*a, refuses=None):
            r = subprocess.run([sys.executable, "-B", str(here / "cytotrace2_staged.py"), *a], capture_output=True, text=True)
            if (r.returncode != 0) != (refuses is not None) or refuses and refuses not in r.stderr:
                raise AssertionError(f"{a}, expected refusal: {refuses}\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
            print(f"  {' '.join(a)}: " + (f"refused, {refuses}" if refuses else r.stdout.strip().splitlines()[-1].replace(str(repo), "")[:150]), flush=True)
            return r.stdout
        git("init")
        plan.write_text(head + "PENDING\n")
        commit()
        run("blind", refuses="no ratification time")
        plan.write_text(head + "2026-12-19 02:02 Almaty time\n")
        run("blind", refuses="uncommitted changes")
        commit()
        run("analyse", refuses="blind_manifest.json does not exist")
        run("blind", "--procs", "2")
        run("blind", refuses="exists and is not overwritten")
        run("analyse", refuses="commit these first")                            # the manifest is not committed yet
        commit()
        queue = subprocess.run([exp / "sprint12_queue.sh", "cytotrace2_staged:blind:3"], capture_output=True, text=True)   # skips a finished stage
        assert queue.returncode == 0 and "skipped" in queue.stdout, queue.stdout + queue.stderr
        sig = repo / "data" / "scratch" / "specificity" / "GSE106474_signatures.npz"
        original = sig.read_bytes()
        sig.write_bytes(original + b"x")
        run("analyse", refuses="is not the file hashed")
        sig.write_bytes(original)
        out = run("analyse", "--procs", "2")
        doc = json.loads(result.read_text())
        assert [p["verdict"] for p in doc["predictions"]] == ["held"] * 4 and doc["for_the_paper"].startswith("C1 and C3 hold"), out
        sets = doc["data_sets"]
        assert all(d["blind"]["below_9000"] and d["score"]["joint"]["label"] is None and d["score"]["direction"]["an_exceedance_is_support"] for d in sets.values())
        assert sets["GSE113074"]["score"]["trend"] is None and sets["GSE106474"]["score"]["trend"]["batches"] == 2
        assert np.load(result.with_name("cytotrace2_staged_values.npz"))["GSE169210|joint"].shape == (1000,)
        run("analyse", refuses="exists and is not overwritten")
        result.unlink()
        manifest.unlink()
        run("blind", "--series", "GSE169210,GSE10647", refuses="not a data set of this plan: 'GSE10647'")
        tool, shared, work = here / "score_chunk.py", exp / "sprint12_common.py", repo / "data" / "scratch" / "sprint12" / "cytotrace2_staged"
        scored, chunk = work / "GSE106474_scores.npz", work / "GSE106474" / "chunk_000.npz"
        before = scored.read_bytes(), chunk.stat().st_mtime_ns
        tool.write_text(STAND_IN + "# changed\n")
        commit()
        run("blind", "--series", "GSE106474", refuses="was written by other code")
        tool.write_text(STAND_IN)
        shared.write_text(shared.read_text() + "# changed\n")                   # a commit to the shared module voids no score
        commit()
        run("blind", "--series", "GSE106474")                                   # the mouse series left out: its row and its verdicts are void
        assert scored.read_bytes() == before[0]
        manifest.unlink()
        scored.unlink()                                                         # as if stopped before the series was whole: the chunk stays
        run("blind", "--series", "GSE106474")
        assert scored.is_file() and chunk.stat().st_mtime_ns == before[1]
        doc = json.loads(manifest.read_text())
        assert doc["code"] != str(np.load(scored)["code"]) and doc["checks"]["GSE106474"]["finished_at_commit"] == doc["locked"]["head"]
        commit()
        run("analyse", "--procs", "2")
        doc = json.loads(result.read_text())
        assert doc["tally"] == {"held": 0, "failed": 0, "void": 4} and "left out" in doc["data_sets"]["GSE112294"]["void"] and not doc["data_sets"]["GSE106474"]["void"]
        result.unlink()
        with open(november / "stats.py", "a") as fh:
            fh.write("# changed\n")
        run("analyse", refuses="uncommitted changes")


def genes_of(geo):
    return (c.paths(geo)["prep"] / "genes.txt").read_text().split("\n") if geo in c.SID else c.load_genes(geo)


def names():
    for geo in M.ORDER:
        species, sym = M.symbols(geo, genes_of(geo))
        _, fact = M.score_cells(geo, cells(60, len(sym)), sym, species, (98,), fresh(geo))
        print(geo, species, f"{len(sym)} columns, {fact['symbols_dropped']} dropped, {fact['matched_genes']} model genes "
              f"({fact['share_of_model_genes']:.1%}), made-up counts reaching the model {fact['share_of_counts_reaching_the_model']:.1%}")
        if geo == M.MOUSE:
            print(f"  {sum(s.upper() == g for s, g in zip(sym, genes_of(geo)))} of {len(sym)} columns have their original-case symbol, "
                  f"{len(set(sym) & M.model_genes())} of them model genes before the tool's alias list")


def timing(geo):
    species, sym = M.symbols(geo, genes_of(geo))
    kept = [M.score_cells(f"{species} {n}", cells(n, len(sym)), sym, species, (98,), fresh(f"{geo}_{n}{t}")) for n, t in ((300, "a"), (600, "a"), (600, "b"))]
    print(json.dumps([{k: f[k] for k in ("chunks", "tool_seconds", "peak_gb", "warnings")} for _, f in kept]))
    assert all(np.array_equal(kept[1][0][k], kept[2][0][k]) for k in ("score", "pre_knn")), "two runs differ"


if __name__ == "__main__":
    TMP.mkdir(parents=True, exist_ok=True)
    for what in sys.argv[1:] or ("order", "rules", "rehearsal"):
        name, _, geo = what.partition(":")
        globals()[name](*filter(None, [geo]))
        print("ok", what, flush=True)
    shutil.rmtree(TMP, ignore_errors=True)
