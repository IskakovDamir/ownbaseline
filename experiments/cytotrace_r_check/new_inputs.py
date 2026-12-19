#!/usr/bin/env python3
"""
The stored CytoTRACE scores, computed again by the steps of the R function.

  python3 new_inputs.py deposit --procs 4     the score tables of GSE106474, GSE112294 and GSE113074 in the second version of the data deposit
  python3 new_inputs.py blood                 the gene-count signature in the two tables of the sorted blood atlas, names merged (GSE117498h) and not
  python3 new_inputs.py runs                  the same scores as data/runs/<run>/results/cytotrace_scores.npz, which older scripts read
  python3 new_inputs.py archive               move the label-blind files that rest on the earlier port to <folder>/port_until_2026_12_20

The first version of the deposit is not touched. Every column but the two of CytoTRACE is copied as text.
"""
import argparse, csv, gzip, hashlib, io, sys, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO), str(REPO / "experiments"), str(REPO / "experiments" / "specificity"), str(REPO / "scores")]

TABLES = {"GSE106474": "GSE106474_scores.csv.gz", "GSE112294": "GSE112294_scores.csv.gz", "GSE113074": "GSE113074_audit_scores.csv.gz"}
RUNS = {"GSE106474": "track2/results", "GSE112294": "wagner2018/root/track2/results", "GSE113074": "fix3/results"}
OLD = "port_until_2026_12_20"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record_sums(root, changed):
    sums = root / "SHA256SUMS"
    lines = [f"{changed.get(n, s)}  {n}" for s, n in (line.split(maxsplit=1) for line in sums.read_text().splitlines())]
    assert all(any(line.endswith("  " + n) for line in lines) for n in changed)
    sums.write_text("\n".join(lines) + "\n")


def deposit(procs):
    from cytotrace_full import cytotrace_v1
    from own_baseline.paths import deposit_root
    import sprint12_common as c
    root = deposit_root()
    if root.name != "ownbaseline-data-v2":
        raise SystemExit(f"{root} is not the second version; set OWNBASELINE_DEPOSIT")
    changed = {}
    for geo, name in TABLES.items():
        t0, path = time.time(), root / "scores" / name
        x, genes = c.counts(geo)
        genes = [str(g) for g in genes][:x.shape[1]]
        r = cytotrace_v1(x, genes, procs, tag=geo)
        np.savez(c.scratch_root() / "cytotrace_r_check" / f"{geo}_stored.npz", **r)
        with gzip.open(path, "rt", newline="") as fh:
            head, *rows = csv.reader(fh)
        new = {"cytotrace_v1": r["ct_v1"], "cytotrace_gene_count_signature": r["gcs"]}
        assert len(rows) == x.shape[0] and [int(v[0]) for v in rows] == list(range(len(rows)))
        for col, v in new.items():
            i = head.index(col)
            for row, value in zip(rows, v.tolist()):
                row[i] = repr(value)
        text = io.StringIO()
        csv.writer(text, lineterminator="\n").writerows([head, *rows])
        path.write_bytes(gzip.compress(text.getvalue().encode(), mtime=0))
        changed[f"scores/{name}"] = sha256(path)
        if geo == "GSE106474":
            f = root / "scores" / "GSE106474_cytotrace_gcs_genes.txt"
            f.write_text("\n".join(genes[j] for j in r["gcs_top_gene_idx"]) + "\n")
            changed[f"scores/{f.name}"] = sha256(f)
        print(geo, x.shape, round(time.time() - t0), "s", flush=True)
    record_sums(root, changed)


def blood(_):
    """Every cell of the atlas at raw depth, as in the first version. The signature is all that the paper reads of CytoTRACE there."""
    import common
    from cytotrace_full import census, gene_count_signature
    from own_baseline.paths import deposit_root
    root, changed = deposit_root(), {}
    if root.name != "ownbaseline-data-v2":
        raise SystemExit(f"{root} is not the second version; set OWNBASELINE_DEPOSIT")
    for geo in ("GSE117498h", "GSE117498"):
        path = root / "scores" / f"{geo}_sorted_atlas_section2_scores.csv.gz"
        x, genes = common.load_matrix(geo).tocsr(), [str(g) for g in common.load_genes(geo)]
        a, expressed = census(x, genes)
        gcs, _genes = gene_count_signature(a, expressed)
        with gzip.open(path, "rt", newline="") as fh:
            head, *rows = csv.reader(fh)
        i, n = head.index("cytotrace_gene_count_signature"), head.index("gene_count_primitive")
        assert np.array_equal(np.asarray((x > 0).sum(axis=1)).ravel(), np.array([float(r[n]) for r in rows])), f"{geo}: other cells"
        for row, value in zip(rows, gcs.tolist()):
            row[i] = repr(value)
        text = io.StringIO()
        csv.writer(text, lineterminator="\n").writerows([head, *rows])
        path.write_bytes(gzip.compress(text.getvalue().encode(), mtime=0))
        changed[f"scores/{path.name}"] = sha256(path)
        print(geo, x.shape, flush=True)
    record_sums(root, changed)


def runs(_):
    import sprint12_common as c
    from own_baseline.paths import data_root
    for geo, folder in RUNS.items():
        path = data_root() / folder / "cytotrace_scores.npz"
        keep = path.with_name(f"cytotrace_scores.{OLD}.npz")
        if not keep.exists():
            path.rename(keep)
        np.savez(path, **np.load(c.scratch_root() / "cytotrace_r_check" / f"{geo}_stored.npz"))
        print(path, sha256(path)[:12])


def archive(_):
    import sprint12_common as c
    from breadth_blind import SID, paths
    spec = c.scratch_root() / "specificity"
    files = [spec / f"{g}_{k}.npz" for g in ("GSE106474", "GSE112294") for k in ("cytotrace_controls", "thinned", "window")]
    files += [spec / "GSE113074_thinned.npz", spec / "GSE117498h_depth2.npz", spec / "GSE125970_depth2.npz"]
    files += [paths(g)["blind"] / f"{k}.npz" for g in SID for k in ("scores", "thinned")]
    files += sorted((c.scratch_root() / "sprint12" / "equal_depth_controls").glob("GSE*.npz")) + sorted((c.scratch_root() / "sprint12" / "matched_controls").glob("GSE*.npz"))
    for f in files:
        to = f.parent / OLD / f.name
        if f.exists() and not to.exists():
            to.parent.mkdir(exist_ok=True)
            f.rename(to)
            print("moved", f.name, "to", to.parent)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["deposit", "blood", "runs", "archive"])
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    {"deposit": deposit, "blood": blood, "runs": runs, "archive": archive}[a.what](a.procs)
