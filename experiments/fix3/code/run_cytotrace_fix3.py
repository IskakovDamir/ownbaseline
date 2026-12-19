"""
CytoTRACE v1 on GSE113074 (Xenopus).

CytoTRACE's declared primitive is the gene count. The score is computed by scores/cytotrace_full.py, which repeats the steps of
the authors' R function (experiments/cytotrace_r_check). Until 20 December 2026 this script ran the earlier port, which is kept in
experiments/cytotrace_v1/cytotrace_full.py.

Output: fix3/results/cytotrace_scores.npz  (ct_v1, gcs, gene_counts, gcs_top_gene_idx)
"""
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.stats import spearmanr

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "own_baseline" / "paths.py").is_file())))
from own_baseline.paths import data_root, repo_root  # noqa: E402

sys.path.insert(0, str(repo_root() / "scores"))
from cytotrace_full import cytotrace_v1  # noqa: E402

PREP, OUT = data_root() / "fix3/data/prepared", data_root() / "fix3/results/cytotrace_scores.npz"


def main():
    t0 = time.time()
    x = sp.load_npz(PREP / "X_cells_genes.npz").tocsr()
    genes = (PREP / "genes.txt").read_text().split("\n")[:x.shape[1]]
    r = cytotrace_v1(x, genes, procs=4)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez(OUT, **r)
    p = np.load(PREP / "primitives.npz")
    print(f"{x.shape[0]} cells x {x.shape[1]} genes; Spearman with stage {spearmanr(r['ct_v1'], p['rank_ordinal']).statistic:+.4f}, "
          f"with the gene count {spearmanr(r['ct_v1'], r['gene_counts']).statistic:+.4f}; {time.time() - t0:.0f} s; wrote {OUT}")


if __name__ == "__main__":
    main()
