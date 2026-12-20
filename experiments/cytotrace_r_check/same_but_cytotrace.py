#!/usr/bin/env python3
"""
After the blind files were made again: every array that does not rest on CytoTRACE is the one of before, bit by bit, and the
CytoTRACE arrays order the cells as rescore.py does. Stops at the first difference.

  python3 same_but_cytotrace.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import new_inputs  # noqa: E402  (sets the import paths)
import sprint12_common as c  # noqa: E402
from breadth_blind import SID, paths  # noqa: E402

PORT = ("cytotrace", "gcs", "ct_real", "a3")
SPEC, CHECK = c.scratch_root() / "specificity", c.scratch_root() / "cytotrace_r_check"


def pair(path):
    now, was = np.load(path), np.load(path.parent / new_inputs.OLD / path.name)
    if set(now.files) != set(was.files):
        raise SystemExit(f"{path}: other arrays than before: {set(now.files) ^ set(was.files)}")
    kept = [k for k in was.files if not k.startswith(PORT) or k == "a3_sets"]
    wrong = [k for k in kept if not np.array_equal(now[k], was[k], equal_nan=was[k].dtype.kind == "f")]
    if wrong:
        raise SystemExit(f"{path}: {wrong} changed")
    print(f"{path.parent.parent.name}/{path.name}: {len(kept)} arrays as before, {len(was.files) - len(kept)} of CytoTRACE")
    return now


def same_order(a, geo, arm, key):
    r = float(spearmanr(a, np.load(CHECK / f"{geo}_{arm}.npz")[key]).statistic)
    if r < 0.9999999:
        raise SystemExit(f"{geo} {arm} {key}: Spearman {r} with rescore.py")


def main():
    files = [SPEC / f"{g}_{k}.npz" for g in ("GSE106474", "GSE112294") for k in ("cytotrace_controls", "thinned", "window")]
    files += [SPEC / "GSE113074_thinned.npz", SPEC / "GSE117498h_depth2.npz", SPEC / "GSE125970_depth2.npz"]
    files += [paths(g)["blind"] / f"{k}.npz" for g in SID for k in ("scores", "thinned")]
    for f in files:
        z, geo = pair(f), f.name.split("_")[0] if f.parent == SPEC else f.parent.parent.name
        for k, (arm, key) in {"cytotrace_thinned": ("thinned", "cytotrace"), "gcs_thinned": ("thinned", "gcs"), "cytotrace_kept_raw": ("kept", "cytotrace"),
                              "gcs_kept_raw": ("kept", "gcs"), "cytotrace_v1": ("all", "cytotrace"), "cytotrace_gene_count_signature": ("all", "gcs"),
                              "ct_real_rerun": ("all", "cytotrace"), "gcs_rerun": ("all", "gcs")}.items():
            if k in z.files and geo in c.GEOS:
                same_order(z[k], geo, arm, key)
    for geo in c.SERIES:
        s = c.raw_scores(geo)
        same_order(s["CytoTRACE"], geo, "all", "cytotrace")
        same_order(s["GCS"], geo, "all", "gcs")
    print("every other array is the one of before; the CytoTRACE arrays have the order of rescore.py")


if __name__ == "__main__":
    main()
