#!/usr/bin/env python3
"""
score_chunk.py: one text chunk through CytoTRACE 2. Runs in ~/.ct2, started by cytotrace2_staged.py.

    ~/.ct2/bin/python score_chunk.py <counts.txt> <human|mouse> <out.npz> <work dir>

The settings are the plan's; one core and no plot are the only others. Both score columns are saved in
the order of the input cells, with what the plan records: matched model genes, counts that reach the
model, seconds, peak memory, warnings, library versions.
"""
import contextlib
import io
import json
import re
import resource
import sys
import time
import warnings
from importlib.metadata import version

import numpy as np

SETTINGS = {"seed": 14, "batch_size": 10_000, "smooth_batch_size": 1_000}


def main():
    text, species, out, work = sys.argv[1:]
    t0, log, reached = time.time(), io.StringIO(), []
    from cytotrace2_py.common import gen_utils
    from cytotrace2_py.cytotrace2_py import cytotrace2
    rank = gen_utils.scipy.stats.rankdata

    def watched(a, *args, **kw):            # the tool ranks minus the counts it has mapped to the model genes: read their sum there
        reached.append(-float(np.sum(a)))
        return rank(a, *args, **kw)
    gen_utils.scipy.stats.rankdata = watched
    with warnings.catch_warnings(record=True) as caught, contextlib.redirect_stdout(log):
        warnings.simplefilter("always")
        df = cytotrace2(text, species=species, max_cores=1, disable_parallelization=True, disable_plotting=True, output_dir=work, **SETTINGS)
    df = df.loc[[f"c{i}" for i in range(len(df))]]
    use = [resource.getrusage(w) for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    meta = {"matched_genes": int(re.search(r"(\d+) input genes are present in the model features", log.getvalue()).group(1)),
            "model_counts": reached[0], "seconds": round(time.time() - t0, 1), "cpu_seconds": round(sum(u.ru_utime + u.ru_stime for u in use), 1),
            "peak_gb": round(sum(u.ru_maxrss for u in use) / 1e9, 2),                  # bytes on macOS; own peak plus the largest worker's
            "warnings": sorted({" ".join(str(w.message).split())[:160] for w in caught if issubclass(w.category, UserWarning)}),
            "settings": SETTINGS, "versions": {p: version(p) for p in ("cytotrace2-py", "torch", "numpy", "pandas", "scipy", "scikit-learn")}}
    np.savez(out, score=df["CytoTRACE2_Score"].to_numpy(float), pre_knn=df["preKNN_CytoTRACE2_Score"].to_numpy(float), meta=json.dumps(meta))


if __name__ == "__main__":      # the tool starts worker processes that import this file
    main()
