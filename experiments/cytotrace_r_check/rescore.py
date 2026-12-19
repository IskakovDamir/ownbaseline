#!/usr/bin/env python3
"""Part C of PLAN.md, first half: the R steps on all cells of the six data sets. No stage label is read.

  python3 rescore.py [--procs 4]

Three arms per data set: all cells at raw depth; the cells with at least 1,000 counts, at raw depth and drawn down to 1,000
(the stored draw of November). The cells are split into the chunks of the port. Finished arms are kept in
<scratch>/cytotrace_r_check and skipped by a rerun.
"""
import argparse, json, sys, time
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare import r_steps, without_spikes  # noqa: E402  (sets the import paths)

ORDER = ("GSE223922", "GSE223922b", "GSE169210", "GSE112294", "GSE106474", "GSE113074")


def port_chunks(n, size=1000, seed=42):
    return np.array_split(np.random.default_rng(seed).permutation(n), max(1, int(round(n / size))))


def main():
    import sprint12_common as c
    from controls import thin_counts
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    procs = ap.parse_args().procs
    if not json.loads((HERE / "results" / "compare.json").read_text())["transcription_faithful"]:
        raise SystemExit("the transcription does not return R's scores; nothing is rescored")
    out = c.scratch_root() / "cytotrace_r_check"
    out.mkdir(exist_ok=True)
    with get_context("spawn").Pool(procs) as pool:
        for geo in ORDER:
            todo = [a for a in ("all", "kept", "thinned") if not (out / f"{geo}_{a}.npz").exists()]
            if not todo:
                continue
            x, genes = c.counts(geo)
            genes = [str(g) for g in genes][:x.shape[1]]
            arms = {"all": (np.arange(x.shape[0]), x)}
            if todo != ["all"]:
                t0 = time.time()
                keep, xt = thin_counts(x, 1000, (4, c.sid_of(geo), 1000))
                was = np.load(c.sources(geo)["thinned"])
                assert np.array_equal(keep, was["keep_1000"]), f"{geo}: other cells than in November"
                assert np.array_equal(np.asarray((xt > 0).sum(1)).ravel(), was["genes_1000"]), f"{geo}: another draw than in November"
                print(geo, "the draw of November came back", len(keep), "cells", round(time.time() - t0), "s", flush=True)
                arms |= {"kept": (keep, x[keep]), "thinned": (keep, xt.astype(np.float32))}
                del xt
            del x
            for a in ("all", "kept", "thinned"):
                keep, m = arms.pop(a)
                if a not in todo:
                    continue
                t0 = time.time()
                m, kept = without_spikes(m, genes) if any("ERCC-" in g for g in genes) else (m, np.asarray(genes))
                s = r_steps(m, port_chunks(m.shape[0]), pool=pool)
                np.savez(out / f"{geo}_{a}.tmp.npz", keep=keep, cytotrace=s["score"], gcs=s["gcs"], signature=kept[s["top"]])
                (out / f"{geo}_{a}.tmp.npz").rename(out / f"{geo}_{a}.npz")
                print(geo, a, m.shape, round(time.time() - t0), "s", flush=True)
                del m


if __name__ == "__main__":
    main()
