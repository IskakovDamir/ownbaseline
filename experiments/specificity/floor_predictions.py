#!/usr/bin/env python3
"""
floor_predictions.py: the outcomes of predictions F1 and F2 of PREREG_breadth_3.md.

    python3 experiments/specificity/floor_predictions.py

Reads results/floor_extended.json and writes results/predictions_breadth_3.json in the form of
predictions_breadth.json. Computes no share and no interval; it compares the recorded ones with one half.

F2 has two clauses, and the plan's last sentence, "Fails if a share is on the other side", speaks of
shares only. A prediction is scored here as held when every clause of it is true, which is the reading
Appendix K reports. The outcome of each clause is written beside it.
"""
import json
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "results"
NAMES = {"detected_genes": "gene count", "shannon_entropy": "Shannon entropy", "log10_library_size": "log library size",
         "pcc_x_degree": "PCC(x, degree)"}
DATA_SETS = ("GSE106474", "GSE112294", "GSE169210", "GSE223922", "GSE223922b")
F2_SHARES, F2_INTERVALS = DATA_SETS[:3], DATA_SETS[3:]


def seen(entry):
    lo, hi = entry["wilson95"]
    return f"{100 * entry['share']:.1f}% ({100 * lo:.1f} to {100 * hi:.1f})"


def outcomes(d):
    if set(d) != set(DATA_SETS):
        raise SystemExit(f"floor_extended.json holds {sorted(d)}, the plan names {sorted(DATA_SETS)}")
    f1 = {g: {q: d[g][q]["share"] > 0.5 for q in ("detected_genes", "shannon_entropy", "log10_library_size")} for g in DATA_SETS}
    shares = all(d[g]["pcc_x_degree"]["share"] > 0.5 for g in F2_SHARES)
    intervals = all(d[g]["pcc_x_degree"]["wilson95"][0] <= 0.5 <= d[g]["pcc_x_degree"]["wilson95"][1] for g in F2_INTERVALS)
    word = lambda ok: "held" if ok else "failed"  # noqa: E731
    return [
        {"id": "F1",
         "prediction": "the share of the first 200 random gene sets above the permutation floor is above one half on gene count, "
                       "Shannon entropy and library size, on each of the five data sets",
         "outcome": word(all(ok for by in f1.values() for ok in by.values())),
         "observed": "; ".join(f"{g} " + ", ".join(f"{NAMES[q]} {seen(d[g][q])}" for q in f1[g]) for g in DATA_SETS)},
        {"id": "F2",
         "prediction": "on PCC(x, degree) the share is above one half on GSE106474, GSE112294 and GSE169210, and its Wilson 95% "
                       "interval includes one half on both draws of GSE223922",
         "outcome": word(shares and intervals),
         "clauses": {"shares above one half": word(shares), "intervals include one half": word(intervals)},
         "observed": "; ".join(f"{g} {seen(d[g]['pcc_x_degree'])}" for g in DATA_SETS)},
    ]


def main():
    out = outcomes(json.loads((RESULTS / "floor_extended.json").read_text()))
    (RESULTS / "predictions_breadth_3.json").write_text(json.dumps(out, indent=1) + "\n")
    for r in out:
        print(r["id"], r["outcome"], r.get("clauses", ""), r["observed"])


if __name__ == "__main__":
    main()
