#!/usr/bin/env python3
"""
make_figure_breadth.py: fig_five_series.pdf, the five embryo time series in one figure.

    python3 experiments/specificity/make_figure_breadth.py --out <dir>

(a) The conditional skill of 1,000 random 200-gene sets after four primitives are removed, per
    series, with the scores of the audit on the same cells. (b) CytoTRACE's Spearman correlation
    with stage at raw depth and with every cell drawn down to 1,000 counts.
Reads only result files, under results/ and, for Xenopus at 1,000 counts in (b), under
../equal_depth_controls/results/; computes nothing new. The per-set control values
(results/*_control_values.npz) are git-ignored and have to be in place.
Drawn at 6.50 in, the width it is printed at, so a font size here is the size on the page.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42     # embed TrueType, not Type 3, for arXiv
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
import numpy as np

R = Path(__file__).resolve().parent / "results"
EQUAL_DEPTH = R.parents[1] / "equal_depth_controls" / "results" / "equal_depth_controls.json"
SERIES = [("GSE106474", "specificity", "zebrafish\n3 to 12 h"), ("GSE112294", "specificity", "zebrafish\n4 to 24 h"),
          ("GSE113074", "specificity", "Xenopus\nten stages"), ("GSE223922", "breadth", "zebrafish\n14 to 120 h"),
          ("GSE169210", "breadth", "mouse\nE6.5 to E8.1")]
SCORES = [("CytoTRACE", "#1a7f37", "o"), ("SR", "#0969da", "s"), ("CCAT", "#bc4c00", "^"), ("MCE", "#8250df", "D")]
LABEL = {"SR": "signalling entropy (SR)"}
PT = 6.8


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.5, 2.75), gridspec_kw={"width_ratios": [2.1, 1]})
    for i, (geo, kind, name) in enumerate(SERIES):
        d = json.loads((R / f"{kind}_{geo}.json").read_text())
        ctl = np.load(R / f"{kind}_{geo}_control_values.npz")["full|a1_g200|joint"]
        v = ax.violinplot(ctl, positions=[i], widths=0.8, showextrema=False)
        for b in v["bodies"]:
            b.set_facecolor("#b8bcc2"); b.set_edgecolor("none"); b.set_alpha(0.9)
        q = np.quantile(ctl, 0.975)
        ax.plot([i - 0.4, i + 0.4], [q, q], color="#24292f", lw=1.1, ls=(0, (3, 2)))
        for j, (s, col, mk) in enumerate(SCORES):
            if s in d["rows"]:
                ax.scatter(i - 0.27 + 0.18 * j, d["rows"][s]["conditional_skill_joint"], color=col, marker=mk, s=17, zorder=3,
                           edgecolor="white", linewidth=0.4, label=LABEL.get(s, s) if i == 0 else None)
        dp = d["depth"]
        raw = dp.get("spearman_cytotrace_with_stage", d["rows"]["CytoTRACE"]["spearman_with_stage"])
        thin = dp["thinned"].get("1000", {}).get("spearman_cytotrace_with_stage")
        if thin is None:                     # Xenopus: rerun in December, over the cells that reach 1,000 counts
            thin = json.loads(EQUAL_DEPTH.read_text())["data_sets"][geo]["thinned"]["rows"]["CytoTRACE"]["spearman_with_stage"]
        bx.scatter(raw, i, facecolor="white", edgecolor="#1a7f37", s=34, linewidth=0.9, zorder=3, label="raw depth" if i == 0 else None)
        if thin is not None:
            if abs(thin - raw) > 0.1:        # closer than that the two marks touch and leave no room for an arrow
                bx.annotate("", xy=(thin, i), xytext=(raw, i), arrowprops=dict(arrowstyle="-|>", color="#57606a", lw=0.8, mutation_scale=7, shrinkA=3, shrinkB=2))
            bx.scatter(thin, i, color="#1a7f37", s=15, linewidth=0, zorder=3, label="1,000 counts per cell" if i == 0 else None)
    ax.axhline(0, color="#57606a", lw=0.6)
    ax.set_xticks(range(len(SERIES))); ax.set_xticklabels([n for _, _, n in SERIES], fontsize=PT)
    ax.set_ylabel("conditional skill,\nfour primitives removed", fontsize=PT + 0.2)
    ax.set_title("(a) scores against 1,000 random 200-gene sets", fontsize=PT + 0.7, loc="left")
    ax.plot([], [], color="#24292f", lw=1.1, ls=(0, (3, 2)), label="random sets, 97.5th percentile")
    ax.set_ylim(-0.3, 0.47); ax.set_yticks(np.arange(-3, 5) / 10)
    ax.legend(fontsize=PT, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.46, -0.19), columnspacing=1.2, handletextpad=0.3)
    bx.axvline(0, color="#57606a", lw=0.6)
    bx.set_yticks(range(len(SERIES))); bx.set_yticklabels([n for _, _, n in SERIES], fontsize=PT)
    bx.invert_yaxis(); bx.set_xlim(-1.05, 1.05)
    bx.set_xlabel("CytoTRACE, Spearman\ncorrelation with stage", fontsize=PT + 0.2)
    bx.set_title("(b) direction and counts per cell", fontsize=PT + 0.7, loc="left", x=-0.42)
    bx.legend(fontsize=PT, frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.33, -0.255), columnspacing=1.0, handletextpad=0.2)
    for x in (ax, bx):
        x.spines[["top", "right"]].set_visible(False); x.tick_params(labelsize=PT)
    fig.subplots_adjust(left=0.1, right=0.985, top=0.92, bottom=0.275, wspace=0.34)
    fig.savefig(Path(a.out) / "fig_five_series.pdf")


if __name__ == "__main__":
    main()
