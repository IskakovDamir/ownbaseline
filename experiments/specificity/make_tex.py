#!/usr/bin/env python3
"""
make_tex.py: the scorecard, the LaTeX tables and the number macros of the revised paper.

    python3 experiments/specificity/make_tex.py --out <manuscript folder>

Reads results/specificity_<series>.json (this plan), experiments/conditional_null/results/
conditional_null.json (the permutation floors, the authors' reading and the within-batch rows
of the earlier plan), results/calibration_*.json and the shipped floor table. Writes

    <out>/generated_tables.tex     the tables of the new appendix and the main-text scorecard
    <out>/generated_numbers.tex    one macro per number quoted in the text
    results/SCORECARD.md           the scorecard as markdown
    results/numbers.json           the numbers of 22 November 2026, keyed as the macros are
    results/numbers_registry.json  the numbers of the registry below, each with the files it was read from

No number is typed in: each one is read from a results file and formatted here.

Adding a results file
---------------------
tables() and numbers() write the output of 22 November 2026 and stay as they are: their text is the first
part of each generated file, byte for byte. Everything later goes through the registry. One results file,
one function, placed beside the others under "the registry":

    @results("equal_depth_controls.json")
    def equal_depth_controls():
        for g, tag in TAGS.items():
            yield f"eqd{tag}Share", lambda d: pc(d[g]["share"])

The function yields pairs of a macro name and a callable. The callable receives the parsed file, or several
in the order they were named, and returns the LaTeX text. It is called before the generator moves on, so it
may use the loop variables; do not collect the pairs in a list first. The loops must not read the file, so
that the names are known without it. Digits in a name are spelled out, since a macro name is letters only.
@results(..., into="tables") puts the text in generated_tables.tex, and read= replaces the JSON parser.

A named file that does not exist leaves its macros defined, with a LaTeX error as their body: a build that
uses one stops at "Macro <name> needs results/<file>", and a build that uses none is not affected. The
script lists such files on stderr. It stops if a file is a dry run or if two macros share a name.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
from own_baseline.floors import floor as grid_floor  # noqa: E402

SERIES = ("GSE106474", "GSE112294", "GSE113074")
ORDER = ("CytoTRACE", "SR", "ORIGINS", "NCG", "dpath", "StemFinder", "SLICE", "CCAT", "MCE")
PRIM = {"detected_genes": "gene count", "pcc_x_degree": "PCC", "shannon_entropy": "Shannon", "stemfinder_cell_cycle_score": "cell cycle"}
LETTERS = {"GSE106474": "F", "GSE112294": "W", "GSE113074": "X"}
TAGS = {**LETTERS, "GSE223922": "Sur", "GSE223922b": "Surb", "GSE169210": "Mou"}
COVARIATES = {"detected_genes": "Gc", "pcc_x_degree": "Pcc", "shannon_entropy": "Sh", "log10_library_size": "Lib"}


def sgn(x, d=3):
    return f"$-${abs(x):.{d}f}" if x < 0 else f"+{x:.{d}f}"


def txt(x, d=3):
    """A value for running text: a minus sign when negative, no plus sign."""
    return f"$-${abs(x):.{d}f}" if x < 0 else f"{x:.{d}f}"


def pc(x, d=1):
    return "--" if x is None else f"{100 * x:.{d}f}"


def yes(b):
    return "yes" if b else "no"


def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    adj, running = [0.0] * len(ps), 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(ps) - rank) * ps[i]))
        adj[i] = running
    return adj


def pval(p):
    return "$<$0.0001" if p < 0.0001 else f"{p:.4f}"


def macro_name(key):
    """Letters only: digits are spelled out, everything else that is no letter is dropped."""
    return "".join(ONES[int(ch)] if ch.isdigit() else ch for ch in key if ch.isalnum())


ONES = ("zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen "
        "seventeen eighteen nineteen").split()
TENS = "- - twenty thirty forty fifty sixty seventy eighty ninety".split()


def word(n):
    if not 0 <= n < 100:
        raise ValueError(f"no word for {n}")
    return ONES[n] if n < 20 else TENS[n // 10] + (f"-{ONES[n % 10]}" if n % 10 else "")


def load():
    d = {g: json.loads((HERE / "results" / f"specificity_{g}.json").read_text()) for g in SERIES}
    for g in SERIES:
        if d[g].get("dry_run"):
            raise SystemExit(f"specificity_{g}.json is a dry run")
    old = json.loads((REPO / "experiments" / "conditional_null" / "results" / "conditional_null.json").read_text())
    perm, batch = {}, {}
    for f in old["floors"]:
        parts = f["row"].split()
        if len(parts) == 2 and f["m"] in (100, 25):
            perm[(parts[0], parts[1])] = f
        elif len(parts) == 3:
            batch.setdefault((parts[0], parts[2]), []).append(f["registered"]["linear"]["clears"])
    cal = {}
    for name in ("cluster", "concordance"):
        path = HERE / "results" / f"calibration_{name}.json"
        cal[name] = json.loads(path.read_text())["rows"] if path.is_file() else []
    path = HERE / "results" / "depth_2.json"
    cal["depth_2"] = json.loads(path.read_text()) if path.is_file() else None
    path = HERE / "results" / "depth_3.json"
    cal["depth_3"] = json.loads(path.read_text()) if path.is_file() else None
    path = HERE / "results" / "breadth_GSE169210.json"
    cal["mouse"] = json.loads(path.read_text()) if path.is_file() else None
    path = HERE / "results" / "predictions_breadth.json"
    cal["mouse_predictions"] = json.loads(path.read_text()).get("GSE169210", []) if path.is_file() else []
    cal["sur_predictions"] = json.loads(path.read_text()).get("GSE223922", []) if path.is_file() else []
    path = HERE / "results" / "breadth_GSE223922.json"
    cal["sur"] = json.loads(path.read_text()) if path.is_file() else None
    path = HERE / "results" / "breadth_GSE223922b.json"
    cal["surb"] = json.loads(path.read_text()) if path.is_file() else None
    path = HERE / "results" / "predictions_breadth.json"
    cal["surb_predictions"] = json.loads(path.read_text()).get("GSE223922b", []) if path.is_file() else []
    return d, perm, batch, cal


def supported(r):
    t = r["sample_test"]
    return t["p_two_sided"] < 0.05 and t["S"] != 0 and (t["S"] > 0) == (r["conditional_skill"] > 0)


def scorecard(d, perm, batch):
    z = d["GSE106474"]
    adj = dict(zip(ORDER, holm([z["rows"][n]["sample_test"]["p_two_sided"] for n in ORDER])))
    rows = []
    for n in ORDER:
        r = z["rows"][n]
        fl = grid_floor(r["n"], abs(r["spearman_with_primitive"]), kernel="taub", k_covariates=1, levels=12)["floor"]
        pf = perm[("GSE106474", n)]
        t = r["sample_test"]
        a = r["vs_controls"]["a1_g200"]
        rows.append({
            "score": n, "primitive": PRIM[r["primitive"]], "n": r["n"], "rho": abs(r["spearman_with_primitive"]),
            "cs": r["conditional_skill"], "floor": fl, "clears_registered": r["conditional_skill"] > fl,
            "clears_authors": pf["authors"]["linear"]["clears"],
            "clears_permutation": pf["registered"]["linear"]["clears"],
            "batches": sum(batch[("GSE106474", n)]), "batches_of": len(batch[("GSE106474", n)]),
            "sample_tau": t["tau"], "sample_p": t["p_two_sided"], "sample_holm": adj[n], "sample_supported": supported(r),
            "control_percentile": a["percentile"], "control_p975": a["control_p975"], "exceeds": a["exceeds_p975"],
            "control_rho": a["control_median_abs_spearman_with_primitive"],
            "joint": r["conditional_skill_joint"], "joint_p975": a["joint_control_p975"], "joint_exceeds": a["joint_exceeds_p975"],
            "joint_percentile": a["joint_percentile"], "marginal_larger": a["fraction_of_controls_with_larger_abs_marginal_tau"],
            "exceeds_a2": r["vs_controls"]["a2"]["exceeds_p975"],
            "concordance": r["concordance"]["value"], "concordance_clears": r["concordance"]["clears"]})
    return rows


def write_scorecard_md(rows):
    L = ["# Scorecard, GSE106474", "",
         "CS is the registered conditional skill on the declared primitive. Percentiles are among 1,000 random 200-gene sets "
         "residualised on the same covariates on the same cells.", "",
         "| score | primitive | CS | registered floor | clears | authors' direction | permutation floor | batches | "
         "sample tau | sample p | supported | controls with larger marginal tau | increment percentile | exceeds | "
         "joint CS | joint percentile | joint exceeds |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['score']} | {r['primitive']} | {r['cs']:+.3f} | {r['floor']:.4f} | {yes(r['clears_registered'])} | "
                 f"{yes(r['clears_authors'])} | {yes(r['clears_permutation'])} | {r['batches']}/{r['batches_of']} | "
                 f"{r['sample_tau']:+.3f} | {r['sample_p']:.4f} | {yes(r['sample_supported'])} | {pc(r['marginal_larger'])}% | "
                 f"{pc(r['control_percentile'])}% | {yes(r['exceeds'])} | {r['joint']:+.3f} | {pc(r['joint_percentile'])}% | {yes(r['joint_exceeds'])} |")
    (HERE / "results" / "SCORECARD.md").write_text("\n".join(L) + "\n")


def tables(d, rows, cal):
    T = []
    # ---- main-text scorecard
    T += [r"\newcommand{\scorecardtable}{%", r"\begin{tabular}{llrrccccrrcrc}", r"\toprule",
          r"score & primitive & CS & floor & \shortstack{clears\\floor} & \shortstack{authors'\\direction} & "
          r"\shortstack{every\\batch} & \shortstack{sample\\level} & \shortstack{sample\\$p$} & "
          r"\shortstack{increment,\\percentile} & \shortstack{above\\controls} & \shortstack{joint,\\percentile} & \shortstack{above\\controls} \\", r"\midrule"]
    for r in rows:
        T.append(f"{r['score']} & {r['primitive']} & {sgn(r['cs'])} & {r['floor']:.4f} & {yes(r['clears_registered'])} & "
                 f"{yes(r['clears_authors'])} & {r['batches']}/{r['batches_of']} & {yes(r['sample_supported'])} & {pval(r['sample_p'])} & "
                 f"{pc(r['control_percentile'])} & {yes(r['exceeds'])} & {pc(r['joint_percentile'])} & {yes(r['joint_exceeds'])} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]

    # ---- how often a control clears
    z = d["GSE106474"]
    T += [r"\newcommand{\controlfloortable}{%", r"\begin{tabular}{lrrrrrrrr}", r"\toprule",
          r"covariates removed & \shortstack{bracketed\\floor, \%} & \shortstack{nearest\\floor, \%} & \shortstack{nearest, not\\distant, \%} & "
          r"\shortstack{permutation\\floor, \%} & median & 2.5th & 97.5th & \shortstack{median\\$|\rho|$} \\", r"\midrule"]
    for c, label in (("detected_genes", "gene count"), ("pcc_x_degree", "PCC(x, degree)"), ("shannon_entropy", "Shannon entropy"),
                     ("log10_library_size", "log library size"), ("joint", "all four")):
        e = z["controls"]["a1_g200"][c]
        q = e["conditional_skill"]["quantiles"]
        pf = z["controls_permutation_floor"]["by_primitive"].get(c)
        T.append(f"{label} & {pc(e['fraction_above_registered_floor_bracketed'])} & {pc(e['fraction_above_registered_floor_nearest'])} & "
                 f"{pc(e['fraction_above_registered_floor_nearest_not_distant'])} & {pc(pf['fraction_above'], 0) if pf else '--'} & "
                 f"{sgn(q['0.5'])} & {sgn(q['0.025'])} & {sgn(q['0.975'])} & {e['max_abs_spearman_with_covariates']['quantiles']['0.5']:.2f} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]

    # ---- every row against the control families, all series
    T += [r"\newcommand{\controlrowstable}{%", r"\begin{tabular}{llrrrrrcrrcccr}", r"\toprule",
          r"series & score & $n$ & \shortstack{$|\rho|$, score\\/ controls} & CS & \shortstack{A1\\97.5th} & \shortstack{per-\\centile} & "
          r"\shortstack{ex-\\ceeds} & \shortstack{joint\\CS} & \shortstack{joint A1\\97.5th} & \shortstack{ex-\\ceeds} & "
          r"\shortstack{$g{=}20$ /\\$2{,}000$} & A2 & \shortstack{larger marginal\\$\tau_b$, \%} \\", r"\midrule"]
    for g in SERIES:
        for n, r in d[g]["rows"].items():
            v = r["vs_controls"]
            a = v["a1_g200"]
            sens = " / ".join(yes(v[k]["exceeds_p975"]) for k in ("a1_g20", "a1_g2000") if k in v) or "--"
            T.append(f"{g} & {n} & {r['n']:,} & {abs(r['spearman_with_primitive']):.2f} / {a['control_median_abs_spearman_with_primitive']:.2f} & "
                     f"{sgn(r['conditional_skill'])} & {sgn(a['control_p975'])} & {pc(a['percentile'])} & "
                     f"{yes(a['exceeds_p975'])} & {sgn(r['conditional_skill_joint'])} & {sgn(a['joint_control_p975'])} & "
                     f"{yes(a['joint_exceeds_p975'])} & {sens} & {yes(v['a2']['exceeds_p975'])} & "
                     f"{pc(a['fraction_of_controls_with_larger_abs_marginal_tau'])} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]

    # ---- CytoTRACE two by two
    T += [r"\newcommand{\cytotracetable}{%", r"\begin{tabular}{lllrrrrr}", r"\toprule",
          r"series & genes & smoothing & \shortstack{value or\\median} & 2.5th & 97.5th & \shortstack{joint value\\or median} & \shortstack{joint\\97.5th} \\", r"\midrule"]
    for g in ("GSE106474", "GSE112294"):
        ab, rows_g = d[g]["cytotrace_ablation"], d[g]["rows"]
        for key, row, sm in (("a3_unsmoothed", "GCS", "off"), ("a3", "CytoTRACE", "on")):
            q, qj = ab[key]["detected_genes"]["quantiles"], ab[key]["joint"]["quantiles"]
            T.append(f"{g} & by gene count & {sm} & {sgn(rows_g[row]['conditional_skill'])} & & & {sgn(rows_g[row]['conditional_skill_joint'])} & \\\\")
            T.append(f"{g} & random & {sm} & {sgn(q['0.5'])} & {sgn(q['0.025'])} & {sgn(q['0.975'])} & {sgn(qj['0.5'])} & {sgn(qj['0.975'])} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]

    # ---- the trend over samples
    T += [r"\newcommand{\sampletable}{%", r"\begin{tabular}{llrrrrcrrr}", r"\toprule",
          r"series & score & samples & $\tau$ & $p$ & Holm $p$ & supported & \shortstack{no batch\\strata $p$} & \shortstack{least-squares\\residual $p$} & joint $p$ \\", r"\midrule"]
    for g in ("GSE106474", "GSE112294"):
        rr = {n: r for n, r in d[g]["rows"].items() if "sample_test" in r and n != "GCS"}
        adj = dict(zip(rr, holm([r["sample_test"]["p_two_sided"] for r in rr.values()])))
        for n, r in rr.items():
            t = r["sample_test"]
            un = r.get("sample_test_no_batch_strata", {}).get("p_two_sided")
            T.append(f"{g} & {n} & {t['samples']} & {sgn(t['tau'])} & {pval(t['p_two_sided'])} & {pval(adj[n])} & "
                     f"{yes(supported(r))} & {'--' if un is None else pval(un)} & {pval(r['sample_test_linear']['p_two_sided'])} & "
                     f"{pval(r['sample_test_joint_boosted']['p_two_sided'])} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]

    # ---- depth and the window
    T += [r"\newcommand{\depthtable}{%", r"\begin{tabular}{lllrrrr}", r"\toprule",
          r"series & cells & depth & cells kept & gene count & \shortstack{gene-count\\signature} & CytoTRACE \\", r"\midrule"]
    for g in SERIES:
        dp, rows_g = d[g]["depth"], d[g]["rows"]
        T.append(f"{g} & all hours & raw & {d[g]['n']:,} & {sgn(dp['spearman_detected_genes_with_stage'])} & "
                 f"{sgn(rows_g['GCS']['spearman_with_stage'])} & {sgn(rows_g['CytoTRACE']['spearman_with_stage'])} \\\\")
        k = dp.get("kept_cells_raw_depth")
        if k:
            T.append(f"{g} & cells with 1,000 counts & raw & {k['cells']:,} & {sgn(k['spearman_detected_genes_with_stage'])} & "
                     f"{sgn(k['spearman_gene_count_signature_with_stage'])} & {sgn(k['spearman_cytotrace_with_stage'])} \\\\")
        for depth in ("1000", "500", "2000"):
            t = dp["thinned"].get(depth)
            if t:
                gcs, ct = t.get("spearman_gene_count_signature_with_stage"), t.get("spearman_cytotrace_with_stage")
                T.append(f"{g} & all hours & {int(depth):,} & {t['cells_kept']:,} & {sgn(t['spearman_detected_genes_with_stage'])} & "
                         f"{'--' if gcs is None else sgn(gcs)} & {'--' if ct is None else sgn(ct)} \\\\")
        for tag, label in (("window", "raw"), ("window_thinned", "1,000")):
            w = dp.get("shared_window", {}).get(tag)
            if w:
                T.append(f"{g} & 4 to 12 h & {label} & {w['cells']:,} & {sgn(w['spearman_detected_genes_with_stage'])} & "
                         f"{sgn(w['spearman_gene_count_signature_with_stage'])} & {sgn(w['spearman_cytotrace_with_stage'])} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]

    # ---- stratified concordance
    T += [r"\newcommand{\concordancetable}{%", r"\begin{tabular}{llrrrrc}", r"\toprule",
          r"series & score & value & null mean & null 97.5th & $z$ & above \\", r"\midrule"]
    for g in SERIES:
        for n, r in d[g]["rows"].items():
            c = r["concordance"]
            T.append(f"{g} & {n} & {sgn(c['value'])} & {sgn(c['null_mean'], 4)} & {sgn(c['null_p975'], 4)} & {c['z']:.1f} & {yes(c['clears'])} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]

    # ---- calibration of the sample test
    T += [r"\newcommand{\calibrationtable}{%", r"\begin{tabular}{lrrrrrrrr}", r"\toprule",
          r"score given primitive & \shortstack{sample\\sd} & \shortstack{batch\\sd} & \shortstack{planted\\trend} & "
          r"\shortstack{registered\\floor, \%} & \shortstack{permutation\\floor, \%} & \shortstack{sample test,\\\%} & "
          r"\shortstack{no batch\\strata, \%} & \shortstack{least-squares\\residual, \%} \\", r"\midrule"]
    for r in cal["cluster"]:
        shape = f"line, $\\rho = {r['rho']}$" if r["shape"] == "linear" else r["shape"]
        T.append(f"{shape} & {r['sample_sd']:g} & {r['batch_sd']:g} & {r['planted_trend']:g} & {pc(r['clears_registered_floor'])} & "
                 f"{pc(r['clears_permutation_floor'])} & {pc(r['sample_test_stratum_mean'])} & "
                 f"{pc(r['sample_test_stratum_mean_no_batch_strata'])} & {pc(r['sample_test_least_squares'])} \\\\")
    T += [r"\bottomrule", r"\end{tabular}}", ""]
    d2 = cal["depth_2"]
    if d2:
        T += [r"\newcommand{\depthtwotable}{%", r"\begin{tabular}{llrrrrrr}", r"\toprule",
              r"atlas & statistic & \shortstack{AUROC,\\raw} & \shortstack{AUROC,\\kept cells} & \shortstack{AUROC,\\1,000} & "
              r"\shortstack{AUROC,\\500 / 2,000} & \shortstack{$\tau_b$,\\raw} & \shortstack{$\tau_b$,\\1,000} \\", r"\midrule"]
        for geo in ("GSE117498h", "GSE125970"):
            a = d2["atlases"][geo]
            th = a["thinned"]
            T.append(f"{geo} & detected genes & {a['raw']['detected_genes']['auroc_top_vs_bottom']:.3f} & "
                     f"{a['kept_cells_raw_depth']['detected_genes']['auroc_top_vs_bottom']:.3f} & {th['1000']['detected_genes']['auroc_top_vs_bottom']:.3f} & "
                     f"{th['500']['detected_genes']['auroc_top_vs_bottom']:.3f} / {th['2000']['detected_genes']['auroc_top_vs_bottom']:.3f} & "
                     f"{sgn(a['raw']['detected_genes']['tau_b_all_ranked'])} & {sgn(th['1000']['detected_genes']['tau_b_all_ranked'])} \\\\")
            T.append(f"{geo} & gene-count signature & {a['raw']['gene_count_signature']['auroc_top_vs_bottom']:.3f} & "
                     f"{a['kept_cells_raw_depth']['gene_count_signature']['auroc_top_vs_bottom']:.3f} & "
                     f"{th['1000']['gene_count_signature']['auroc_top_vs_bottom']:.3f} & -- & "
                     f"{sgn(a['raw']['gene_count_signature']['tau_b_all_ranked'])} & {sgn(th['1000']['gene_count_signature']['tau_b_all_ranked'])} \\\\")
        T += [r"\bottomrule", r"\end{tabular}}", ""]
        T += [r"\newcommand{\depthtwopoptable}{%", r"\begin{tabular}{llrrrrr}", r"\toprule",
              r"atlas & population & tier & cells & \shortstack{median\\library size} & \shortstack{median genes,\\raw} & \shortstack{median genes,\\1,000} \\", r"\midrule"]
        for geo in ("GSE117498h", "GSE125970"):
            for pop, v in sorted(d2["atlases"][geo]["by_population"].items(), key=lambda kv: (-kv[1]["ordinal"], kv[0])):
                at = "--" if v["median_detected_genes_at_1000"] is None else f"{v['median_detected_genes_at_1000']:,.0f}"
                T.append(f"{geo} & {pop.replace('_', ' ')} & {v['ordinal']:.0f} & {v['cells']:,} & {v['median_library_size']:,.0f} & "
                         f"{v['median_detected_genes']:,.0f} & {at} \\\\")
        T += [r"\bottomrule", r"\end{tabular}}", ""]
        T += [r"\newcommand{\depthtwopcctable}{%", r"\begin{tabular}{lrrrrr}", r"\toprule",
              r"series & cells & cells kept & \shortstack{PCC with stage,\\raw} & \shortstack{PCC with stage,\\1,000} & \shortstack{raw against\\1,000} \\", r"\midrule"]
        for geo in SERIES:
            v = d2["staged"][geo]
            T.append(f"{geo} & {v['cells']:,} & {v['cells_kept']:,} & {sgn(v['spearman_pcc_with_stage_raw'])} & "
                     f"{sgn(v['spearman_pcc_with_stage_at_1000'])} & {v['spearman_pcc_raw_with_pcc_at_1000']:.2f} \\\\")
        T += [r"\bottomrule", r"\end{tabular}}", ""]
    for key, macro in (("mouse_predictions", "mousetable"), ("sur_predictions", "surtable")):
        if not cal[key]:
            continue
        T += [r"\newcommand{\%s}{%%" % macro, r"\begin{tabular}{lp{7.6cm}lp{6.2cm}}", r"\toprule",
              r" & prediction & outcome & observed \\", r"\midrule"]
        esc = lambda t: t.replace("%", r"\%").replace("_", r"\_").replace("+", "+").replace("-0", "$-$0").replace(" -", " $-$")  # noqa: E731
        for r in cal[key]:
            seen = esc(str(r['observed'])).replace("p 0.0000", "p below 0.0001")     # a Monte Carlo p of 1 in 100,001
            T.append(f"{r['id']} & {esc(r['prediction'])} & {r['outcome']} & {seen} \\\\")
        T += [r"\bottomrule", r"\end{tabular}}", ""]
    d3 = cal["depth_3"]
    if d3:
        T += [r"\newcommand{\depththreetable}{%", r"\begin{tabular}{llrrrrrrc}", r"\toprule",
              r"series & score & cells & \shortstack{with stage,\\raw} & \shortstack{with stage,\\1,000} & \shortstack{raw against\\1,000} & "
              r"\shortstack{CS on PCC,\\1,000} & \shortstack{permutation\\floor} & clears \\", r"\midrule"]
        for g in SERIES:
            for n, r in d3["series"][g].items():
                T.append(f"{g} & {n} & {r['cells']:,} & {sgn(r['spearman_with_stage_raw'])} & {sgn(r['spearman_with_stage_at_1000'])} & "
                         f"{r['spearman_raw_score_with_score_at_1000']:.2f} & {sgn(r['conditional_skill_at_1000'])} & "
                         f"{r['permutation_floor']:.4f} & {yes(r['clears'])} \\\\")
        T += [r"\bottomrule", r"\end{tabular}}", ""]
    return "\n".join(T) + "\n"


def numbers(d, rows, cal):
    """Macros for the numbers the text quotes. Names are letters only: series letter F, W or X, then a tag."""
    N = {}
    for g in SERIES:
        s = LETTERS[g]
        z = d[g]
        for c, tag in (("detected_genes", "Gc"), ("pcc_x_degree", "Pcc"), ("shannon_entropy", "Sh"), ("log10_library_size", "Lib"), ("joint", "Joint")):
            e = z["controls"]["a1_g200"][c]
            q = e["conditional_skill"]["quantiles"]
            N[f"ctl{s}{tag}Med"], N[f"ctl{s}{tag}Hi"], N[f"ctl{s}{tag}Lo"] = txt(q["0.5"]), txt(q["0.975"]), txt(q["0.025"])
            N[f"ctl{s}{tag}Rho"] = f"{e['max_abs_spearman_with_covariates']['quantiles']['0.5']:.2f}"
            if e.get("fraction_above_registered_floor_bracketed") is not None:
                N[f"ctl{s}{tag}AboveFloor"] = pc(e["fraction_above_registered_floor_bracketed"])
                N[f"ctl{s}{tag}AboveNearest"] = pc(e["fraction_above_registered_floor_nearest"])
                N[f"ctl{s}{tag}AboveNotDistant"] = pc(e["fraction_above_registered_floor_nearest_not_distant"])
            pf = z["controls_permutation_floor"]["by_primitive"].get(c)
            if pf:
                N[f"ctl{s}{tag}AbovePerm"] = pc(pf["fraction_above"], 0)
        N[f"ctl{s}PermN"] = str(z["controls_permutation_floor"]["controls"])
        qm = z["controls"]["a1_g200"]["marginal_abs_tau"]["quantiles"]
        N[f"ctl{s}MargMed"], N[f"ctl{s}MargHi"] = f"{qm['0.5']:.3f}", f"{qm['0.975']:.3f}"
        for n, r in z["rows"].items():
            a = r["vs_controls"]["a1_g200"]
            N[f"row{s}{n}Cs"] = txt(r["conditional_skill"])
            N[f"row{s}{n}Rho"] = f"{abs(r['spearman_with_primitive']):.2f}"
            N[f"row{s}{n}ConcPct"] = pc((1 + r["concordance"]["value"]) / 2, 0)
            N[f"row{s}{n}Marg"] = txt(r["marginal_tau"])
            N[f"row{s}{n}Pct"] = pc(a["percentile"])
            N[f"row{s}{n}NotBelow"] = str(round((1 - a["percentile"]) * 1000))
            N[f"row{s}{n}Hi"] = txt(a["control_p975"])
            N[f"row{s}{n}Joint"] = txt(r["conditional_skill_joint"])
            N[f"row{s}{n}JointHi"] = txt(a["joint_control_p975"])
            N[f"row{s}{n}JointPct"] = pc(a["joint_percentile"])
            N[f"row{s}{n}MargLarger"] = pc(a["fraction_of_controls_with_larger_abs_marginal_tau"])
            N[f"row{s}{n}Conc"] = txt(r["concordance"]["value"])
            if "sample_test" in r:
                N[f"row{s}{n}SampleTau"] = txt(r["sample_test"]["tau"])
                N[f"row{s}{n}SampleP"] = pval(r["sample_test"]["p_two_sided"]).replace("$<$", "below ")
                N[f"row{s}{n}SampleN"] = str(r["sample_test"]["samples"])
        if "cytotrace_ablation" in z:
            for key, tag in (("a3", "Smooth"), ("a3_unsmoothed", "Raw")):
                q = z["cytotrace_ablation"][key]["detected_genes"]["quantiles"]
                qj = z["cytotrace_ablation"][key]["joint"]["quantiles"]
                N[f"abl{s}{tag}Med"], N[f"abl{s}{tag}Hi"], N[f"abl{s}{tag}Lo"] = txt(q["0.5"]), txt(q["0.975"]), txt(q["0.025"])
                N[f"abl{s}{tag}JointMed"], N[f"abl{s}{tag}JointHi"] = txt(qj["0.5"]), txt(qj["0.975"])
            N[f"abl{s}CtPct"] = pc(z["rows"]["CytoTRACE"]["vs_controls"]["a3"]["percentile"], 0)
            N[f"abl{s}CtJointPct"] = pc(z["rows"]["CytoTRACE"]["vs_controls"]["a3"]["joint_percentile"], 0)
            N[f"abl{s}GcsPct"] = pc(z["rows"]["GCS"]["vs_controls"]["a3_unsmoothed"]["percentile"], 0)
            for end, key in (("", "percentile"), ("Joint", "joint_percentile")):
                N[f"abl{s}Ct{end}Above"] = str(round(z["rows"]["CytoTRACE"]["vs_controls"]["a3"][key] * z["cytotrace_ablation"]["a3"]["detected_genes"]["n"]))
        dp = z["depth"]
        N[f"dep{s}Lib"] = txt(dp["spearman_library_size_with_stage"])
        N[f"dep{s}Gc"] = txt(dp["spearman_detected_genes_with_stage"])
        N[f"dep{s}GcGivenLib"] = txt(dp["spearman_detected_genes_with_stage_given_library_size"])
        N[f"dep{s}Ct"] = txt(z["rows"]["CytoTRACE"]["spearman_with_stage"])
        libs = [v["median_library_size"] for _, v in sorted(dp["per_stage"].items(), key=lambda kv: int(kv[0]))]
        N[f"dep{s}LibFirst"], N[f"dep{s}LibLast"] = f"{libs[0]:,.0f}", f"{libs[-1]:,.0f}"
        N[f"dep{s}LibRestLo"], N[f"dep{s}LibRestHi"] = f"{min(libs[1:]):,.0f}", f"{max(libs[1:]):,.0f}"
        t = dp["thinned"].get("1000")
        if t:
            N[f"dep{s}ThinGc"] = txt(t["spearman_detected_genes_with_stage"])
            N[f"dep{s}ThinKept"] = f"{t['cells_kept']:,}"
            if "spearman_cytotrace_with_stage" in t:
                N[f"dep{s}ThinCs"] = txt(t["cytotrace_conditional_skill_on_thinned_gene_count"])
                N[f"dep{s}ThinCt"] = txt(t["spearman_cytotrace_with_stage"])
                N[f"dep{s}ThinGcs"] = txt(t["spearman_gene_count_signature_with_stage"])
        k = dp.get("kept_cells_raw_depth")
        if k:
            N[f"dep{s}KeptCt"] = txt(k["spearman_cytotrace_with_stage"])
            N[f"dep{s}KeptGc"] = txt(k["spearman_detected_genes_with_stage"])
        for tag, name in (("window", "Win"), ("window_thinned", "WinThin")):
            w = dp.get("shared_window", {}).get(tag)
            if w:
                N[f"dep{s}{name}Ct"] = txt(w["spearman_cytotrace_with_stage"])
                N[f"dep{s}{name}Gc"] = txt(w["spearman_detected_genes_with_stage"])
                N[f"dep{s}{name}Gcs"] = txt(w["spearman_gene_count_signature_with_stage"])
                N[f"dep{s}{name}Cells"] = f"{w['cells']:,}"
    clearing = [r for r in rows if r["clears_registered"]]
    N["nClear"] = str(len(clearing))
    N["nClearExceed"] = str(sum(r["exceeds"] for r in clearing))
    N["nClearExceedJoint"] = str(sum(r["joint_exceeds"] for r in clearing))
    N["nClearSample"] = str(sum(r["sample_supported"] for r in clearing))
    words = ["none", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"]
    hz = d["GSE106474"]["rows"]
    hp = dict(zip(ORDER, holm([hz[n]["sample_test"]["p_two_sided"] for n in ORDER])))
    for n in ORDER:
        N[f"rowF{n}SampleHolm"] = pval(hp[n]).replace("$<$", "below ")
    for g, sl in LETTERS.items():
        th = d[g]["depth"]["thinned"]["1000"]
        N[f"dep{sl}ThinLost"] = f"{d[g]['n'] - th['cells_kept']:,}"
        N[f"dep{sl}Cells"] = f"{d[g]['n']:,}"
    for key in ("nClear", "nClearExceed", "nClearExceedJoint", "nClearSample"):
        N[key + "Word"] = words[int(N[key])]
    N["nClearNotSampleWord"] = words[int(N["nClear"]) - int(N["nClearSample"])]
    z = d["GSE106474"]["controls"]["a1_g200"]
    N["ctlFloorGap"] = pc(max(abs(z[c]["fraction_above_registered_floor_bracketed"] - z[c]["fraction_above_registered_floor_nearest"])
                              for c in ("detected_genes", "pcc_x_degree", "shannon_entropy", "log10_library_size", "joint")))
    for r in cal["cluster"]:
        tag = {"linear": "Line", "cube": "Cube", "square": "Square"}[r["shape"]]
        if r["shape"] == "linear":
            tag += {0.5: "Half", 0.9: "Nine"}[r["rho"]]
        key = f"cal{tag}Sd{str(r['sample_sd']).replace('.', 'p')}B{str(r['batch_sd']).replace('.', 'p')}T{str(r['planted_trend']).replace('.', 'p')}"
        N[key + "Sample"] = pc(r["sample_test_stratum_mean"])
        N[key + "Ls"] = pc(r["sample_test_least_squares"])
        N[key + "Floor"] = pc(r["clears_registered_floor"])
        if r["clears_permutation_floor"] is not None:
            N[key + "Perm"] = pc(r["clears_permutation_floor"])
    zero = [r for r in cal["cluster"] if r["planted_trend"] == 0]
    if zero:
        N["calNullSampleMin"] = pc(min(r["sample_test_stratum_mean"] for r in zero))
        N["calNullSampleMax"] = pc(max(r["sample_test_stratum_mean"] for r in zero))
        N["calNullLsMax"] = pc(max(r["sample_test_least_squares"] for r in zero))
        N["calNullNoBatchMax"] = pc(max(r["sample_test_stratum_mean_no_batch_strata"] for r in zero))
        N["calNullFloorMin"] = pc(min(r["clears_registered_floor"] for r in zero))
        N["calNullFloorMax"] = pc(max(r["clears_registered_floor"] for r in zero))
        perm = [r["clears_permutation_floor"] for r in zero if r["clears_permutation_floor"] is not None]
        N["calNullPermMin"], N["calNullPermMax"] = pc(min(perm)), pc(max(perm))
        N["calReps"] = str(zero[0]["reps"])
        for r in cal["cluster"]:
            if r["planted_trend"] > 0:
                N["calPower" + {0.05: "Low", 0.1: "Mid", 0.2: "High"}[r["planted_trend"]]] = pc(r["sample_test_stratum_mean"])
    if cal["concordance"]:
        N["calConcMin"] = pc(min(r["false_clear"] for r in cal["concordance"]))
        N["calConcMax"] = pc(max(r["false_clear"] for r in cal["concordance"]))
    d2 = cal["depth_2"]
    if d2:
        for geo, tag in (("GSE117498h", "Blood"), ("GSE125970", "Gut")):
            a = d2["atlases"][geo]
            N[f"dtwo{tag}Raw"] = f"{a['deposit_detected_genes']['auroc_top_vs_bottom']:.3f}"
            N[f"dtwo{tag}Kept"] = f"{a['kept_cells_raw_depth']['detected_genes']['auroc_top_vs_bottom']:.3f}"
            N[f"dtwo{tag}Thin"] = f"{a['thinned']['1000']['detected_genes']['auroc_top_vs_bottom']:.3f}"
            N[f"dtwo{tag}ThinLow"] = f"{a['thinned']['500']['detected_genes']['auroc_top_vs_bottom']:.3f}"
            N[f"dtwo{tag}ThinHigh"] = f"{a['thinned']['2000']['detected_genes']['auroc_top_vs_bottom']:.3f}"
            N[f"dtwo{tag}TauRaw"] = txt(a["deposit_detected_genes"]["tau_b_all_ranked"])
            N[f"dtwo{tag}TauThin"] = txt(a["thinned"]["1000"]["detected_genes"]["tau_b_all_ranked"])
            N[f"dtwo{tag}GcsRaw"] = f"{a['raw']['gene_count_signature']['auroc_top_vs_bottom']:.3f}"
            N[f"dtwo{tag}GcsThin"] = f"{a['thinned']['1000']['gene_count_signature']['auroc_top_vs_bottom']:.3f}"
            N[f"dtwo{tag}GcsTauRaw"] = txt(a["raw"]["gene_count_signature"]["tau_b_all_ranked"])
            N[f"dtwo{tag}GcsTauThin"] = txt(a["thinned"]["1000"]["gene_count_signature"]["tau_b_all_ranked"])
            t = a["thinned"]["1000"]["detected_genes"]
            N[f"dtwo{tag}TopKept"], N[f"dtwo{tag}BottomKept"] = f"{t['top_cells']:,}", f"{t['bottom_cells']:,}"
            N[f"dtwo{tag}TopAll"] = f"{a['deposit_detected_genes']['top_cells']:,}"
            N[f"dtwo{tag}BottomAll"] = f"{a['deposit_detected_genes']['bottom_cells']:,}"
            for pop, v in a["by_population"].items():
                key = "".join(ch for ch in pop if ch.isalpha())
                N[f"dtwo{tag}Lib{key}"] = f"{v['median_library_size']:,.0f}"
                if v["median_detected_genes_at_1000"] is not None:
                    N[f"dtwo{tag}Thin{key}"] = f"{v['median_detected_genes_at_1000']:,.0f}"
        for geo, s in LETTERS.items():
            v = d2["staged"][geo]
            N[f"dtwoPcc{s}Raw"] = txt(v["spearman_pcc_with_stage_raw"])
            N[f"dtwoPcc{s}Thin"] = txt(v["spearman_pcc_with_stage_at_1000"])
            N[f"dtwoPcc{s}Agree"] = f"{v['spearman_pcc_raw_with_pcc_at_1000']:.2f}"
            N[f"dtwoPcc{s}KeptRaw"] = txt(v["spearman_pcc_with_stage_raw_kept_cells"])
            N[f"dtwoPcc{s}LostPct"] = pc(1 - v["cells_kept"] / v["cells"])
    for mo, pre, unit, preds in ((cal["mouse"], "mou", "Embryos", cal["mouse_predictions"]),
                                 (cal["sur"], "sur", "Pools", cal["sur_predictions"]),
                                 (cal["surb"], "surb", "Pools", cal["surb_predictions"])):
        if not mo:
            continue
        if mo.get("dry_run"):
            raise SystemExit(f"the {pre} result file is a dry run")
        N[f"{pre}Cells"], N[f"{pre}{unit}"] = f"{mo['n']:,}", str(mo["samples"])
        for c, tag in (("detected_genes", "Gc"), ("pcc_x_degree", "Pcc"), ("shannon_entropy", "Sh"), ("log10_library_size", "Lib")):
            N[f"{pre}Perm{tag}"] = pc(mo["controls_permutation_floor"]["by_primitive"][c]["fraction_above"], 0)
        N[pre + "JointHi"] = txt(mo["controls"]["a1_g200"]["joint"]["conditional_skill"]["quantiles"]["0.975"])
        N[pre + "MargMed"] = f"{mo['controls']['a1_g200']['marginal_abs_tau']['quantiles']['0.5']:.3f}"
        for n, r in mo["rows"].items():
            a = r["vs_controls"]["a1_g200"]
            N[f"{pre}{n}Cs"], N[f"{pre}{n}Joint"] = txt(r["conditional_skill"]), txt(r["conditional_skill_joint"])
            N[f"{pre}{n}Pct"], N[f"{pre}{n}JointPct"] = pc(a["percentile"]), pc(a["joint_percentile"])
            N[f"{pre}{n}Stage"] = txt(r["spearman_with_stage"])
            N[f"{pre}{n}SampleP"] = pval(r["sample_test"]["p_two_sided"]).replace("$<$", "below ")
            N[f"{pre}{n}SampleTau"] = txt(r["sample_test"]["tau"])
            N[f"{pre}{n}Floor"] = txt(r["permutation_floor"])
            if "sample_test_no_batch_strata" in r:
                N[f"{pre}{n}SamplePNoStrata"] = pval(r["sample_test_no_batch_strata"]["p_two_sided"]).replace("$<$", "below ")
            if "sample_test_batch2" in r:
                N[f"{pre}{n}SamplePExp"] = pval(r["sample_test_batch2"]["p_two_sided"]).replace("$<$", "below ")
        N[pre + "Units"] = str(mo["rows"]["CytoTRACE"]["sample_test"]["samples_in_tested_batches"])
        N[pre + "Strata"] = str(mo["rows"]["CytoTRACE"]["sample_test"]["batches"])
        N[pre + "CellsThin"] = f"{mo['depth']['thinned']['1000']['cells_kept']:,}"
        N[pre + "GcKeptRaw"] = txt(mo["depth"]["kept_cells_raw_depth"]["spearman_detected_genes_with_stage"])
        N[pre + "CtKeptRaw"] = txt(mo["depth"]["kept_cells_raw_depth"]["spearman_cytotrace_with_stage"])
        N[pre + "GcGivenLib"] = txt(mo["depth"]["spearman_detected_genes_with_stage_given_library_size"])
        N[pre + "LibStage"] = txt(mo["depth"]["spearman_library_size_with_stage"])
        dp = mo["depth"]
        N[pre + "GcRaw"], N[pre + "CtRaw"] = txt(dp["spearman_detected_genes_with_stage"]), txt(dp["spearman_cytotrace_with_stage"])
        N[pre + "GcThin"] = txt(dp["thinned"]["1000"]["spearman_detected_genes_with_stage"])
        N[pre + "CtThin"] = txt(dp["thinned"]["1000"]["spearman_cytotrace_with_stage"])
        N[pre + "CtThinEmbryos"] = txt(dp["over_samples"]["thinned_1000"]["spearman_median_cytotrace_with_stage"])
        outs = [r["outcome"] for r in preds]
        for o in ("held", "failed", "void"):
            N[pre + "Pred" + o.capitalize()] = words[outs.count(o)] if outs.count(o) < 10 else str(outs.count(o))
        N[pre + "PredAll"] = str(len(outs))
    d3 = cal["depth_3"]
    if d3:
        for g, sl in LETTERS.items():
            for n, r in d3["series"][g].items():
                N[f"dthree{sl}{n}Stage"] = txt(r["spearman_with_stage_at_1000"])
                N[f"dthree{sl}{n}Cs"] = txt(r["conditional_skill_at_1000"])
                N[f"dthree{sl}{n}Floor"] = f"{r['permutation_floor']:.3f}"
                N[f"dthree{sl}{n}Agree"] = f"{r['spearman_raw_score_with_score_at_1000']:.2f}"
    safe = {}
    for k, v in N.items():
        name = macro_name(k)
        if name in safe:
            raise SystemExit(f"macro name collision: {name}")
        safe[name] = v
    return "\n".join(f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in sorted(safe.items())) + "\n", safe


# ======== the registry: results files read after 22 November 2026, see the docstring ========

REGISTRY = []
SPEC = tuple(f"specificity_{g}.json" for g in SERIES)
BREADTH = ("breadth_GSE223922.json", "breadth_GSE169210.json")


def results(*files, into="numbers", read=json.loads):
    def register(fn):
        REGISTRY.append((fn, files, into, read))
        return fn
    return register


def registered(into, taken, folder=HERE / "results"):
    """The LaTeX text of every registered macro of one output file, their record, and the files that are missing."""
    tex, record, missing = [], {}, []
    for fn, files, kind, read in REGISTRY:
        if kind != into:
            continue
        absent = [f for f in files if not (folder / f).is_file()]
        data = [] if absent else [read((folder / f).read_text()) for f in files]
        for f, d in zip(files, data):
            if isinstance(d, dict) and d.get("dry_run"):
                raise SystemExit(f"{f} is a dry run")
        for key, text in fn():
            name = macro_name(key)
            if name in taken or name in record:
                raise SystemExit(f"macro name collision: {name}, from {fn.__name__}")
            value = None if absent else text(*data)
            record[name] = {"value": value, "files": list(files)}
            tex.append(f"\\newcommand{{\\{name}}}{{{value if not absent else MISSING % (name, ', '.join(absent))}}}")
        missing += [f for f in absent if f not in missing]
    return "".join(line + "\n" for line in tex), record, missing


MISSING = (r"\PackageError{make_tex}{Macro %s needs results/%s, which does not exist}"
           r"{Run the analysis that writes the file, then make_tex.py.}\textbf{[missing result]}")


def wilson(k, n, z=1.959964):
    p, d = k / n, 1 + z * z / n
    c, h = p + z * z / (2 * n), z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def floor_shares(extended, xenopus):
    """{(series, covariate): (sets above their permutation floor, sets, Wilson low, Wilson high)}.

    200 sets per data set from floor_extended.json, 20 on Xenopus from its series file. The recorded shares
    and intervals are recomputed from the counts, and a file that disagrees with itself stops the script."""
    out = {}
    for g, by in extended.items():
        for q in COVARIATES:
            e = by[q]
            lo, hi = wilson(e["above"], e["sets"])
            if max(abs(e["share"] - e["above"] / e["sets"]), abs(lo - e["wilson95"][0]), abs(hi - e["wilson95"][1])) > 1e-9:
                raise SystemExit(f"floor_extended.json: share or interval of {g}, {q} does not follow from its counts")
            out[g, q] = (e["above"], e["sets"], lo, hi)
    n = xenopus["controls_permutation_floor"]["controls"]
    for q in COVARIATES:
        share = xenopus["controls_permutation_floor"]["by_primitive"][q]["fraction_above"]
        k = round(share * n)
        if abs(k / n - share) > 1e-9:
            raise SystemExit(f"specificity_GSE113074.json: {share} is no share of {n} sets")
        out["GSE113074", q] = (k, n, *wilson(k, n))
    return out


@results("floor_extended.json", "specificity_GSE113074.json")
def permutation_floor_shares():
    """pshare: the share of random 200-gene sets above the permutation floor, the pi of Eq. (1)."""
    ratio = lambda e: e[0] / e[1]  # noqa: E731
    for g, tag in TAGS.items():
        for q, c in COVARIATES.items():
            yield f"pshare{tag}{c}Count", lambda fx, xen: str(floor_shares(fx, xen)[g, q][0])
            yield f"pshare{tag}{c}Pct", lambda fx, xen: pc(ratio(floor_shares(fx, xen)[g, q]))
            yield f"pshare{tag}{c}Lo", lambda fx, xen: pc(floor_shares(fx, xen)[g, q][2])
            yield f"pshare{tag}{c}Hi", lambda fx, xen: pc(floor_shares(fx, xen)[g, q][3])
        yield f"pshare{tag}Sets", lambda fx, xen: str(floor_shares(fx, xen)[g, "detected_genes"][1])
        for end, pick in (("Min", min), ("Max", max)):
            yield f"pshare{tag}{end}", lambda fx, xen: pc(pick(ratio(e) for k, e in floor_shares(fx, xen).items() if k[0] == g))
    # over the five data sets on 200 sets each, Xenopus left out
    names = {"detected_genes": "gene count", "pcc_x_degree": "PCC(x, degree)", "shannon_entropy": "Shannon entropy",
             "log10_library_size": "library size"}
    extended = lambda fx, xen: {k: e for k, e in floor_shares(fx, xen).items() if k[0] in fx}  # noqa: E731
    yield "pshareSets", lambda fx, xen: str(one({e[1] for e in extended(fx, xen).values()}))
    for end, pick in (("Min", min), ("Max", max)):
        at = lambda fx, xen: pick(extended(fx, xen).items(), key=lambda kv: ratio(kv[1]))  # noqa: E731
        yield f"pshare{end}Count", lambda fx, xen: str(at(fx, xen)[1][0])
        yield f"pshare{end}Pct", lambda fx, xen: pc(ratio(at(fx, xen)[1]))
        yield f"pshare{end}Prop", lambda fx, xen: f"{ratio(at(fx, xen)[1]):.3f}"
        yield f"pshare{end}Lo", lambda fx, xen: pc(at(fx, xen)[1][2])
        yield f"pshare{end}Hi", lambda fx, xen: pc(at(fx, xen)[1][3])
        yield f"pshare{end}Series", lambda fx, xen: at(fx, xen)[0][0]
        yield f"pshare{end}Covariate", lambda fx, xen: names[at(fx, xen)[0][1]]
    # N: the 20 shares on 200 sets. AllN: those and the four of Xenopus on 20 sets
    for tag, pool in (("N", extended), ("AllN", floor_shares)):
        for key, count in (("", lambda es: len(es)), ("AboveHalf", lambda es: sum(ratio(e) > 0.5 for e in es)),
                           ("IntervalAboveHalf", lambda es: sum(e[2] > 0.5 for e in es))):
            yield f"pshare{tag}{key}", lambda fx, xen: str(count(pool(fx, xen).values()))
            yield f"pshare{tag}{key}Word", lambda fx, xen: word(count(pool(fx, xen).values()))
    for end, pick in (("Min", min), ("Max", max)):
        yield f"pshareAll{end}Prop", lambda fx, xen: f"{pick(ratio(e) for e in floor_shares(fx, xen).values()):.3f}"


def one(values):
    """The single value a sentence quotes for several series; stops when the files disagree."""
    values = set(values)
    if len(values) != 1:
        raise SystemExit(f"one value expected, the files hold {sorted(values)}")
    return values.pop()


def joint_bar(d):
    return d["controls"]["a1_g200"]["joint"]["conditional_skill"]["quantiles"]["0.975"]


@results(*SPEC, *BREADTH)
def across_the_five_series():
    """bar: the 97.5th percentile of the random sets once four primitives are removed. units: the replicated
    units that enter the sample test, over the series that name one."""
    yield "barMin", lambda *ds: f"{min(map(joint_bar, ds)):.2f}"
    yield "barMax", lambda *ds: f"{max(map(joint_bar, ds)):.2f}"
    yield "barRound", lambda *ds: one(f"{joint_bar(d):.1f}" for d in ds)
    units = lambda ds: [tested_units(d) for d in ds if tested_units(d)]  # noqa: E731
    yield "unitsMin", lambda *ds: str(min(units(ds)))
    yield "unitsMax", lambda *ds: str(max(units(ds)))
    yield "ctlSets", lambda *ds: f"{one(d['controls']['a1_g200']['joint']['conditional_skill']['n'] for d in ds):,}"
    yield "ctlDegreeSets", lambda *ds: f"{one(d['controls']['a2']['joint']['conditional_skill']['n'] for d in ds):,}"
    yield "ctlPermDraws", lambda *ds: str(one(d["controls_permutation_floor"]["n_draws"] for d in ds))
    yield "samplePermN", lambda *ds: f"{one(r['sample_test']['n_perm'] for d in ds for r in d['rows'].values() if 'sample_test' in r):,}"


@results(*SPEC)
def first_three_series():
    """Set counts of the families that only the first plan computed."""
    yield "ctlSetsOtherSize", lambda *ds: str(one(d["controls"][f]["joint"]["conditional_skill"]["n"] for d in ds for f in ("a1_g20", "a1_g2000")))
    yield "ablSets", lambda *ds: str(one(d["cytotrace_ablation"][k]["detected_genes"]["n"] for d in ds if "cytotrace_ablation" in d
                                         for k in ("a3", "a3_unsmoothed")))
    yield "concDraws", lambda *ds: str(one(r["concordance"]["n_draws"] for d in ds for r in d["rows"].values()))


def tested_units(d):
    t = d["rows"]["CytoTRACE"].get("sample_test")
    return t and t.get("samples_in_tested_batches", t["samples"])


def directions(d):
    """CytoTRACE's Spearman correlation with stage at raw depth and, where it was rerun, at 1,000 counts."""
    return d["rows"]["CytoTRACE"]["spearman_with_stage"], d["depth"]["thinned"]["1000"].get("spearman_cytotrace_with_stage")


@results(*SPEC, "breadth_GSE223922.json", "breadth_GSE223922b.json", "breadth_GSE169210.json")
def signed_directions():
    """dir: the two directions with their sign printed, plus included. Xenopus was not rerun at 1,000 counts."""
    for i, (g, tag) in enumerate(TAGS.items()):
        yield f"dir{tag}Raw", lambda *ds: sgn(directions(ds[i])[0])
        if g != "GSE113074":
            yield f"dir{tag}Thin", lambda *ds: sgn(directions(ds[i])[1])


@results(*SPEC, "breadth_GSE223922.json", "breadth_GSE223922b.json", "breadth_GSE169210.json")
def cytotrace_margins():
    """margin: CytoTRACE's conditional skill with four primitives removed (Ct), the random sets' 97.5th percentile
    (Bar), both to four decimals, and their difference, taken before rounding."""
    row = lambda d: d["rows"]["CytoTRACE"]  # noqa: E731
    bar = lambda d: row(d)["vs_controls"]["a1_g200"]["joint_control_p975"]  # noqa: E731
    for i, tag in enumerate(TAGS.values()):
        yield f"margin{tag}Ct", lambda *ds: txt(row(ds[i])["conditional_skill_joint"], 4)
        yield f"margin{tag}Bar", lambda *ds: txt(bar(ds[i]), 4)
        yield f"margin{tag}", lambda *ds: txt(row(ds[i])["conditional_skill_joint"] - bar(ds[i]))


@results("breadth_GSE223922.json", "breadth_GSE223922b.json", "breadth_GSE169210.json")
def breadth_bars_on_the_own_primitive():
    for i, pre in enumerate(("sur", "surb", "mou")):
        for n in ("CytoTRACE", "SR", "CCAT", "MCE"):
            yield f"{pre}{n}Hi", lambda *ds: txt(ds[i]["rows"][n]["vs_controls"]["a1_g200"]["control_p975"])


@results("specificity_GSE106474.json", "specificity_GSE112294.json")
def sample_test_on_four_primitives():
    """The p of the sample test on the boosted residual of the four primitives, as in the last column of sampletable."""
    for i, (s, names) in enumerate((("F", ORDER), ("W", ("CytoTRACE", "SR", "CCAT", "MCE")))):
        for n in names:
            yield f"row{s}{n}SampleJointP", lambda *ds: pval(ds[i]["rows"][n]["sample_test_joint_boosted"]["p_two_sided"]).replace("$<$", "below ")


@results("depth_2.json")
def blood_marginal_gap():
    """tau_b of CytoTRACE's gene-count signature minus that of the gene count, sorted blood atlas, raw depth."""
    def gap(d):
        blood = d["atlases"]["GSE117498h"]
        return blood["raw"]["gene_count_signature"]["tau_b_all_ranked"] - blood["deposit_detected_genes"]["tau_b_all_ranked"]
    yield "dtwoBloodTauGap", lambda d: txt(gap(d))


def stage_values(d):
    return sorted(map(float, d["depth"]["per_stage"]))


@results("breadth_GSE223922.json", "breadth_GSE223922b.json", "breadth_GSE169210.json")
def breadth_design():
    yield "surPermN", lambda sur, surb, mou: str(sur["controls_permutation_floor"]["controls"])
    yield "surbPermN", lambda sur, surb, mou: str(surb["controls_permutation_floor"]["controls"])
    yield "mouPermN", lambda sur, surb, mou: str(mou["controls_permutation_floor"]["controls"])
    yield "surLanes", lambda sur, surb, mou: str(sur["batches"])
    yield "surLanesSingle", lambda sur, surb, mou: str(sur["batches"] - sur["rows"]["CytoTRACE"]["sample_test"]["batches"])
    yield "surTimes", lambda sur, surb, mou: str(sur["levels"])
    yield "surTimeFirst", lambda sur, surb, mou: f"{stage_values(sur)[0]:g}"
    yield "surTimeLast", lambda sur, surb, mou: f"{stage_values(sur)[-1]:g}"
    yield "surbPoolsLostWord", lambda sur, surb, mou: word(sur["samples"] - surb["samples"])
    yield "mouSessions", lambda sur, surb, mou: str(mou["batches"])
    yield "mouTimeFirst", lambda sur, surb, mou: f"{stage_values(mou)[0]:g}"
    yield "mouTimeLast", lambda sur, surb, mou: f"{stage_values(mou)[-1]:g}"


def draw_log(text):
    """The first line of the log of prep_sur.py and the record it prints."""
    eligible = re.match(r"\d+ units, \d+ of (\d+) eligible cells drawn", text)
    return {"eligible": int(eligible.group(1)), **json.loads(text[text.index("{\n"):text.index("\n}") + 2])}


@results("breadth_blind_GSE223922.stdout", read=draw_log)
def later_zebrafish_draw():
    yield "surAtlasCells", lambda log: f"{log['eligible']:,}"
    yield "surPerPool", lambda log: str(log["cells_per_unit"])


@results("calibration_cluster.json")
def calibration_design():
    for tag, i in (("Low", 1), ("Mid", 2), ("High", 3)):      # 0 is the case with no planted trend
        yield f"calTrend{tag}", lambda c: f"{sorted({r['planted_trend'] for r in c['rows']})[i]:g}"
    yield "calPermReps", lambda c: str(one(r["perm_reps"] for r in c["rows"] if r["perm_reps"]))


@results("depth_3.json")
def network_scores_at_raw_depth():
    for g, s in LETTERS.items():
        for n in ("SR", "CCAT", "MCE"):
            if (g, n) != ("GSE113074", "MCE"):                # not scored there
                yield f"dthree{s}{n}StageRaw", lambda d: txt(d["series"][g][n]["spearman_with_stage_raw"])


@results("blind_signatures.json")
def degree_correlation_check():
    """The power of ten that bounds the gap between the recomputed degree correlation and the audit's."""
    yield "ctlPccGapBound", lambda b: "$10^{%d}$" % math.ceil(math.log10(max(v["max_abs_diff_pcc_vs_deposit"] for v in b.values())))


@results("predictions_breadth_3.json")
def floor_prediction_outcomes():
    for i, pid in enumerate(("F1", "F2")):
        yield f"pred{pid}", lambda p: {r["id"]: r["outcome"] for r in p}[pid]


@results("predictions_breadth.json")
def breadth_prediction_words():
    for g in ("GSE169210", "GSE223922", "GSE223922b"):
        yield f"{TAGS[g].lower()}PredAllWord", lambda p: word(len(p[g]))
        yield f"{TAGS[g].lower()}PredHeldWord", lambda p: word(sum(r["outcome"] == "held" for r in p[g]))


@results("predictions.json", "predictions_breadth.json", "predictions_breadth_3.json")
def all_predictions_of_november():
    """Every prediction registered on 22 November 2026, in all and by the letter its plan gives it: S the controls,
    samples and depth, T the sorted atlases, V the network scores, M mouse, Z later zebrafish, R its second draw, F the
    floor on 200 sets."""
    def held(p, b, f):
        return {**{k: r["held"] for k, r in p.items()}, **{r["id"]: r["outcome"] == "held" for rs in (*b.values(), f) for r in rs}}
    for plan in ("", "S", "T", "V", "M", "Z", "R", "F"):
        of = lambda a: [ok for k, ok in held(*a).items() if k.startswith(plan)]  # noqa: E731
        yield f"pred{plan}All", lambda *a: str(len(of(a)))
        yield f"pred{plan}Held", lambda *a: str(sum(of(a)))
        yield f"pred{plan}Failed", lambda *a: str(len(of(a)) - sum(of(a)))


# Organism, stage range and the noun for a unit describe the data sets and are typed here; make_figure_breadth.py
# prints the same descriptions. Stage counts and hours that a results file holds are read from it.
DESCRIBED = (("GSE106474", lambda d: "zebrafish, 3 to 12 h", "samples"),
             ("GSE112294", lambda d: "zebrafish, 4 to 24 h", "libraries"),
             ("GSE113074", lambda d: f"Xenopus, {word(d['levels'])} stages", None),
             ("GSE223922", lambda d: f"zebrafish, {stage_values(d)[0]:g} to {stage_values(d)[-1]:g} h", "pools"),
             ("GSE169210", lambda d: "mouse, E6.5 to E8.1", "embryos"))


def at_a_glance(extended, f, w, x, sur, mou):
    share = floor_shares(extended, x)
    T = ["%", r"\begin{tabular}{@{}llllllll@{}}", r"\toprule",
         r" & & & random sets & \multicolumn{2}{l}{CytoTRACE} & \multicolumn{2}{l}{direction} \\",
         r"series & organism, stages & units & above floor & \shortstack[l]{vs random\\sets} & over units & raw & \shortstack[l]{1,000\\counts} \\",
         r"\midrule"]
    for (g, stages, noun), d in zip(DESCRIBED, (f, w, x, sur, mou)):
        ct = d["rows"]["CytoTRACE"]
        a, t = ct["vs_controls"]["a1_g200"], ct.get("sample_test")
        if t and tested_units(d) != t["samples"]:
            units = f"{tested_units(d)} of {t['samples']} {noun}"
        else:
            units = f"{t['samples']} {noun}" if t else "none named"
        pi = [share[g, q][0] / share[g, q][1] for q in COVARIATES]
        against = "above" if a["joint_exceeds_p975"] else "inside" if a["joint_percentile"] >= 0.025 else "below"
        over = ("supported" if supported(ct) else "not supported") if t else "no unit"
        raw, thin = directions(d)
        T.append(f"{g} & {stages(d)} & {units} & "
                 f"{pc(min(pi))} to {pc(max(pi))}\\% & {against} & {over} & {sgn(raw)} & {'not run' if thin is None else sgn(thin)} \\\\")
    return "\n".join(T + [r"\bottomrule", r"\end{tabular}"])


@results("floor_extended.json", *SPEC, *BREADTH, into="tables")
def at_a_glance_table():
    yield "atglancetable", at_a_glance


UNIT_LEVEL = "../../unit_level_controls/results/unit_level_controls.json"
UNIT_SERIES = ("GSE106474", "GSE112294", "GSE223922", "GSE223922b", "GSE169210")


@results(UNIT_LEVEL)
def random_sets_over_units():
    """PREREG_unit_level_controls.md: how many random sets pass over units, and how many reach each score there."""
    for g in UNIT_SERIES:
        for q in ("detected_genes", "pcc_x_degree"):
            key = f"unit{TAGS[g]}{COVARIATES[q]}"
            row = lambda d, g=g, q=q: d["data_sets"][g]["by_primitive"][q]  # noqa: E731
            yield key + "Pass", lambda d, r=row: str(r(d)["sets"]["pass_over_units"]["count"])
            yield key + "PassPct", lambda d, r=row: pc(r(d)["sets"]["pass_over_units"]["share"])
            yield key + "PassLo", lambda d, r=row: pc(r(d)["sets"]["pass_over_units"]["wilson95"][0])
            yield key + "PassHi", lambda d, r=row: pc(r(d)["sets"]["pass_over_units"]["wilson95"][1])
            yield key + "Either", lambda d, r=row: str(r(d)["sets"]["supported_in_either_direction"]["count"])
            yield key + "TauHi", lambda d, r=row: txt(r(d)["sets"]["tau"]["0.975"])
            for s in ("CytoTRACE", "SR", "CCAT", "MCE") + (("ORIGINS",) if g == "GSE106474" else ()):
                yield key + s + "Tau", lambda d, r=row, s=s: txt(r(d)["scores"][s]["tau"])
                yield key + s + "P", lambda d, r=row, s=s: pval(r(d)["scores"][s]["p"]).replace("$<$", "below ")
                yield key + s + "Above", lambda d, r=row, s=s: str(r(d)["scores"][s]["at_or_above_the_score"])
    for pid in ("U1", "U2", "U3"):
        for o in ("held", "failed", "void"):
            yield f"unit{pid}{o.capitalize()}", lambda d, pid=pid, o=o: str(d["verdicts"][pid][o])
    for o in ("held", "failed"):
        yield f"unitPred{o.capitalize()}", lambda d, o=o: str(sum(v["verdict"] == o for v in d["verdicts"].values()))
        yield f"unitPred{o.capitalize()}Word", lambda d, o=o: word(sum(v["verdict"] == o for v in d["verdicts"].values()))


@results("../../w5_new_rows/results/summary.json", "../../conditional_null/results/summary.json")
def predictions_before_22_november():
    """P1 of 9 October (w5_new_rows/PREREG.md) and W1 to W7 of 5 November (conditional_null/PREREG.md), scored from the results."""
    def october(w5, _):
        m = w5["rows"]["MCE_GSE106474"]
        return [m["conditional_taub"] > m["floor_taub"]]

    def wagner(_, cn):
        r = {x["row"]: x for x in cn["rows"] if x["series"] == "GSE112294"}
        rho = cn["marginals"]["GSE112294"]
        clears = {k: x["cs"] > x["floor"] for k, x in r.items()}
        joint = [r[k]["joint"]["cs"] > r[k]["joint"]["floor"] and r[k]["joint"]["T"] > 3.5 for k in ("CytoTRACE", "SR")]
        return [clears["CytoTRACE"], clears["SR"], not clears["CCAT"], not clears["MCE"],
                rho["PCC(x, degree)"] > 0 > rho["gene count"],        # W5
                rho["SR"] > 0 > rho["CytoTRACE"],                     # W6: both scores call a higher value more potent
                all(joint)]                                           # W7
    for name, of in (("Oct", october), ("Wag", wagner)):
        yield f"pred{name}Held", lambda a, b, of=of: str(sum(of(a, b)))
        yield f"pred{name}Failed", lambda a, b, of=of: str(sum(not x for x in of(a, b)))
    yield "predEarlierAll", lambda a, b: word(len(october(a, b) + wagner(a, b)))
    yield "predEarlierHeld", lambda a, b: word(sum(october(a, b) + wagner(a, b)))


@results("lane_design_GSE223922.json")
def lane_span():
    yield "surLaneSpan", lambda d: word(int(max(v["longest_span_hours"] for v in d.values())))


@results(UNIT_LEVEL)
def unit_level_permutations():
    yield "unitPerm", lambda d: f"{d['permutations']:,}"


@results("specificity_GSE106474.json")
def joint_share_interval():
    """Wilson interval of the share of random sets above the registered floor on four primitives, GSE106474."""
    def bounds(d):
        j = d["controls"]["a1_g200"]["joint"]
        n = j["conditional_skill"]["n"] - j["controls_without_a_grid_floor"]
        return wilson(round(j["fraction_above_registered_floor_bracketed"] * n), n)
    yield "ctlFJointAboveLo", lambda d: pc(bounds(d)[0])
    yield "ctlFJointAboveHi", lambda d: pc(bounds(d)[1])


@results("specificity_GSE113074.json", "blind_cytotrace.json")
def november_run_times():
    yield "secondsXenopus", lambda x, b: f"{round(x['seconds']):,}"
    yield "secondsSmoothF", lambda x, b: f"{round(b['GSE106474']['seconds']):,}"
    yield "secondsSmoothW", lambda x, b: f"{round(b['GSE112294']['seconds']):,}"


MCE_LOGS = ("breadth_blind_GSE169210_mce.stdout", "breadth_blind_GSE223922b.stdout")


def mce_run(log):
    """(seconds, processes) of the one MCE run that a blind stage printed."""
    return one(set(re.findall(r"^MCE \S+ \d+ cells in (\d+) s on (\d+) processes", log, flags=re.M)))


@results(*MCE_LOGS, read=str)
def november_run_times_of_mce():
    """The two longest logged runs of 22 November. score_mce.py prints the name GSE106474 whatever it scores, so the file
    and the number of cells name the series."""
    for i, tag in enumerate(("Mou", "Surb")):
        yield f"secondsMce{tag}", lambda *logs: f"{int(mce_run(logs[i])[0]):,}"
        yield f"procsMce{tag}Word", lambda *logs: word(int(mce_run(logs[i])[1]))


@results("../../floor_all_sets/results/floor_all_sets.json", "../../equal_depth_controls/results/equal_depth_controls.json")
def december_run_times():
    for i, tag in enumerate(("FloorAll", "EqualDepth")):
        yield f"seconds{tag}", lambda *d: f"{round(d[i]['seconds_this_call']):,}"
        yield f"procs{tag}Word", lambda *d: word(d[i]["procs"])


@results(UNIT_LEVEL, into="tables")
def unit_level_table():
    """Appendix O: random sets and scores over units, per data set and primitive."""
    names = {"GSE106474": "28 samples", "GSE112294": "32 libraries", "GSE223922": "pools", "GSE223922b": "second draw", "GSE169210": "embryos"}

    def table(d):
        out = []
        for g in UNIT_SERIES:
            for q in ("detected_genes", "pcc_x_degree"):
                r = d["data_sets"][g]["by_primitive"][q]
                s = r["sets"]
                cells = [f"{g.rstrip('b')}, {names[g]}" if q == "detected_genes" else "", PRIM[q], str(s["pass_over_units"]["count"]),
                         str(s["supported_in_either_direction"]["count"]), txt(s["tau"]["0.5"]), txt(s["tau"]["0.975"])]
                for n in ("CytoTRACE", "SR", "CCAT", "MCE"):
                    x = r["scores"][n]
                    cells.append(f"{txt(x['tau'])} ({x['at_or_above_the_score']:,}){boundary(x)}")
                out.append(" & ".join(cells) + r" \\")
            out.append(r"\addlinespace")
        return "\n".join([r"\begin{tabular}{llrrrrrrrr}", r"\toprule",
                          r"series and units & primitive & pass & either & \multicolumn{2}{c}{$\tau$ of the sets} & CytoTRACE & SR & CCAT & MCE \\",
                          r" & & & direction & median & 97.5th & \multicolumn{4}{c}{$\tau$ (sets at or above it)} \\", r"\midrule", *out[:-1], r"\bottomrule", r"\end{tabular}"])
    yield "unitleveltable", table


EQUAL_DEPTH = "../../equal_depth_scores_2/results/equal_depth_scores_2.json"
EQUAL_DEPTH_BLIND = "../../equal_depth_scores_2/blind_manifest.json"
SMOOTHING = "../../exploratory_2026_12/results/stemfinder_smoothing.json"          # not registered, see that script
SCORED_IN_DECEMBER = (("GSE106474", "origins", "ORIGINS"), ("GSE106474", "stemfinder", "StemFinder"), ("GSE113074", "origins", "ORIGINS"))
DRAWS = "../../exploratory_2026_12/results/origins_draws_batches.json"                # not registered, see that script
# score -> (macro tag, reading in EQUAL_DEPTH, what is removed in words, the same covariates in SMOOTHING)
READINGS = {"origins": (("", "on_primitive", "PCC", None), ("Joint", "jointly", "three primitives", None)),
            "stemfinder": (("", "on_primitive", "cell cycle", "cell_cycle"), ("Three", "three_primitives", "three primitives", "three"),
                           ("Joint", "jointly", "three and cell cycle", "three_and_cell_cycle"))}


@results(EQUAL_DEPTH, EQUAL_DEPTH_BLIND)
def origins_and_stemfinder_at_equal_depth():
    """eqs: PREREG_equal_depth_scores_2.md. Cs is on the declared primitive. Hi is the 97.5th percentile of the random sets,
    NotBelow the number of them at or above the score, Lo and Hi after it its Wilson interval in percent."""
    for g, s, n in SCORED_IN_DECEMBER:
        key, row = f"eqs{LETTERS[g]}{n}", lambda d: d["rows"][f"{g}|{s}"]
        yield key + "Cells", lambda d, m: f"{row(d)['cells']:,}"
        yield key + "StageRaw", lambda d, m: txt(row(d)["spearman_with_stage_at_raw_depth"])
        yield key + "Stage", lambda d, m: txt(row(d)["spearman_with_stage"])
        yield key + "Floor", lambda d, m: f"{row(d)['permutation_floor']:.3f}"
        for tag, reading, _, _ in READINGS[s]:
            yield key + (tag or "Cs"), lambda d, m: txt(row(d)[reading]["conditional_skill"])
            yield key + tag + "Hi", lambda d, m: txt(row(d)[reading]["controls_p975"])
            yield key + tag + "NotBelow", lambda d, m: str(row(d)[reading]["at_or_above_the_score"])
            yield key + tag + "NotBelowLo", lambda d, m: pc(row(d)[reading]["wilson95"][0])
            yield key + tag + "NotBelowHi", lambda d, m: pc(row(d)[reading]["wilson95"][1])
        if g == "GSE106474":                                  # the Xenopus series names no unit
            yield key + "SampleTau", lambda d, m: txt(row(d)["trend_over_units"]["tau"])
            yield key + "SampleP", lambda d, m: pval(row(d)["trend_over_units"]["p_two_sided"]).replace("$<$", "below ")
    run = lambda m, part: m["checks"][f"GSE106474_{part}"]["run"]  # noqa: E731
    yield "eqsFStemFinderPcs", lambda d, m: run(m, "stemfinder")["pcs"]
    yield "eqsFStemFinderPcsRaw", lambda d, m: run(m, "stemfinder_raw")["pcs"]
    yield "eqsFStemFinderK", lambda d, m: run(m, "stemfinder")["k"]
    yield "eqsFStemFinderMarkers", lambda d, m: run(m, "stemfinder")["n_markers_unique"]
    yield "eqsFidelity", lambda d, m: f"{min(r['blind_checks']['fidelity']['spearman_vs_deposit'] for r in d['rows'].values()):.3f}"
    for o in ("held", "failed"):
        count = lambda d: sum(p["verdict"] == o for p in d["predictions"])  # noqa: E731
        yield f"eqsPred{o.capitalize()}", lambda d, m: str(count(d))
        yield f"eqsPred{o.capitalize()}Word", lambda d, m: word(count(d))
    yield "eqsCommit", lambda d, m: d["locked_at_commit"][:7]


@results(SMOOTHING)
def sets_pooled_over_the_neighbours():
    """eqx: not registered, computed after the result of equal_depth_scores_2 was known, and to be named so in the text. Smooth:
    the sets averaged over StemFinder's neighbours. Formula: the sets in the place of its markers. Raw: at raw depth, four primitives.
    The bare name is the number of sets at or above StemFinder, WilsonLo and WilsonHi its Wilson interval in percent, Hi the sets'
    97.5th percentile. Where the interval holds 2.5 percent the text says "at the boundary": FormulaThree and FormulaJoint."""
    for pre, depth, covs in (("", "at_1000_counts", (("Own", "cell_cycle"), ("Three", "three"), ("Joint", "three_and_cell_cycle"))),
                             ("Raw", "at_raw_depth", (("Joint", "four"),))):
        for name, family in (("Smooth", "averaged_sets"), ("Formula", "formula_on_sets")):
            for tag, cov in covs:
                yield f"eqx{pre}{name}{tag}", lambda d: str(d[depth][family][cov]["at_or_above_the_score"])
                yield f"eqx{pre}{name}{tag}Hi", lambda d: txt(d[depth][family][cov]["controls_p975"])
                yield f"eqx{pre}{name}{tag}WilsonLo", lambda d: pc(d[depth][family][cov]["wilson95"][0])
                yield f"eqx{pre}{name}{tag}WilsonHi", lambda d: pc(d[depth][family][cov]["wilson95"][1])
    yield "eqxSetsPass", lambda d: str(d["trend_over_samples_on_the_cell_cycle_score"]["unsmoothed_sets"]["pass"])
    yield "eqxSmoothSetsPass", lambda d: str(d["trend_over_samples_on_the_cell_cycle_score"]["averaged_sets"]["pass"])
    yield "eqxAvgPrimCs", lambda d: txt(d["on_the_averaged_cell_cycle_score"]["conditional_skill"])
    yield "eqxAvgPrimFloor", lambda d: f"{d['on_the_averaged_cell_cycle_score']['permutation_floor']:.3f}"
    yield "eqxAvgPrimP", lambda d: pval(d["on_the_averaged_cell_cycle_score"]["trend_over_units"]["p_two_sided"]).replace("$<$", "below ")
    yield "eqxRebuildRho", lambda d: txt(d["rebuild"]["stemfinder"]["spearman_with_the_r_score"])
    yield "eqxRebuildRhoRaw", lambda d: txt(d["rebuild"]["stemfinder_raw"]["spearman_with_the_r_score"])
    yield "eqxSwapMarkers", lambda d: txt(d["spearman_with_stage_after_exchange"]["raw graph, 1,000-count markers"])
    yield "eqxSwapGraph", lambda d: txt(d["spearman_with_stage_after_exchange"]["1,000-count graph, raw markers"])
    yield "eqxSwapBothRaw", lambda d: txt(d["spearman_with_stage_after_exchange"]["raw graph, raw markers"])
    yield "eqxSwapBothThin", lambda d: txt(d["spearman_with_stage_after_exchange"]["1,000-count graph, 1,000-count markers"])
    kept = lambda d: d["origins_at_raw_depth_on_the_kept_cells"]["three"]  # noqa: E731
    yield "eqxORIGINSKept", lambda d: txt(kept(d)["conditional_skill"])
    yield "eqxORIGINSKeptHi", lambda d: txt(kept(d)["controls_p975"])
    yield "eqxORIGINSKeptNotBelow", lambda d: str(kept(d)["at_or_above_the_score"])


@results(DRAWS)
def origins_on_further_draws():
    """eqx: not registered. ORIGINS over the samples on new draws of 1,000 counts, and inside the one batch where it falls below its floor."""
    new = lambda d: [v for k, v in d["draws"].items() if k.startswith("new")]  # noqa: E731
    yield "eqxDraws", lambda d: str(len(new(d)))
    yield "eqxDrawsSupported", lambda d: str(sum(v["supported"] for v in new(d)))
    yield "eqxDrawPMin", lambda d: f"{min(v['p_two_sided'] for v in new(d)):.3f}"
    yield "eqxDrawPMax", lambda d: f"{max(v['p_two_sided'] for v in new(d)):.3f}"
    below = lambda d, s: [b for b, v in d["batches"][s].items() if not v["clears"]]  # noqa: E731
    yield "eqxBatchesORIGINSBelow", lambda d: ", ".join(below(d, "origins"))
    yield "eqxBatchesStemFinderBelow", lambda d: str(len(below(d, "stemfinder")))
    yield "eqxBatchORIGINSLow", lambda d: txt(d["batches"]["origins"][below(d, "origins")[0]]["conditional_skill"])
    yield "eqxBatchORIGINSLowFloor", lambda d: f"{d['batches']['origins'][below(d, 'origins')[0]]['permutation_floor']:.3f}"


def equal_depth_rows(november, december, smoothing):
    """The rows of depththreetable as they are, and those of equal_depth_scores_2, series by series. `raw against 1,000` of the
    later rows is in no plan: it comes from the unregistered file and carries a dagger, which the caption has to explain. `cells`
    counts the cells kept at 1,000 counts, while `with stage, raw` is taken over every cell of the series, in all rows."""
    T = [r"\begin{tabular}{llrrrrrrc}", r"\toprule",
         r"series & score & cells & \shortstack{with stage,\\raw} & \shortstack{with stage,\\1,000} & \shortstack{raw against\\1,000} & "
         r"\shortstack{CS,\\1,000} & \shortstack{permutation\\floor} & clears \\", r"\midrule"]
    for g in SERIES:
        rows = [(n, r["cells"], r["spearman_with_stage_raw"], r["spearman_with_stage_at_1000"], f"{r['spearman_raw_score_with_score_at_1000']:.2f}",
                 r["conditional_skill_at_1000"], r["permutation_floor"], r["clears"]) for n, r in november["series"][g].items()]
        for geo, s, n in SCORED_IN_DECEMBER:
            if geo == g:
                r = december["rows"][f"{g}|{s}"]
                agree = f"{smoothing['raw_score_with_score_at_1000'][f'{g}|{s}']:.2f}\\rlap{{$^\\dagger$}}"       # no width: the decimals stay in line
                rows.append((n, r["cells"], r["spearman_with_stage_at_raw_depth"], r["spearman_with_stage"], agree, r["conditional_skill"],
                             r["permutation_floor"], r["clears"]))
        T += [f"{g} & {n} & {cells:,} & {sgn(raw)} & {sgn(thin)} & {agree} & {sgn(cs)} & {floor:.4f} & {yes(clears)} \\\\"
              for n, cells, raw, thin, agree, cs, floor, clears in rows]
    return "\n".join(T + [r"\bottomrule", r"\end{tabular}"])


@results("depth_3.json", EQUAL_DEPTH, SMOOTHING, into="tables")
def equal_depth_table():
    yield "equaldepthtable", equal_depth_rows


@results(EQUAL_DEPTH, SMOOTHING, into="tables")
def december_scores_among_the_sets():
    """Appendix O: ORIGINS and StemFinder among the random sets at 1,000 counts. The last two columns, with a dagger, are not registered."""
    def table(d, smoothing):
        out = []
        for g, s, n in SCORED_IN_DECEMBER:
            r = d["rows"][f"{g}|{s}"]
            with_authors = "with" if r["direction"]["observed"] == r["direction"]["authors"] else "against"
            for i, (_, reading, removed, pooled) in enumerate(READINGS[s]):
                a = r[reading]
                lo, hi = a["wilson95"]
                later = [f"{smoothing['at_1000_counts'][k][pooled]['at_or_above_the_score']}$^\\dagger$" if pooled else "" for k in ("averaged_sets", "formula_on_sets")]
                out.append(" & ".join([*((g, n, with_authors) if i == 0 else ("", "", "")), removed, txt(a["conditional_skill"]), txt(a["controls_p975"]),
                                       f"{a['at_or_above_the_score']} ({pc(lo)} to {pc(hi)})", yes(a["exceeds"]), *later]) + r" \\")
            out.append(r"\addlinespace")
        return "\n".join([r"\begin{tabular}{llllrrlcrr}", r"\toprule",
                          r"series & score & direction & removed & CS & 97.5th & sets at or above & exceeds & \shortstack{averaged\\sets} & \shortstack{sets through\\the formula} \\",
                          r"\midrule", *out[:-1], r"\bottomrule", r"\end{tabular}"])
    yield "depthscorestable", table


CONTROLS_AT_DEPTH = "../../equal_depth_controls/results/equal_depth_controls.json"
MATCHED = "../../matched_controls/results/matched_controls.json"
MATCHED_BLIND = "../../matched_controls/blind_manifest.json"
ROW_ORDER = ("GSE106474", "GSE112294", "GSE223922", "GSE223922b", "GSE113074", "GSE169210")
NOVEMBER = tuple(f"{'specificity' if g in SERIES else 'breadth'}_{g}.json" for g in ROW_ORDER)
DRAW = {"GSE223922b": "second draw"}                           # the name of a data set in a table, where it is not its accession
# macro ending -> (reading, value), for a score among the random sets
AMONG = {"Cs": ("on_primitive", "conditional_skill"), "Hi": ("on_primitive", "controls_p975"), "NotBelow": ("on_primitive", "at_or_above_the_score"),
         "Joint": ("jointly", "conditional_skill"), "JointHi": ("jointly", "controls_p975"), "JointNotBelow": ("jointly", "at_or_above_the_score")}


def below(p):
    return pval(p).replace("$<$", "below ")


# The commit that fixed plan, code and blind files before a label was read. The reruns of 20 December 2026 for CytoTRACE wrote their own into the result file.
PLAN_LOCK = {"eqd": "f838378", "mtc": "f900fe3"}


def prediction_outcomes(d):
    """
    {id: held, failed or part}. A plan scores a prediction once per data set, so these are not the rows of `tally`. The shared rules of December: one
    failed row makes the prediction failed, whatever is void beside it; without one, void rows leave it held on the others only, which is `part`.
    """
    out = {}
    for pid in dict.fromkeys(r["id"] for r in d["predictions"]):
        seen = {r["verdict"] for r in d["predictions"] if r["id"] == pid}
        if seen - {"held", "failed", "void"}:
            raise SystemExit(f"{d['plan']}: no rule for a verdict of {pid}")
        out[pid] = "failed" if "failed" in seen else "held" if seen == {"held"} else "part" if "held" in seen else "void"
    return out


def prediction_counts(pre):
    """Pred: predictions, by id. Rows: their rows, one per prediction and data set."""
    yield f"{pre}PredAllWord", lambda d, *_: word(len(prediction_outcomes(d)))
    for o in ("held", "failed", "part", "void"):
        name = f"{pre}Pred{o.capitalize()}"
        yield name, lambda d, *_: str(list(prediction_outcomes(d).values()).count(o))
        yield f"{name}Word", lambda d, *_: word(list(prediction_outcomes(d).values()).count(o))
    yield f"{pre}Rows", lambda d, *_: str(len(d["predictions"]))
    for o in ("held", "failed", "void"):
        yield f"{pre}Rows{o.capitalize()}", lambda d, *_: str(d["tally"][o])
    yield f"{pre}Commit", lambda d, *_: PLAN_LOCK.get(pre, d["locked_at_commit"][:7])


@results(CONTROLS_AT_DEPTH)
def random_sets_at_equal_depth():
    """eqd: PREREG_equal_depth_controls.md. After the series: nothing for 1,000 counts, Raw for the same cells at raw depth. Then Cs, Hi
    and NotBelow as in eqs, on the declared primitive, and Joint for the three primitives. Rel: split-half Spearman at 1,000 counts, the
    sets' median or a score's. UnitAbove: sets whose trend over units is at or above the score's, with gene count removed."""
    yield from prediction_counts("eqd")
    series = {tag: g for g, tag in TAGS.items()}
    arm = {"": "thinned", "Raw": "raw"}
    every = lambda d: d["data_sets"].values()  # noqa: E731
    staged = lambda d: [e["share"] for g, x in d["data_sets"].items() if g != "GSE169210" for e in x["thinned"]["above_floor"].values()]  # noqa: E731
    for end, pick in (("Min", min), ("Max", max)):
        yield f"eqdShareStaged{end}", lambda d: pc(pick(staged(d)))          # the mouse label is timed in part from transcription
        yield f"eqdBar{end}", lambda d: f"{pick(x['thinned']['controls']['joint']['0.975'] for x in every(d)):.2f}"
        yield f"eqdCountsKept{end}", lambda d: pc(pick(x["fraction_of_counts_kept"]["of_the_kept_cells"] for x in every(d)), 0)
        yield f"eqdRel{end}", lambda d: f"{pick(x['split_half_reliability']['random_sets']['0.5'] for x in every(d)):.2f}"
    for q in ("detected_genes", "pcc_x_degree"):
        yield f"eqdMou{COVARIATES[q]}Pct", lambda d: pc(d["data_sets"]["GSE169210"]["thinned"]["above_floor"][q]["share"])
    for tag in ("F", "W", "Mou"):
        yield f"eqd{tag}Rel", lambda d: f"{d['data_sets'][series[tag]]['split_half_reliability']['random_sets']['0.5']:.2f}"
    for tag in ("F", "W", "Mou", "Sur"):
        yield f"eqd{tag}CytoTRACERel", lambda d: f"{d['data_sets'][series[tag]]['split_half_reliability']['CytoTRACE']:.2f}"
    kept = lambda d, tag: d["data_sets"][series[tag]]["raw"]["cells_kept_per_stage"].values()  # noqa: E731
    yield "eqdXCells", lambda d: f"{d['data_sets']['GSE113074']['thinned']['cells']:,}"
    for tag in ("F", "X", "Sur", "Surb"):
        yield f"eqd{tag}LostPct", lambda d: pc(lost(kept(d, tag)))
    yield "eqdXStagesHalvedWord", lambda d: word(sum(k / n < 0.5 for k, n in kept(d, "X")))
    row = lambda d, tag, a, s: d["data_sets"][series[tag]][arm[a]]["rows"][s]  # noqa: E731
    for tag, a in (("X", ""), ("X", "Raw"), ("Mou", "")):
        yield f"eqd{tag}{a}Dir", lambda d: sgn(row(d, tag, a, "CytoTRACE")["spearman_with_stage"])
    for tag, a, s, ends in (("X", "", "CytoTRACE", "Cs Hi"), ("Mou", "", "CytoTRACE", "Joint JointHi"), ("F", "", "SR", "Cs Hi"), ("F", "", "GCS", "Cs"),
                            ("W", "", "GCS", "Cs"), ("X", "Raw", "SR", "JointNotBelow"), ("Sur", "", "CytoTRACE", "NotBelow"),
                            ("Surb", "", "CytoTRACE", "NotBelow"), ("Sur", "Raw", "CytoTRACE", "NotBelow JointNotBelow"),
                            ("Surb", "Raw", "CytoTRACE", "NotBelow JointNotBelow")):
        for end in ends.split():
            reading, value = AMONG[end]
            yield f"eqd{tag}{a}{s}{end}", lambda d: (str if end.endswith("NotBelow") else txt)(row(d, tag, a, s)[reading][value])
    for tag in ("F", "W"):
        yield f"eqd{tag}CytoTRACESampleTau", lambda d: txt(row(d, tag, "", "CytoTRACE")["trend_over_units"]["tau"])
    for tag, a in (("F", ""), ("W", ""), ("Sur", ""), ("Surb", ""), ("Mou", ""), ("Sur", "Raw"), ("Surb", "Raw")):
        yield f"eqd{tag}{a}CytoTRACESampleP", lambda d: below(row(d, tag, a, "CytoTRACE")["trend_over_units"]["p_two_sided"])
    units = lambda d, tag, a: d["data_sets"][series[tag]][arm[a]]["over_units"]  # noqa: E731
    for tag, a in (("F", ""), ("W", ""), ("Mou", ""), ("F", "Raw"), ("W", "Raw")):
        yield f"eqd{tag}{a}CytoTRACEUnitAbove", lambda d: str(units(d, tag, a)["scores"]["CytoTRACE"]["at_or_above_the_score"])
    for tag in ("F", "W"):
        yield f"eqd{tag}UnitPass", lambda d: str(units(d, tag, "")["sets"]["pass_over_units"]["count"])
    zebrafish = ("GSE106474", "GSE112294", "GSE223922", "GSE223922b")
    ccat = lambda d: [d["data_sets"][g][a]["rows"]["CCAT"]["on_the_other_primitives"]["detected_genes"] for g in zebrafish for a in ("raw", "thinned")]  # noqa: E731
    yield "eqdCCATGcNotBelowMax", lambda d: str(max(r["at_or_above_the_score"] for r in ccat(d)))     # either depth, gene count in place of its own primitive


def lost(kept):
    """The share of cells the cut at 1,000 counts drops, from the pairs (kept, all) of the stages."""
    k, n = map(sum, zip(*kept))
    return 1 - k / n


def november_row(d, november, g, s, reading):
    """A November score among its random sets, with the label of the December rules. The December file holds no number of sets
    at or above a November score, so the number is taken from the percentile in the November file, after a check that both hold the same sets."""
    r = d["data_sets"][g]["november"]["rows"][s][reading]
    joint = "joint_" if reading == "jointly" else ""
    a = november[g]["rows"][s]["vs_controls"]["a1_g200"]
    if a[f"{joint}control_p975"] != r["controls_p975"]:
        raise SystemExit(f"{g}, {s}, {reading}: the November file and equal_depth_controls.json hold different random sets")
    sets = november[g]["controls"]["a1_g200"]["joint"]["conditional_skill"]["n"]
    lo, hi = wilson(round((1 - a[f"{joint}percentile"]) * sets), sets)
    return {**r, "label": "at the boundary" if lo <= 0.025 <= hi else None}


def among_sets(r, count=True):
    """CS / 97.5th percentile of the sets (sets at or above). Bold where the score exceeds, a double dagger where the row is at the boundary."""
    cs = txt(r["conditional_skill"])
    return (f"\\textbf{{{cs}}}" if r["exceeds"] else cs) + f"\\,/\\,{txt(r['controls_p975'])}" + (f" ({r['at_or_above_the_score']:,})" if count else "") + boundary(r)


def boundary(r):
    return r"\rlap{$^\ddagger$}" if r["label"] else ""          # no width: the decimals stay in line


def tabular(columns, head, rows):
    return "\n".join([f"\\begin{{tabular}}{{{columns}}}", r"\toprule", *head, r"\midrule", *rows, r"\bottomrule", r"\end{tabular}"])


def equal_depth_main(d, *november):
    """CytoTRACE on gene count and jointly: November, the same cells at raw depth, 1,000 counts."""
    november, rows = dict(zip(ROW_ORDER, november)), []
    for g in ROW_ORDER:
        x = d["data_sets"][g]
        arms = [x[a]["rows"]["CytoTRACE"] for a in ("raw", "thinned")]
        skills = [among_sets(r, count=False) for reading in ("on_primitive", "jointly")
                  for r in (november_row(d, november, g, "CytoTRACE", reading), *(a[reading] for a in arms))]
        trend = [pval(a["trend_over_units"]["p_two_sided"]) if "trend_over_units" in a else "n/a" for a in arms]
        rows.append(" & ".join([DRAW.get(g, g), *skills, *trend, sgn(arms[1]["spearman_with_stage"]),
                                f"{x['split_half_reliability']['random_sets']['0.5']:.2f}"]) + r" \\")
    return tabular("@{}lcccccccccc@{}", [
        r" & \multicolumn{3}{c}{gene count removed, CS / 97.5th} & \multicolumn{3}{c}{jointly, CS / 97.5th} & \multicolumn{2}{c}{trend over units, $p$} & & \\",
        r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-9}",
        r"series & \shortstack{November,\\all cells} & \shortstack{same cells,\\raw depth} & \shortstack{1,000\\counts} & \shortstack{November,\\all cells} & "
        r"\shortstack{same cells,\\raw depth} & \shortstack{1,000\\counts} & raw & \shortstack{1,000\\counts} & \shortstack{$\rho$ with\\stage} & "
        r"\shortstack{split-\\half} \\"], rows)


def equal_depth_cells(d):
    """What the cut at 1,000 counts costs and what a value is worth there. One column per data set: 16 columns would not fit the page."""
    sets = [d["data_sets"][g] for g in ROW_ORDER]
    stages = [list(x["raw"]["cells_kept_per_stage"].values()) for x in sets]
    two = lambda v: "n/a" if v is None else f"{v:.2f}"  # noqa: E731
    half = [x["split_half_reliability"] for x in sets]
    pair = lambda x, a, b: f"{txt(x['raw']['spearman_among_primitives'][f'{a}|{b}'], 2)} / {txt(x['thinned']['spearman_among_primitives'][f'{a}|{b}'], 2)}"  # noqa: E731
    line = lambda label, cells: " & ".join([label, *cells]) + r" \\"  # noqa: E731
    title = lambda text: [r"\addlinespace", f"\\multicolumn{{7}}{{@{{}}l@{{}}}}{{{text}}} \\\\"]  # noqa: E731
    x_stages = ", ".join(pc(k / n) for k, n in stages[ROW_ORDER.index("GSE113074")])
    names = (("CytoTRACE", "CytoTRACE"), ("GCS", "its signature (GCS)"), ("SR", "SR"), ("CCAT", "CCAT"), ("MCE", "MCE"),
             ("detected_genes", "gene count"), ("pcc_x_degree", "PCC"), ("shannon_entropy", "Shannon"))
    return tabular("@{}lrrrrrr@{}", [line("", [DRAW.get(g, g) for g in ROW_ORDER])], [
        line("cells kept", [f"{x['thinned']['cells']:,}" for x in sets]),
        line(r"cells lost, \%", [pc(lost(s)) for s in stages]),
        line(r"smallest share of a stage kept, \%", [pc(min(k / n for k, n in s)) for s in stages]),
        line(r"counts kept, \%", [pc(x["fraction_of_counts_kept"]["of_the_kept_cells"]) for x in sets]),
        *title("split-half reliability at 1,000 counts"),
        line("random sets, median", [two(h["random_sets"]["0.5"]) for h in half]),
        line("random sets, quartiles", [f"{two(h['random_sets']['0.25'])} to {two(h['random_sets']['0.75'])}" for h in half]),
        *(line(label, [two(h.get(k)) for h in half]) for k, label in names),
        *title("Spearman correlation of two primitives on the cells kept, raw depth / 1,000 counts"),
        *(line(label, [pair(x, a, b) for x in sets]) for a, b, label in (
            ("detected_genes", "pcc_x_degree", "gene count, PCC"), ("detected_genes", "shannon_entropy", "gene count, Shannon"),
            ("pcc_x_degree", "shannon_entropy", "PCC, Shannon"))),
        *title(f"GSE113074, cells kept at each of its {word(len(stages[ROW_ORDER.index('GSE113074')]))} stages, \\%: {x_stages}")])


def equal_depth_shares(d):
    """The share of 200 random sets above the permutation floor. The double dagger marks a share whose interval contains one half."""
    def cell(e):
        lo, hi = e["wilson95"]
        return f"{pc(e['share'])} ({pc(lo)} to {pc(hi)})" + (r"\rlap{$^\ddagger$}" if e["reading"] == "undecided" else "")
    return tabular("@{}lcccccc@{}", [
        r" & \multicolumn{2}{c}{gene count} & \multicolumn{2}{c}{PCC(x, degree)} & \multicolumn{2}{c}{Shannon entropy} \\",
        r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-7}",
        "series" + r" & same cells, raw & 1,000 counts" * 3 + r" \\"],
        [" & ".join([DRAW.get(g, g), *(cell(d["data_sets"][g][a]["above_floor"][q]) for q in ("detected_genes", "pcc_x_degree", "shannon_entropy")
                                       for a in ("raw", "thinned"))]) + r" \\" for g in ROW_ORDER])


# The raw arm differs from November in the cells and, jointly, in library size, which is no covariate there. On one primitive only the cells are left.
CAUSES = {"on_primitive": {"none": "none", "depth": "depth", "the cell filter or the missing fourth primitive": "cells"},
          "jointly": {"none": "none", "depth": "depth", "the cell filter or the missing fourth primitive": "cells or 4th"}}


def equal_depth_scores(d, *november):
    """Every score of the plan among the random sets, on its declared primitive and jointly."""
    november, rows = dict(zip(ROW_ORDER, november)), []
    for g in ROW_ORDER:
        x = d["data_sets"][g]
        for i, (s, thin) in enumerate(x["thinned"]["rows"].items()):
            way = "$<$0.1" if abs(thin["spearman_with_stage"]) < 0.1 else "with" if thin["direction"]["an_exceedance_is_support"] else "against"
            for reading, removed in (("on_primitive", PRIM[thin["primitive"]]), ("jointly", "jointly")):
                first = reading == "on_primitive"
                rows.append(" & ".join([DRAW.get(g, g) if first and i == 0 else "", *((s, way) if first else ("", "")), removed,
                                        among_sets(november_row(d, november, g, s, reading), count=False),
                                        among_sets(x["raw"]["rows"][s][reading]), among_sets(thin[reading]),
                                        CAUSES[reading][x["changes"][f"{s}|{reading}"]], f"{x['split_half_reliability'][s]:.2f}" if first else ""]) + r" \\")
        rows.append(r"\addlinespace")
    return tabular("@{}llllllllr@{}", [
        r" & & & & \multicolumn{3}{c}{CS / 97.5th (sets at or above)} & & \\", r"\cmidrule(lr){5-7}",
        r"series & score & direction & removed & November & same cells, raw & 1,000 counts & change & \shortstack[r]{split-\\half} \\"], rows[:-1])


def equal_depth_units(d):
    """Random sets and scores over the units with gene count removed, at both depths. p is that of CytoTRACE's registered test on 100,000
    permutations; its tau is the one in the CytoTRACE column, since both count the same pairs of units."""
    noun, rows = {g: n for g, _, n in DESCRIBED}, []
    for g in UNIT_SERIES:
        for a, depth in (("raw", "raw"), ("thinned", "1,000")):
            x = d["data_sets"][g][a]
            s, t = x["over_units"]["sets"], x["rows"]["CytoTRACE"]["trend_over_units"]
            scores = [x["over_units"]["scores"].get(n) for n in ("CytoTRACE", "GCS", "SR", "CCAT", "MCE")]
            rows.append(" & ".join([DRAW.get(g, g) if a == "raw" else f"{t['samples_in_tested_batches']} {noun[g.rstrip('b')]}", depth,
                                    str(s["pass_over_units"]["count"]), str(s["supported_in_either_direction"]["count"]), txt(s["tau"]["0.975"]),
                                    *("n/a" if r is None else f"{txt(r['tau'])} ({r['at_or_above_the_score']}){boundary(r)}" for r in scores),
                                    pval(t["p_two_sided"])]) + r" \\")
        rows.append(r"\addlinespace")
    return tabular("@{}llrrrrrrrrr@{}", [
        r" & & \multicolumn{3}{c}{random sets} & \multicolumn{5}{c}{$\tau$ (sets at or above it)} & \\", r"\cmidrule(lr){3-5}\cmidrule(lr){6-10}",
        r"series, units & counts & pass & \shortstack[r]{either\\sign} & \shortstack[r]{$\tau$,\\97.5th} & CytoTRACE & GCS & SR & CCAT & MCE & \shortstack[r]{CytoTRACE,\\$p$} \\"], rows[:-1])


@results(CONTROLS_AT_DEPTH, *NOVEMBER, into="tables")
def equal_depth_control_tables():
    yield "eqdmaintable", equal_depth_main
    yield "eqdcellstable", lambda d, *_: equal_depth_cells(d)
    yield "eqdsharestable", lambda d, *_: equal_depth_shares(d)
    yield "eqdrowstable", equal_depth_scores
    yield "eqdunitstable", lambda d, *_: equal_depth_units(d)


PIPELINE_SERIES = ("GSE106474", "GSE112294", "GSE223922")


@results(MATCHED, MATCHED_BLIND)
def sets_matched_to_the_signature():
    """mtc: PREREG_matched_controls.md. Sig: CytoTRACE's gene-count signature among 1,000 sets of equally expressed and detected genes. Ct:
    CytoTRACE among 150 of them in its own pipeline. Cs, Hi, Med and NotBelow on gene count, after Joint on four primitives: the skill, the
    sets' 97.5th percentile and median, the number at or above. Share: matched sets above the permutation floor on gene count."""
    for tag, row, among in (("Sig", "signature", tuple(TAGS)), ("Ct", "CytoTRACE", PIPELINE_SERIES)):
        for g in among:
            for joint, cond in (("", "gene_count"), ("Joint", "joint")):
                key, of = f"mtc{TAGS[g]}{tag}{joint}", lambda d: d["data_sets"][g]["rows"][row][cond]
                yield key + "Cs", lambda d, m: txt(of(d)["conditional_skill"])
                yield key + "Hi", lambda d, m: txt(of(d)["controls_p975"])
                yield key + "Med", lambda d, m: txt(of(d)["controls_median"])
                yield key + "NotBelow", lambda d, m: f"{of(d)['at_or_above_the_score']:,}"
    for g, tag in TAGS.items():
        yield f"mtc{tag}SharePct", lambda d, m: pc(d["data_sets"][g]["above_floor"]["share"])
        yield f"mtc{tag}ShareLo", lambda d, m: pc(d["data_sets"][g]["above_floor"]["wilson95"][0])
        yield f"mtc{tag}ShareHi", lambda d, m: pc(d["data_sets"][g]["above_floor"]["wilson95"][1])
    # The plan calls a data set adequately matched within 10 percent on both measures; the rows of the others are void. Good: the former, Poor: the latter.
    good = lambda d: {g: x for g, x in d["data_sets"].items() if x["balance"]["adequate"]}  # noqa: E731
    poor = lambda d: {g: x for g, x in d["data_sets"].items() if not x["balance"]["adequate"]}  # noqa: E731
    balance = lambda m: [c["balance"] for c in m["checks"].values() if c["balance"]["adequate"]]  # noqa: E731
    yield "mtcGoodWord", lambda d, m: word(len(good(d)))
    yield "mtcPoorWord", lambda d, m: word(len(poor(d)))
    yield "mtcBalanceMax", lambda d, m: f"{max(abs(b[k]['difference_percent']) for b in balance(m) for k in ('detection_rate', 'mean_expression')):.1f}"
    for end, pick in (("Min", min), ("Max", max)):
        yield f"mtcPoorExpr{end}", lambda d, m: f"{pick(-x['balance']['mean_expression']['difference_percent'] for x in poor(d).values()):.0f}"
    for end, pick in (("Min", min), ("Max", max)):
        yield f"mtcShare{end}", lambda d, m: pc(pick(x["above_floor"]["share"] for x in good(d).values()))
        yield f"mtcCommon{end}", lambda d, m: pc(pick(b["median_share_of_genes_two_sets_have_in_common"] for b in balance(m)))      # where the matching is adequate
    sets = lambda d, row: one(v["controls"] for x in d["data_sets"].values() for v in x["rows"][row].values())  # noqa: E731
    yield "mtcSets", lambda d, m: f"{sets(d, 'signature'):,}"
    yield "mtcPipelineSets", lambda d, m: str(sets(d, "CytoTRACE"))
    yield "mtcPipelineZeroUpper", lambda d, m: pc(1 - 0.025 ** (1 / sets(d, "CytoTRACE")))          # exact two-sided bound for no set among them
    for end, pick in (("Min", min), ("Max", max)):
        yield f"mtcPool{end}", lambda d, m: f"{pick(x['balance']['distinct_genes_drawn'] for x in good(d).values()):,}"
    for i, end in enumerate(("Lo", "Hi")):
        yield f"mtcMouSigWilson{end}", lambda d, m: pc(d["data_sets"]["GSE169210"]["rows"]["signature"]["gene_count"]["wilson95"][i])
    yield from prediction_counts("mtc")


def matched_sets(d, *november):
    """The signature and CytoTRACE among matched sets, with the direction each score runs in. `all genes` is the 97.5th percentile of November's
    sets drawn from all genes on the same cells: for CytoTRACE those that passed through its pipeline, which November ran on two series."""
    november, blocks = dict(zip(ROW_ORDER, november)), []
    for row, plain, smoothed in (("signature", "GCS", None), ("CytoTRACE", "CytoTRACE", "a3")):
        lines = []
        for g in (g for g in ROW_ORDER if d["data_sets"][g]["rows"][row]):
            x, nov = d["data_sets"][g], november[g]
            way, cells = x["direction"][row], []
            for cond, cs, p975, cov in (("gene_count", "conditional_skill", "control_p975", "detected_genes"),
                                        ("joint", "conditional_skill_joint", "joint_control_p975", "joint")):
                r = x["rows"][row][cond]
                if r["conditional_skill"] != nov["rows"][plain][cs]:
                    raise SystemExit(f"{g}, {row}, {cond}: matched_controls.json and the November file score different cells")
                sets = nov.get("cytotrace_ablation", {}).get(smoothed) if smoothed else None
                bar = sets[cov]["quantiles"]["0.975"] if sets else None if smoothed else nov["rows"][plain]["vs_controls"]["a1_g200"][p975]
                lo, hi = r["wilson95"]
                cells += [among_sets(r, count=False), f"{r['at_or_above_the_score']:,} ({pc(lo)} to {pc(hi)})", txt(bar) if bar else "n/a"]
            against = "" if way["observed"] == way["authors"] else ", against"
            share = pc(x["above_floor"]["share"]) if row == "signature" else ""
            lines.append(" & ".join([row if not lines else "", DRAW.get(g, g) + ("" if x["balance"]["adequate"] else r"$\dagger$"), sgn(way["spearman_with_stage"]) + against, *cells, share]) + r" \\")
        blocks.append(lines)
    three = r" & CS / 97.5th & sets at or above & \shortstack{all\\genes}"
    return tabular("lllllrllrr", [
        r" & & & \multicolumn{3}{c}{gene count removed} & \multicolumn{3}{c}{four primitives removed} & \\", r"\cmidrule(lr){4-6}\cmidrule(lr){7-9}",
        "score & series & direction" + three * 2 + r" & \shortstack{above\\floor, \%} \\"], [*blocks[0], r"\addlinespace", *blocks[1]])


@results(MATCHED, *NOVEMBER, into="tables")
def matched_control_table():
    yield "mtctable", matched_sets


LIBRARY_REMOVED, MATCHED_AT_DEPTH, LEFT_OUT = (f"../../exploratory_2026_12/results/equal_depth_{s}.json" for s in ("library_size", "matched", "leave_one_out"))


@results(LIBRARY_REMOVED, MATCHED_AT_DEPTH, LEFT_OUT)
def checks_of_equal_depth_controls():
    """eqy: not registered, made after the result of equal_depth_controls was known, and to be named so in the text. Lib: random sets at or above
    CytoTRACE at raw depth with gene count and library size removed, Lo and Hi their Wilson interval in percent. Match: sets matched at 1,000 counts
    to CytoTRACE's signature that reach CytoTRACE on gene count, after Joint on three primitives, after Sig the signature in its place. Loo: the
    trend over the samples of GSE106474 with one of them left out, p and the number of samples without which it is not supported."""
    for tag in ("Sur", "Surb"):
        row = lambda b: b["data_sets"][{"Sur": "GSE223922", "Surb": "GSE223922b"}[tag]]["gene_count_and_library_size"]  # noqa: E731
        yield f"eqyLib{tag}", lambda b, m, o: str(row(b)["at_or_above_the_score"])
        yield f"eqyLib{tag}Lo", lambda b, m, o: pc(row(b)["wilson95"][0])
        yield f"eqyLib{tag}Hi", lambda b, m, o: pc(row(b)["wilson95"][1])
    reach = lambda m, g, score, cond: f"{m['data_sets'][g]['rows'][score][cond]['at_or_above_the_score']:,}"  # noqa: E731
    for g, tag in TAGS.items():
        if tag != "Mou":
            yield f"eqyMatch{tag}", lambda b, m, o: reach(m, g, "CytoTRACE", "gene_count")
            yield f"eqyMatch{tag}Joint", lambda b, m, o: reach(m, g, "CytoTRACE", "joint")
    yield "eqyMatchXSig", lambda b, m, o: reach(m, "GSE113074", "signature", "gene_count")
    yield "eqyMatchBalance", lambda b, m, o: f"{max(abs(x['balance'][k]['difference_percent']) for g, x in m['data_sets'].items() if g != 'GSE169210' for k in ('detection_rate', 'mean_expression')):.1f}"
    left = lambda o: o["data_sets"]["GSE106474"]["without_sample"].values()  # noqa: E731
    yield "eqyLooMin", lambda b, m, o: f"{min(t['p_two_sided'] for t in left(o)):.3f}"
    yield "eqyLooMax", lambda b, m, o: f"{max(t['p_two_sided'] for t in left(o)):.3f}"
    yield "eqyLooFailed", lambda b, m, o: str(sum(not t["supported"] for t in left(o)))
    yield "eqyLooSamples", lambda b, m, o: str(len(left(o)))


THROUGH_PIPELINE = "../../exploratory_2026_12/results/equal_depth_pipeline.json"


@results(THROUGH_PIPELINE)
def smoothed_sets_at_equal_depth():
    """eqz: not registered, made after the result of equal_depth_controls was known, and to be named so in the text. At 1,000 counts the first
    Sets random sets passed through CytoTRACE's own pipeline. After the series: the number that reach CytoTRACE with gene count removed, after
    Joint with three primitives removed; Cs CytoTRACE's own conditional skill; Hi the 97.5th percentile of the sets; Raw and RawHi the same
    sets before the pipeline."""
    at = lambda d, g, part, cond: d["data_sets"][g][part][cond]  # noqa: E731
    yield "eqzSets", lambda d: f"{d['sets']:,}"
    for g, tag in TAGS.items():
        for end, cond in (("", "gene_count"), ("Joint", "joint")):
            yield f"eqz{tag}{end}", lambda d: str(at(d, g, "in_its_pipeline", cond)["at_or_above_the_score"])
            yield f"eqz{tag}{end}Hi", lambda d: txt(at(d, g, "in_its_pipeline", cond)["controls_p975"])
            yield f"eqz{tag}{end}Raw", lambda d: str(at(d, g, "same_sets_unsmoothed", cond)["at_or_above_the_score"])
            yield f"eqz{tag}{end}Cs", lambda d: txt(at(d, g, "in_its_pipeline", cond)["conditional_skill"])
            yield f"eqz{tag}{end}RawHi", lambda d: txt(at(d, g, "same_sets_unsmoothed", cond)["controls_p975"])


def smoothed_sets_rows(d):
    """CytoTRACE / 97.5th percentile (sets at or above it), the sets before and after the pipeline, on gene count and jointly."""
    rows = [" & ".join([DRAW.get(g, g), *(among_sets(d["data_sets"][g][part][cond]) for cond in ("gene_count", "joint")
                                          for part in ("same_sets_unsmoothed", "in_its_pipeline"))]) + r" \\" for g in ROW_ORDER]
    return tabular("lllll", [r" & \multicolumn{2}{c}{gene count removed} & \multicolumn{2}{c}{three primitives removed} \\", r"\cmidrule(lr){2-3}\cmidrule(l){4-5}",
                             r"series & sets as drawn & sets in its pipeline & sets as drawn & sets in its pipeline \\"], rows)


@results(THROUGH_PIPELINE, into="tables")
def smoothed_sets_table():
    yield "eqztable", smoothed_sets_rows


R_CHECK = "../../cytotrace_r_check/results/"


@results(R_CHECK + "compare.json")
def port_against_the_r_function():
    """rck: CytoTRACE as the paper computed it until 20 December 2026, and as it computes it now, against the authors' R function on the same cells."""
    yield "rckChunks", lambda d: str(len(d["rows"]))
    yield "rckDataSets", lambda d: word(len({r["series"] for r in d["rows"]}))
    for name, key in (("Old", "port"), ("Now", "corrected"), ("OldGcs", "port_gcs"), ("NoCensus", "without_census"), ("ExpMean", "exponential_mean")):
        yield f"rck{name}Min", lambda d, k=key: f"{min(r[k] for r in d['rows']):.2f}" if k != "corrected" else f"{min(r[k] for r in d['rows']):.5f}"
        yield f"rck{name}Max", lambda d, k=key: f"{max(r[k] for r in d['rows']):.2f}" if k != "corrected" else f"{max(r[k] for r in d['rows']):.5f}"
        yield f"rck{name}Median", lambda d, k=key: f"{d['median'][k]:.2f}" if k != "corrected" else f"{d['median'][k]:.5f}"


R_ORDER = (("GSE106474", "all"), ("GSE112294", "all"), ("GSE223922", "all"), ("GSE223922b", "all"), ("GSE113074", "all"), ("GSE169210", "all"),
           ("GSE106474", "thinned"), ("GSE112294", "thinned"), ("GSE223922", "thinned"), ("GSE223922b", "thinned"), ("GSE113074", "thinned"), ("GSE169210", "thinned"))


def correction_rows(d):
    """Before and after, for the values of CytoTRACE that the main text rests on. Bold: above the 97.5th percentile of the 1,000 random sets."""
    def cell(r):
        v = f"{sgn(r['conditional_skill'])} ({r['at_or_above_the_score']:,})"
        return (f"\\textbf{{{v}}}" if r["exceeds"] else v) + boundary(r)
    out, last = [], None
    for g, arm in R_ORDER:
        x = d["data_sets"][g][arm]["CytoTRACE"]
        if arm != last:
            out.append((r"\multicolumn{9}{l}{\emph{" + ("raw depth, all cells" if arm == "all" else "1,000 counts per cell") + r"}} \\"))
            last = arm
        o, n = x["port"], x["r_steps"]
        p = [pval(r["trend_over_units"]["p_two_sided"]) if "trend_over_units" in r else "n/a" for r in (o, n)]
        name = r"\quad second draw" if g.endswith("b") else g
        out.append(f"{name} & {x['spearman_port_with_r_steps']:.2f} & {sgn(o['spearman_with_stage'])} & {sgn(n['spearman_with_stage'])} & "
                   f"{cell(o['on_gene_count'])} & {cell(n['on_gene_count'])} & {cell(o['jointly'])} & {cell(n['jointly'])} & {p[0]} / {p[1]} \\\\")
    head = (r" & same & \multicolumn{2}{c}{Spearman with stage} & \multicolumn{2}{c}{on gene count} & \multicolumn{2}{c}{jointly} & trend over \\" "\n"
            r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}" "\n"
            r"series & order & before & now & before & now & before & now & units, $p$ \\")
    return "%\n\\begin{tabular}{lrrrrrrrr}\n\\toprule\n" + head + "\n\\midrule\n" + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}"


@results(R_CHECK + "impact.json")
def random_sets_that_reach_cytotrace():
    """rck, then the series: random sets at or above CytoTRACE at raw depth on all cells, with gene count removed, and after Joint with the four
    primitives removed; after Old the same for the port of before."""
    for g, tag in TAGS.items():
        for end, where in (("", "on_gene_count"), ("Joint", "jointly")):
            for old, who in (("", "r_steps"), ("Old", "port")):
                yield f"rck{tag}{end}{old}NotBelow", lambda d, g=g, w=where, k=who: f"{d['data_sets'][g]['all']['CytoTRACE'][k][w]['at_or_above_the_score']:,}"
    for end, arm in (("", "all"), ("Thin", "thinned")):
        yield f"rckSame{end}Min", lambda d, a=arm: f"{min(x[a]['CytoTRACE']['spearman_port_with_r_steps'] for x in d['data_sets'].values()):.2f}"
        yield f"rckSame{end}Max", lambda d, a=arm: f"{max(x[a]['CytoTRACE']['spearman_port_with_r_steps'] for x in d['data_sets'].values()):.2f}"


@results(R_CHECK + "changed_outcomes.json")
def outcomes_the_correction_turned():
    """rckTurned: predictions of 22 November that had held on the port and fail on the corrected score. rckMtc: matched sets that had reached CytoTRACE."""
    yield "rckLibSurNotBelow", lambda d: str(d["before_on_unregistered_checks"]["library_size_removed_too"]["GSE223922"])
    yield "rckEqzXNotBelow", lambda d: str(d["before_on_unregistered_checks"]["sets_in_its_pipeline_at_1000_counts"]["GSE113074"]["gene_count"])
    yield "rckMtcSurNotBelow", lambda d: str(d["matched_sets_at_or_above_cytotrace_before"]["GSE223922"]["gene_count"])
    yield "rckTurnedWord", lambda d: word(sum(v == ["held", "failed"] for f, rows in d["files"].items() if "specificity" in f for k, v in rows.items() if k.endswith("/outcome")))


@results(R_CHECK + "supplement.json", "specificity_GSE106474.json")
def exact_p_and_the_best_match():
    """rckExact: the exact permutation p of CytoTRACE's trend over the samples of GSE106474. rckCeil: by how many percent the 200 most expressed genes
    outside the signature fall short of its mean expression, over the data sets whose matched sets the plan calls inadequate."""
    yield "rckExactF", lambda d, z: pval(d["exact_p"]["GSE106474"]["exact_p"])
    ps = lambda d, z: [d["exact_p"]["GSE106474"]["exact_p"] if n == "CytoTRACE" else z["rows"][n]["sample_test"]["p_two_sided"] for n in ORDER]  # noqa: E731
    yield "rckExactFHolm", lambda d, z: pval(dict(zip(ORDER, holm(ps(d, z))))["CytoTRACE"])
    for end, pick in (("Min", min), ("Max", max)):
        yield f"rckCeil{end}", lambda d, z: f"{pick(x['best_falls_short_percent'] for x in d['ceiling'].values()):.0f}"


@results(R_CHECK + "inside_batches.json")
def matched_sets_inside_batches():
    """rckInsideF: the most matched sets, over the batches of GSE106474 and both conditions, that reach CytoTRACE on the cells of one batch alone."""
    yield "rckInsideF", lambda d: str(max(g[c]["at_or_above_the_score"] for g in d["inside"]["GSE106474"]["groups"].values() if g["read"] for c in ("gene_count", "joint")))


@results(R_CHECK + "impact.json", into="tables")
def correction_table():
    yield "rcktable", correction_rows


TRAINED = "../../cytotrace2_staged/results/cytotrace2_staged.json"


@results(TRAINED)
def trained_score_on_mouse():
    """ctt: PREREG_cytotrace2_staged.md, GSE169210, the one series in species. The other four carry no prediction and stand in the table only."""
    yield from prediction_counts("ctt")
    m = lambda d: d["data_sets"]["GSE169210"]  # noqa: E731
    yield "cttMouGenes", lambda d: f"{m(d)['blind']['matched_genes']:,}"
    yield "cttMouCounts", lambda d: pc(m(d)["blind"]["share_of_counts_reaching_the_model"])
    yield "cttMouStage", lambda d: txt(m(d)["score"]["spearman_with_stage"])
    yield "cttMouFloor", lambda d: f"{m(d)['score']['permutation_floor']:.3f}"
    for tag, reading in (("", "gene_count"), ("Joint", "joint")):
        yield f"cttMou{tag}Cs", lambda d: txt(m(d)["score"][reading]["conditional_skill"])
        yield f"cttMou{tag}Hi", lambda d: txt(m(d)["score"][reading]["controls_p975"])
        yield f"cttMou{tag}NotBelow", lambda d: f"{m(d)['score'][reading]['at_or_above_the_score']:,}"
    yield "cttMouTau", lambda d: txt(m(d)["score"]["trend"]["tau"])
    yield "cttMouP", lambda d: pval(m(d)["score"]["trend"]["p_two_sided"]).replace("$<$", "below ")
    yield "cttMouPreJointCs", lambda d: txt(m(d)["pre_knn"]["joint"]["conditional_skill"])


def trained_score_rows(d):
    """The series in species above the line, the four others below it. Those carry no prediction, so nothing in their rows is bold."""
    def row(g):
        x = d["data_sets"][g]
        s, plain = x["score"], x["family"] != "in species"
        cells = [re.sub(r"\\textbf\{(.*?)\}", r"\1", c) if plain else c for c in (among_sets(s["gene_count"]), among_sets(s["joint"]))]
        return " & ".join([g, f"{x['blind']['matched_genes']:,}", pc(x["blind"]["share_of_counts_reaching_the_model"]), sgn(s["spearman_with_stage"]),
                           *cells, f"{txt(s['trend']['tau'])} ({pval(s['trend']['p_two_sided'])})" if s.get("trend") else "n/a"]) + r" \\"
    inside = [g for g, x in d["data_sets"].items() if x["family"] == "in species"]
    others = [g for g in ROW_ORDER if g in d["data_sets"] and g not in inside]
    return tabular("lrrrllr", [r"series & genes & counts, \% & with stage & gene count removed & four primitives removed & trend, $\tau$ ($p$) \\"],
                   [*map(row, inside), r"\midrule", *map(row, others)])


@results(TRAINED, into="tables")
def trained_score_table():
    yield "ctttable", trained_score_rows


FLOOR_ALL = "../../floor_all_sets/results/floor_all_sets.json"
PLANS_OF_DECEMBER = (UNIT_LEVEL, EQUAL_DEPTH, CONTROLS_AT_DEPTH, MATCHED, TRAINED, FLOOR_ALL)          # those of 19 December 2026


@results(*PLANS_OF_DECEMBER)
def plans_of_december():
    """decPlan: the plans of 19 December, not their predictions: the shared rules say that held and failed predictions are counted per plan
    and are not added up across plans."""
    yield "decPlanAllWord", lambda *d: word(len(d))
    yield "decPlanFailedWord", lambda *d: word(sum("failed" in prediction_outcomes(x).values() for x in d))


@results(FLOOR_ALL)
def permutation_floor_on_all_sets():
    """flr: PREREG_floor_all_sets.md, the share of random sets above their own permutation floor, one primitive at a time. Without a word
    for all sets, with New for those that had no floor before, on which the predictions are scored. A cell is a data set and a primitive."""
    yield from (m for m in prediction_counts("flr") if "Rows" not in m[0])
    names = {"detected_genes": "gene count", "pcc_x_degree": "PCC(x, degree)", "shannon_entropy": "Shannon entropy", "log10_library_size": "library size"}
    cell = lambda d, g, q, part="all": d["data_sets"][g]["by_primitive"][q][part]  # noqa: E731
    yield "flrSets", lambda d: f"{one({cell(d, g, q)['sets'] for g in TAGS if g != 'GSE113074' for q in COVARIATES}):,}"
    for part, word_for in (("all", ""), ("new", "New")):
        for g, tag in TAGS.items():
            yield f"flr{tag}{word_for}Sets", lambda d: f"{one({cell(d, g, q, part)['sets'] for q in COVARIATES}):,}"
            for q, c in COVARIATES.items():
                yield f"flr{tag}{c}{word_for}Count", lambda d: str(cell(d, g, q, part)["above"])
                yield f"flr{tag}{c}{word_for}Pct", lambda d: pc(cell(d, g, q, part)["share"])
                yield f"flr{tag}{c}{word_for}Lo", lambda d: pc(cell(d, g, q, part)["wilson95"][0])
                yield f"flr{tag}{c}{word_for}Hi", lambda d: pc(cell(d, g, q, part)["wilson95"][1])
    groups = {**{tag: (g,) for g, tag in TAGS.items()}, "Zebra": ("GSE106474", "GSE112294", "GSE223922", "GSE223922b")}
    for end, pick in (("Min", min), ("Max", max)):
        for tag, series in groups.items():
            yield f"flr{tag}{end}", lambda d: pc(pick(cell(d, g, q)["share"] for g in series for q in COVARIATES))
        at = lambda d: pick(((g, q) for g in d["data_sets"] for q in COVARIATES), key=lambda k: cell(d, *k)["share"])  # noqa: E731
        yield f"flr{end}Pct", lambda d: pc(cell(d, *at(d))["share"])
        yield f"flr{end}Series", lambda d: at(d)[0]
        yield f"flr{end}Covariate", lambda d: names[at(d)[1]]
    for tag, key in (("", "all"), ("NoMouse", "without_the_mouse_series")):
        kinds = lambda d: d["for_the_paper"][key]  # noqa: E731
        yield f"flr{tag}Cells", lambda d: str(kinds(d)["cells"])
        for name, reading in (("Above", "above one half"), ("Undecided", "undecided"), ("Below", "below one half")):
            yield f"flr{tag}{name}", lambda d: str(kinds(d)[f"number {reading}"])
            yield f"flr{tag}{name}Word", lambda d: word(kinds(d)[f"number {reading}"])
    once = lambda d: [cell(d, g, q)["reading"] for g in TAGS if g not in ("GSE169210", "GSE223922b") for q in COVARIATES]  # noqa: E731
    yield "flrOneDrawCells", lambda d: str(len(once(d)))                        # without mouse, and GSE223922 counted once
    yield "flrOneDrawAbove", lambda d: str(once(d).count("above one half"))
    said = lambda cells: " and ".join(f"{names[q]} on {g}" for g, q in (x.split("|") for x in cells)) or "none"  # noqa: E731
    yield "flrUndecidedCells", lambda d: said(d["for_the_paper"]["all"]["undecided"])
    yield "flrBelowCells", lambda d: said(d["for_the_paper"]["all"]["below one half"])


def floor_on_all_sets_rows(d):
    """Three lines per data set: the sets that November read, the new ones and all. A double dagger: the interval contains one half.
    A dagger: it lies below one half."""
    mark = {"above one half": "", "undecided": r"\rlap{$^\ddagger$}", "below one half": r"\rlap{$^\dagger$}"}
    rows = []
    for g in ROW_ORDER:
        x = d["data_sets"][g]
        if not x["pooled_with_november"]:
            raise SystemExit(f"{g}: the first floors did not return the November values, so its sets are not pooled and the table needs another form")
        new, every = ({q: x["by_primitive"][q][part] for q in COVARIATES} for part in ("new", "all"))
        first = {q: {"sets": every[q]["sets"] - new[q]["sets"], "above": every[q]["above"] - new[q]["above"]} for q in COVARIATES}
        for said, part in (("November", first), ("new", new), ("all", every)):
            cells = []
            for r in part.values():
                lo, hi = wilson(r["above"], r["sets"])
                kind = "above one half" if lo > 0.5 else "below one half" if hi < 0.5 else "undecided"
                if r.get("reading", kind) != kind:
                    raise SystemExit(f"{g}: the reading in the file is not that of its interval")
                cells.append(f"{r['above']}: {pc(r['above'] / r['sets'])} ({pc(lo)} to {pc(hi)}){mark[kind]}")
            rows.append(" & ".join([DRAW.get(g, g) if said == "November" else "", said, f"{one({r['sets'] for r in part.values()}):,}", *cells]) + r" \\")
        rows.append(r"\addlinespace")
    return tabular("llrllll", [r"series & \multicolumn{2}{l}{random sets} & gene count & PCC(x, degree) & Shannon entropy & library size \\"], rows[:-1])


@results(FLOOR_ALL, into="tables")
def floor_on_all_sets_table():
    yield "flrtable", floor_on_all_sets_rows


CELL_FLOOR = "../../unit_level_controls/results/unit_level_controls_cell_floor.json"


@results(UNIT_LEVEL, CELL_FLOOR, into="tables")
def cells_against_units_table():
    """The table that PREREG_unit_level_controls.md asks for: above the floor over cells or not, by passing over units or not."""
    yield "cellunittable", cells_against_units_rows


@results(UNIT_LEVEL, CELL_FLOOR)
def sets_without_a_stored_floor():
    yield "flrCrossLeftOut", lambda units, crossed: str(one({x["above_the_floor_on_all_sets"]["sets"] - x["sets_with_a_stored_floor"]
                                                             for x in crossed["by_data_set_and_primitive"].values()}))


def cells_against_units_rows(units, crossed):
    rows = []
    for g in UNIT_SERIES:
        for q, name in (("detected_genes", "gene count"), ("pcc_x_degree", "PCC(x, degree)")):
            x, sets = crossed["by_data_set_and_primitive"][f"{g}|{q}"], units["data_sets"][g]["by_primitive"][q]["sets"]
            every = x["above_the_floor_on_all_sets"]
            four = [x[k] for k in ("above_the_floor_and_pass", "above_the_floor_only", "pass_only", "neither")]
            if not x["available"] or sum(four) != x["sets_with_a_stored_floor"]:
                raise SystemExit(f"{g}, {q}: the two-by-two count does not add up to its sets")
            rows.append(" & ".join([DRAW.get(g, g) if q == "detected_genes" else "", name, f"{every['sets']:,}", f"{every['above']:,}",
                                    f"{sets['pass_over_units']['count']:,}", str(sum(four)), *map(str, four)]) + r" \\")
    return tabular("llrrrrrrrr", [r"series & removed & sets & \shortstack[r]{above the\\floor over\\cells} & \shortstack[r]{pass\\over\\units} & "
                                  r"\shortstack[r]{sets with\\a stored\\floor} & both & \shortstack[r]{cells\\only} & \shortstack[r]{units\\only} & neither \\"], rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d, perm, batch, cal = load()
    rows = scorecard(d, perm, batch)
    write_scorecard_md(rows)
    out = Path(a.out)
    tab = tables(d, rows, cal)
    tex, raw = numbers(d, rows, cal)
    (HERE / "results" / "numbers.json").write_text(json.dumps(raw, indent=1, sort_keys=True))
    more_tex, record, missing = registered("numbers", set(raw))
    more_tab, _, missing_tab = registered("tables", set(raw) | set(record) | set(re.findall(r"\\newcommand\{\\(\w+)\}", tab)))
    (out / "generated_numbers.tex").write_text(tex + more_tex)
    (out / "generated_tables.tex").write_text(tab + more_tab)
    (HERE / "results" / "numbers_registry.json").write_text(json.dumps(record, indent=1) + "\n")
    print((HERE / "results" / "SCORECARD.md").read_text())
    print(f"{len(raw)} macros of 22 November 2026, {len(record)} from the registry")
    for f in dict.fromkeys(missing + missing_tab):
        print(f"missing: results/{f}; a build that uses one of its macros stops with an error", file=sys.stderr)


if __name__ == "__main__":
    main()
