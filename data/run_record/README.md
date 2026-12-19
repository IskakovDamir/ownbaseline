# Frozen run record

The run artefacts the paper's figures are drawn from, committed verbatim so a
clone can regenerate every figure without re-running a score.

Nothing here is computed by this directory. Each file is a byte-for-byte copy of
the JSON its experiment script wrote to `$OWNBASELINE_DATA_ROOT/<exp>/results/`
on the run date below. Re-running the experiment writes to the data root, not
here; this copy is the record, and `figures/make_paper_a_figures.py` names the
file and the field behind every number it draws.

| file | written by | run | what it holds |
|---|---|---|---|
| `track2/gate2_conditional_skill.json` | `experiments/track2/code/gate2_run.py` | 2026-07-20 | the fine-ordinal decider: conditional skill of each score against its declared primitive on GSE106474, 39,505 cells, 12-stage Kimmel ordinal, seed 42, both kernels, with bootstrap CIs and the score-primitive Spearman correlations |
| `track4/fix1_mce_ncg_skill.json` | `experiments/track4/code/fix1_ncg_skill.py` | 2026-07-21 | NCG against `PCC(x,degree)` on the shared seed-42 3,000-cell subsample, and MCE's `INCONCLUSIVE-infra` status of that date (MCE has since run: `w5/summary.json`) |
| `w4/c1_gse117498_results.json` | `experiments/w4/scripts/w4_gate2_run.py` | 2026-10-09 | sorted human haematopoiesis (GSE117498): per-population median gene count, per-score marginal gap and conditional skill, AUROC of score and primitive, Kendall tau_b |
| `w4/c2_gse125970_results.json` | `experiments/w4/scripts/w4_gate2_run.py` | 2026-08-29 | human intestine (GSE125970), same fields |
| `atlas_run/per_dataset_results.json` | `experiments/atlas_run/atlas_run.py` | 2026-07-17 | the 23-dataset CytoTRACE 2 probe (Kang replication). Read only to establish that CT2 was measured, on human and mouse datasets, and that GSE106474 is not among its accessions, so Figure 2 can give it a row and no bar. |
| `stemsc/summary.json` | `experiments/stemsc/` | 2026-07-18 | StemSC on the two sorted atlases. Read only to establish that StemSC *was* measured, somewhere other than the staged ordinal, so Figure 2 can give it a row and no bar. |
| `w5/summary.json` | `experiments/w5_new_rows/run_rows.py values` | 2026-10-09 | the four rows added after Qingyang Wang's feedback (MCE, StemFinder, mRNAsi, FitDevo), run as `experiments/w5_new_rows/PREREG.md` and its Amendment 1 register them: per row the cells used, the score-primitive rho, the marginal and conditional tau_b with bootstrap CI, the floor and its source, weighted tau, the joint four-primitive residual and the direction check. A byte-for-byte copy of `experiments/w5_new_rows/results/summary.json` at commit `c26b588`. |
| `w6/direction.json` | `experiments/w6_direction/direction_check.py` | 2026-10-12 | the direction check for the nine rows placed on the zebrafish ordinal, post hoc (`experiments/w6_direction/DEVIATIONS.md`): each score's Spearman with the stages, its authors' polarity and source, whether its marginal ordering runs with it, the registered conditional tau_b and floor, the same residual with the authors' polarity counted positive against the alignment-off floor of the same cell, the null's 2.5th percentile, and the joint four-primitive values under both readings. Figure 2 reads it for its § marks. |

sha256:

    fa45be580147f69eb2c982ff35eaff719b98b48a95907695e179164842d9e3f3  track2/gate2_conditional_skill.json
    885bbc365204f2e5a09a14ca9014310962798138f904d284307dbbb9518896ff  track4/fix1_mce_ncg_skill.json
    081f1577eb3890daab0ff2ae51da09d542fe7c0756070b13234f22189fb294a4  w4/c1_gse117498_results.json
    d7f03f7200799e5a15ba4920590e146b2f60a794c1895fe66e76f6de14961f5f  w4/c2_gse125970_results.json
    568fa45ed0384e3ca5cc590e125b6960a17318693791e9d409e0adf5138e67c8  stemsc/summary.json
    e5b3f5df607271096780708936672fa44d17a2da090b593efff6ef7248a5fb7f  atlas_run/per_dataset_results.json
    647c8ce574de589911ac2020600810e95b010a132e72c81cac714a0af0abc344  w5/summary.json
    341a7ae206087c8521e1c242608f2f6fd001e340ba0e13b11ddbabeff5ed3363  w6/direction.json

The two `w4` files were recomputed under Kendall tau_b at commit `702ed1a`; the
weighted-tau versions they replaced are not used by any figure, because every
figure value in this repository is tau_b.

`w4/c1_gse117498_results.json` was recomputed again on 2026-10-09 with the
broad-gate files' gene names merged into the sorted files' (`load_c1(...,
merge_names=True)`; `experiments/w4/DEVIATIONS.md`). The 2026-08-29 copy, sha256
`1fc503e5ab8fc45ed93b4e63d4b3bf06efa841fb5dabe7cdba9ba8a333f6d6ec`, split 4,137
genes into two columns each; it is in git history, and
`experiments/w4_name_split/NOTE.md` sets every value of the two side by side.
`stemsc/summary.json` is unchanged: StemSC is identical per cell under the merge.

CytoTRACE's rows of `track2/gate2_conditional_skill.json` and `w6/direction.json` were computed again on 20
December 2026 on the steps of the authors' R function (`experiments/cytotrace_r_check`); every other value is the
one of before. The same scripts on the score of the earlier port return the files of before byte for byte or value
by value. Those files, sha256 `1ad8f5eb3523939128b27bd06f03f8e762fb39089a0858ca34b64e2e2af3e852` and
`68d923e34e125c5582c056f52f0e65c7b733d0809e11508800ed1733521b4914`, are in git history. The wording of
`score_provenance` for CytoTRACE in the first file was set by `refresh_appendix.py`, because the script describes the
port. `w4/c1_gse117498_results.json` and `w4/c2_gse125970_results.json` still hold the port's gene-count signature in
their `CT` rows; the corrected values for GSE117498 are in `experiments/cytotrace_r_check/results/sorted_blood.json`.

`OWNBASELINE_RUN_RECORD` overrides this directory. `make_paper_a_figures.py
--crosscheck` additionally re-reads the same fields from
`$OWNBASELINE_DATA_ROOT` and prints the largest disagreement, so a local re-run
can be checked against the record instead of silently replacing it.
