# ORIGINS and StemFinder at equal depth: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: ratified by the author before anything below ran.

Ratified by the author: 2026-12-19 02:02 Almaty time (UTC+5), in writing, on a summary in Russian of all six plans. The full texts were sent with the summary; whether the author read them is not recorded here. The text ratified is that of commit `b94dc90`.

The rules of `../PREREG_common_rules_2026_12.md` are part of this plan.

## The question

`PREREG_depth_3.md` left five audited scores without a value at equal depth: ORIGINS, NCG, dpath, SLICE and StemFinder. Do the two that can be run now keep their direction and their increment at 1,000 counts per cell? NCG, dpath and SLICE stay open and the paper's Limitations name them.

## What is already known

At raw depth ORIGINS rises with stage (Spearman 0.712 on GSE106474, 0.239 on GSE113074), with conditional skill 0.402 and 0.104 on PCC(x, degree); StemFinder rises with stage on GSE106474 (0.445), with conditional skill 0.098 on its cell-cycle score. On the four primitives jointly ORIGINS gives 0.156 against a 97.5th percentile of the random sets of 0.118 on GSE106474 and 0.038 against 0.090 on GSE113074, and StemFinder 0.167 against 0.118. Over samples of GSE106474 ORIGINS is supported and StemFinder is not. Neither was ever computed on a thinned matrix.

## What is computed

Data: ORIGINS on GSE106474 and GSE113074, StemFinder on GSE106474, the series where each was audited. The matrix is the 1,000-count draw of `PREREG_equal_depth_controls.md`, behind the same gate.

Fidelity first, without labels: each runner is applied at raw depth and compared with the deposit's column. It must reach a Spearman correlation of 0.999 (0.99 for StemFinder, whose neighbour graph is approximate). A runner that does not is not used and its rows are void. Each runner is then run once at 1,000 counts with its raw-depth settings. The number of StemFinder markers used is recorded; if it is below 41 of 82, or the score is constant or missing for any cell, its rows are void.

Then, at 1,000 counts: the Spearman correlation with stage; conditional skill on the declared primitive at the same depth (PCC(x, degree) for ORIGINS, StemFinder's own cell-cycle score) with its permutation floor, 200 draws; the place among the 1,000 random sets of the thinned arm on the declared primitive and on the three primitives jointly, to which the cell-cycle score at the same depth is added for StemFinder, for score and sets alike, with the three-primitive value printed beside it; on GSE106474 the trend over samples, the November test.

## Predictions

- **L1.** ORIGINS at 1,000 counts rises with stage, Spearman 0.1 or more, on both series, the reverse of its definition, as at raw depth.
- **L2.** ORIGINS's conditional skill is above its permutation floor on both series.
- **L3.** ORIGINS exceeds the controls jointly on GSE106474 and does not on GSE113074.
- **L4.** StemFinder's conditional skill is above its permutation floor.
- **L5.** StemFinder exceeds the controls on the three primitives and the cell-cycle score jointly.
- **L6.** Over samples of GSE106474 ORIGINS's residual trend is supported and StemFinder's is not.

The shared rule on missing parts applies.

## How the paper uses it

The values join the equal-depth table. For each of L1 to L6 that fails, the matching statement about that score on that series is limited to raw depth and the failure is named beside it. The sentence in Limitations drops a score only if its rows were scored; a void score stays in the list beside NCG, dpath and SLICE. No other runner setting or depth is tried.
