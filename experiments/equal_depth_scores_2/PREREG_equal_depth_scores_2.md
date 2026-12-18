# ORIGINS and StemFinder at equal depth: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: awaiting the author's ratification. Nothing below runs before the ratification time is entered here and this file is committed.

Ratified by the author: PENDING

## The question

`PREREG_depth_3.md` left five audited scores without a value at equal depth: ORIGINS, NCG, dpath, SLICE and StemFinder. Do the two that can be run now keep their direction and their increment at 1,000 counts per cell? NCG, dpath and SLICE stay open and the paper's Limitations name them.

## What is already known

At raw depth ORIGINS rises with stage (Spearman 0.712 on GSE106474, 0.239 on GSE113074), with conditional skill 0.402 and 0.104 on PCC(x, degree); StemFinder rises with stage on GSE106474 (0.445), with conditional skill 0.098 on its cell-cycle score. Over samples of GSE106474 ORIGINS is supported and StemFinder is not. Neither was ever computed on a thinned matrix.

## What is computed

Data: ORIGINS on GSE106474 and GSE113074, StemFinder on GSE106474, the series where each was audited. The matrix is the 1,000-count draw of `PREREG_equal_depth_controls.md`, behind the same gate.

Fidelity first, without labels: each runner is applied at raw depth and compared with the deposit's column. It must reach a Spearman correlation of 0.999 (0.99 for StemFinder, whose neighbour graph is approximate). A runner that does not is not used and its rows are void.

Then, at 1,000 counts: the Spearman correlation with stage; conditional skill on the declared primitive at the same depth (PCC(x, degree) for ORIGINS, StemFinder's own cell-cycle score) with its permutation floor, 200 draws; the place among the 1,000 random sets of the thinned arm on the declared primitive and on the three primitives jointly; on GSE106474 the trend over samples, the November test.

## Predictions

- **L1.** ORIGINS at 1,000 counts rises with stage, Spearman 0.1 or more, on both series.
- **L2.** ORIGINS's conditional skill is above its permutation floor on both series.
- **L3.** ORIGINS exceeds the controls jointly on GSE106474 and does not on GSE113074.
- **L4.** StemFinder's conditional skill is above its permutation floor.
- **L5.** StemFinder exceeds the controls jointly.
- **L6.** Over samples of GSE106474 ORIGINS's residual trend is supported and StemFinder's is not.

Each fails if any part of it fails. A void row is reported as void.

## How the paper uses it

The values join the equal-depth table. If L1 or L2 fails on a series, the statement about ORIGINS there is limited to raw depth. The sentence in Limitations is narrowed to NCG, dpath and SLICE.
