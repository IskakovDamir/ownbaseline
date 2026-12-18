# Random gene sets and scores at equal depth: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: awaiting the author's ratification. Nothing below runs before the ratification time is entered here and this file is committed.

Ratified by the author: PENDING

## The question

Do arbitrary gene sets still order cells by stage beyond a primitive, and do the scores still exceed them, when every cell has the same number of counts?

## What is already known

All results of the November plans. At 1,000 counts: the Spearman correlation of gene count, CytoTRACE and its signature with stage on five data sets; of PCC(x, degree), signalling entropy (SR) and CCAT on three, of MCE on two; CytoTRACE's conditional skill on the thinned gene count (0.393 on GSE106474, 0.402 on GSE112294, 0.124 and 0.117 on the two draws of GSE223922, 0.331 on GSE169210) and that of SR, CCAT and MCE on PCC(x, degree) on the earlier series. Never computed: any random gene set on a thinned matrix, Shannon entropy on a thinned matrix, CytoTRACE on thinned GSE113074, SR and CCAT on thinned GSE169210 and GSE223922.

## Data and the thinned matrix

Six data sets: GSE106474, GSE112294, GSE113074, GSE169210 and two disjoint draws of GSE223922. Cells with at least 1,000 counts, each drawn down to exactly 1,000 without replacement: the draw of `controls.py thin` and `breadth_blind.py thin`, regenerated from its seed. Gate: the kept cells and their detected genes must equal the arrays hashed in November, element by element. If they do not, the run stops and the author is told.

Two arms on the same cells: thinned (1,000 counts) and raw (their original counts). The raw arm separates thinning from the loss of shallow cells and from the missing fourth primitive.

## Covariates

Detected genes, PCC(x, degree) and Shannon entropy, recomputed within each arm. Library size is the same for every thinned cell and is left out in both arms, so "jointly" here means three primitives.

## Statistics

- The 1,000 random 200-gene sets of November, the same genes, rescored in each arm as the mean log1p expression of counts scaled to the median library size.
- Conditional skill, Eqs. (1) to (3) with alignment, of every set and score on each primitive and on the three jointly.
- The permutation floor of the first 200 sets on each primitive in the thinned arm: 200 draws, strata of the primitive as in November, 97.5th percentile. Share above it with a Wilson 95 percent interval.
- Scores: CytoTRACE and its gene-count signature on gene count; SR, CCAT on PCC(x, degree); MCE on PCC(x, degree) on GSE106474 and GSE112294 only, where the thinned values exist.
- A score *exceeds the controls* if its conditional skill is above the 97.5th percentile of the 1,000 sets on the same covariates, cells and arm.
- The trend over units for CytoTRACE in the thinned arm: the November test (stratum-mean residual on gene count, labels permuted between units inside strata, 100,000 draws, units of at least five cells), on every data set with units. Supported: p below 0.05 and the sign of S agrees with the sign of the conditional skill.

The scores at 1,000 counts that do not exist yet are computed in the blind stage, which reads no label, and hashed in `blind_manifest.json`, committed before the analysis.

## Predictions, thinned arm

| row | prediction | fails if |
|---|---|---|
| E1 | On each data set more than half of the 200 sets are above the floor on each of the three primitives (scored per data set, six rows). | any of the three shares is one half or less |
| E2 | CytoTRACE exceeds the controls on gene count on GSE106474, GSE112294 and GSE169210, and does not on GSE223922, its second draw and GSE113074 (six rows). | the outcome on a data set is the other one |
| E3 | CytoTRACE exceeds the controls jointly on GSE106474, GSE112294 and GSE113074, and does not on GSE223922, its second draw and GSE169210 (six rows). | the same |
| E4 | SR exceeds the controls jointly on GSE106474, GSE112294 and GSE113074, and does not on the other three (six rows). | the same |
| E5 | CCAT does not exceed the controls jointly on any data set (six rows). | it exceeds them |
| E6 | MCE does not exceed the controls jointly on GSE106474 and GSE112294 (two rows). | it exceeds them |
| E7 | CytoTRACE's residual trend is supported over units on GSE106474, GSE112294, GSE223922 and its second draw, and is not on GSE169210 (five rows). | the same |

## How the paper uses it

The outcome goes beside the raw-depth one for every row. Two sentences are fixed now.

- If E2 and E3 come out as predicted on GSE223922, the paper says: at raw depth CytoTRACE exceeds the random sets on all three zebrafish series; at 1,000 counts per cell it does so on the two early ones and no longer on the later one.
- If CytoTRACE exceeds the controls on GSE223922 at equal depth, on gene count or jointly, the paper says which, with the margin, and states that the prediction failed.

If E1 fails on a data set, the statement that passing the floor is unspecific is limited to raw depth there, in the abstract as well. Failed rows go into the deviations table. No second depth, set size or cell filter is tried after the results are seen.
