# Random gene sets and scores at equal depth: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: ratified by the author before anything below ran.

Ratified by the author: 2026-12-19 02:02 Almaty time (UTC+5), in writing, on a summary in Russian of all six plans. The full texts were sent with the summary; whether the author read them is not recorded here. The text ratified is that of commit `b94dc90`.

The rules of `../PREREG_common_rules_2026_12.md` are part of this plan.

## The question

Do arbitrary gene sets still order cells by stage beyond a primitive, and do the scores still exceed them, when every cell has the same number of counts?

## What is already known

All results of the November plans. At 1,000 counts: the Spearman correlation of gene count, CytoTRACE and its signature with stage on five data sets; of PCC(x, degree), signalling entropy (SR) and CCAT on three, of MCE on two; CytoTRACE's conditional skill on the thinned gene count (0.393 on GSE106474, 0.402 on GSE112294, 0.124 and 0.117 on the two draws of GSE223922, 0.331 on GSE169210) and that of SR, CCAT and MCE on PCC(x, degree) on the earlier series. Never computed: any random gene set on a thinned matrix, Shannon entropy on a thinned matrix, CytoTRACE on thinned GSE113074, SR and CCAT on thinned GSE169210 and GSE223922.

## Data and the thinned matrix

Six data sets: GSE106474, GSE112294, GSE113074, GSE169210 and two disjoint draws of GSE223922. Cells with at least 1,000 counts, each drawn down to exactly 1,000 without replacement: the draw of `controls.py thin` and `breadth_blind.py thin`, regenerated from its seed. Gate: the kept cells and their detected genes must equal the arrays hashed in November, element by element. The gate reads no label and runs under the November interpreter (numpy 2.4.3, scipy 1.18.0). If it fails on a data set, the rows of that data set are void here and in `PREREG_equal_depth_scores_2.md`, and the other data sets go on. No new draw is made under this plan. The number of cells kept per stage is reported; GSE113074 loses 30 percent of its cells, more than half of them at two stages, and the paper says so beside its row.

Two arms on the same cells: thinned (1,000 counts) and raw (their original counts). The raw arm separates thinning from the loss of shallow cells and from the missing fourth primitive. In it CytoTRACE and its signature are recomputed on the kept cells, as in November (`cytotrace_kept_raw`), with GSE113074 added in the blind stage; SR, CCAT and MCE are the November values of the kept cells. On GSE112294 and GSE169210, which lose no cell, the raw arm must return the November values on single primitives.

## Covariates

Detected genes, PCC(x, degree) and Shannon entropy, recomputed within each arm. Library size is the same for every thinned cell and is left out in both arms, so "jointly" here means three primitives, and the paper writes "three primitives". The correlations among them are reported in each arm, because gene count and entropy are close to one covariate at a fixed depth.

## Statistics

- The 1,000 random 200-gene sets of November, the same genes, rescored in each arm as the mean log1p expression of counts scaled to the median library size.
- Conditional skill, Eqs. (1) to (3) with alignment, of every set and score on each primitive and on the three jointly.
- The permutation floor of the first 200 sets on each primitive in the thinned arm: 200 draws, strata of the primitive as in November, 97.5th percentile. Share above it with a Wilson 95 percent interval.
- Scores: CytoTRACE and its gene-count signature on gene count; SR, CCAT on PCC(x, degree); MCE on PCC(x, degree) on GSE106474 and GSE112294 only, where the thinned values exist.
- Whether a score *exceeds the controls*, the 1,000 sets of the same arm, by the shared definition.
- Reliability. A random set holds about ten counts per cell at this depth, so its values are mostly counting noise, while a score built on the whole transcriptome is not. On 4,000 cells per data set with at least 2,000 counts, two disjoint draws of 1,000 counts give the split-half Spearman correlation of every score, every primitive and the random sets (median and quartiles). It is printed beside each row, and a row in which a score exceeds the sets reads "exceeds random sets measured at the same depth, whose split-half reliability is x".
- The comparison of `unit_level_controls` in the thinned arm on gene count, because averaging over a unit's cells removes most counting noise.
- The fraction of counts kept per data set. Equal counts remove RNA content together with sequencing effort, and the paper says so.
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
| E8 | Over units, CytoTRACE's tau on gene count exceeds the 97.5th percentile of the sets' on GSE106474 and GSE112294, and does not on GSE223922, its second draw and GSE169210 (five rows). | the same |

## How the paper uses it

The outcome goes beside both the November value and the raw arm for every row. A change is attributed to depth only where the raw arm gives the November outcome and the thinned arm does not. Where the raw arm already differs from November, the paper says that the cell filter or the missing fourth primitive accounts for the change. The sentences are fixed now.

- If E2 and E3 come out as predicted on GSE106474, GSE112294 and both draws of GSE223922, the paper says: on the same cells, CytoTRACE exceeds unsmoothed random gene sets at raw depth on all three zebrafish series (if the raw arm shows it); at 1,000 counts per cell it does so on the two early ones and no longer on the later one. If the raw arm does not show it on GSE223922, the paper draws no conclusion about depth there.
- If CytoTRACE exceeds the controls on both draws of GSE223922 at equal depth, on gene count or jointly, the paper says which, with the margins, and states that the prediction failed.
- In every other case the paper gives the outcome per data set and covariate set. Where the two draws disagree it gives both values and says that the outcome depends on the draw.

E1 is scored on the point share. The text follows the shared rule: where a share is above one half, the floor does not separate a score from an arbitrary gene set at equal depth; where it is undecided or below one half, the paper gives the share and draws no such conclusion there, in the abstract as well; below 5 percent it calls the floor specific, the line `PREREG.md` drew. A share that is low at 1,000 counts is described as "not shown at 1,000 counts", with the sets' reliability beside it. No second depth, set size or cell filter is tried.
