# Random gene sets over embryo samples: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: ratified by the author before anything below ran.

Ratified by the author: 2026-12-19 02:02 Almaty time (UTC+5), in writing, on a summary in Russian of all six plans. The full texts were sent with the summary; whether the author read them is not recorded here. The text ratified is that of commit `b94dc90`.

The rules of `../PREREG_common_rules_2026_12.md` are part of this plan.

## What prompted it

The paper says that random gene sets pass the test scores pass, and that the sample must be the unit of inference. The two statements were never joined: the November plans ran the test over samples on scores only. A share of random sets above a cell-level floor may owe part of its size to effects shared by the cells of a sample. A reviewing agent raised this on 2026-12-19 while reading the other plans of this month.

## The question

How many random gene sets keep a trend with stage over the replicated units, and do the scores exceed them there?

## What is already known

All November results, including the unit-level test of every score and the cell-level conditional skill of the 1,000 sets. No random set was ever averaged over units or tested there.

## What is computed

Raw depth, all cells, the five data sets that name a unit: GSE106474 (28 samples in four batches), GSE112294 (32 libraries), GSE169210 (embryos in sort sessions), GSE223922 and its second draw (lane-by-time pools in lanes). The 1,000 random 200-gene sets of November.

For every set and for CytoTRACE, SR, CCAT, MCE and ORIGINS where the data set has them: the score is aligned with stage as in Eq. (1); its stratum-mean residual is taken on gene count and on PCC(x, degree); the residual is averaged within each unit of at least five cells; Kendall's S is computed between unit means and unit stages, summed over batches, and divided by the number of pairs (tau). One set of strata per primitive serves sets and scores alike, so the scores are recomputed and their November values printed beside. The null permutes stage labels between the units of a batch, 10,000 draws shared by all sets, two-sided, with the +1 correction. As in November, a set or score is *supported* if p is below 0.05 and the sign of S agrees with the sign of its conditional skill on that primitive over cells. It *passes over units* if it is supported and that conditional skill is positive, the direction in which the cell-level floor counts too. A set with no trend would pass in about 2.5 percent of cases. On synthetic units the test is conservative where the primitive itself tracks stage (1 to 4 percent supported at a nominal 5), so a high share is stronger evidence than it looks and a low share is weaker evidence that averaging removes the sets. Only pairs of units with different stages inside a batch count. The Wilson intervals treat the sets as independent although they share cells, units and permutations.

Reported per data set and primitive: the share of the 1,000 sets that pass over units, the share supported in either direction, and for each score the number of sets whose tau is at or above its own. Where `floor_all_sets` has the cell-level floor of the same sets, a two-by-two count is given: above the cell floor or not, passing over units or not.

## Predictions

- **U1.** On gene count more than half of the 1,000 sets pass over units on GSE106474, GSE112294 and both draws of GSE223922, and fewer than half on GSE169210 (five rows, point share).
- **U2.** CytoTRACE's tau on gene count exceeds the 97.5th percentile of the sets' on GSE106474, GSE112294 and both draws of GSE223922, and does not on GSE169210 (five rows).
- **U3.** Neither SR nor ORIGINS exceeds that percentile on PCC(x, degree) on any data set where it was scored (six rows).

## How the paper uses it

Where more than half of the sets pass, the paper says that arbitrary gene sets pass the test over samples as well, so that test does not replace negative controls. Where fewer do, it gives the number that pass out of 1,000 beside the number above the cell floor. The abstract's statement about random sets names the level, cells or samples, that it was measured on. If no more than 5 percent of the sets pass over units on every data set, the paper says that on these series the sample-level test alone screened out arbitrary gene sets. No other unit, stratum or set size is tried.
