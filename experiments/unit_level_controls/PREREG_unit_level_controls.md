# Random gene sets over embryo samples: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: awaiting the author's ratification. Nothing below runs before the ratification time is entered here and this file is committed.

Ratified by the author: PENDING

The rules of `../PREREG_common_rules_2026_12.md` are part of this plan.

## What prompted it

The paper says that random gene sets pass the test scores pass, and that the sample must be the unit of inference. The two statements were never joined: the November plans ran the test over samples on scores only. A share of random sets above a cell-level floor may owe part of its size to effects shared by the cells of a sample. A reviewing agent raised this on 2026-12-19 while reading the other plans of this month.

## The question

How many random gene sets keep a trend with stage over the replicated units, and do the scores exceed them there?

## What is already known

All November results, including the unit-level test of every score and the cell-level conditional skill of the 1,000 sets. No random set was ever averaged over units or tested there.

## What is computed

Raw depth, all cells, the five data sets that name a unit: GSE106474 (28 samples in four batches), GSE112294 (32 libraries), GSE169210 (embryos in sort sessions), GSE223922 and its second draw (lane-by-time pools in lanes). The 1,000 random 200-gene sets of November.

For every set and for CytoTRACE, SR, CCAT, MCE and ORIGINS where the data set has them: the score is aligned with stage as in Eq. (1); its stratum-mean residual is taken on gene count and on PCC(x, degree); the residual is averaged within each unit of at least five cells; Kendall's S is computed between unit means and unit stages, summed over batches, and divided by the number of pairs (tau). One set of strata per primitive serves sets and scores alike, so the scores are recomputed and their November values printed beside. The null permutes stage labels between the units of a batch, 10,000 draws shared by all sets, two-sided, with the +1 correction. A set or score is supported if p is below 0.05 and the sign of S agrees with the sign of its residual's tau_b over cells.

Reported per data set and primitive: the share of sets supported, and for each score the number of sets whose tau is at or above its own.

## Predictions

- **U1.** On gene count more than half of the 1,000 sets are supported on GSE106474, GSE112294 and both draws of GSE223922, and fewer than half on GSE169210 (five rows, point share).
- **U2.** CytoTRACE's tau on gene count exceeds the 97.5th percentile of the sets' on GSE106474, GSE112294 and both draws of GSE223922, and does not on GSE169210 (five rows).
- **U3.** Neither SR nor ORIGINS exceeds that percentile on PCC(x, degree) on any data set where it was scored (six rows).

## How the paper uses it

Where more than half of the sets are supported, the paper says that arbitrary gene sets pass the test over samples as well, so that test does not replace negative controls. Where fewer are, it says that averaging over samples removes that share of them and gives the number. The abstract's statement about random sets names the level, cells or samples, that it was measured on. The three recommendations are kept as separate requirements only if both the sets that pass on cells and those that pass on samples exceed 5 percent somewhere; otherwise the text says which requirement made the other redundant. No other unit, stratum or set size is tried.
