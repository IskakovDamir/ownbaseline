# Random gene sets matched to CytoTRACE's signature: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: awaiting the author's ratification. Nothing below runs before the ratification time is entered here and this file is committed.

Ratified by the author: PENDING

## The question

CytoTRACE starts from the 200 genes most correlated with the gene count. They are highly expressed and widely detected, and the random sets of November were drawn from all genes. Does the signature, and does CytoTRACE, exceed random sets of genes that are equally expressed and equally detected?

## What is already known

All results of the November plans, including the signature's and CytoTRACE's place among unmatched random sets, with and without CytoTRACE's smoothing. The expression and detection ranks of the signature genes were read, without labels, on GSE106474 and GSE169210 to see that matching is possible: 95 percent of them lie above the 81st and the 89th percentile of detection, with 3,364 and 1,632 other genes in that range. No matched set was drawn or scored.

## Matched sets

Universe: genes detected in at least 10 cells. The universe is cut into 20 equal bins of detection rate and each of those into 5 equal bins of mean log-normalised expression. A matched set holds, for every bin, as many genes as the signature has there, drawn without replacement from the bin's genes that are not in the signature. A bin with fewer than three candidates per signature gene takes candidates from the nearest mean-expression bin of the same detection bin, then from the next lower detection bin, until it has three. 1,000 sets per data set, seeds in the code.

Balance is reported before any label is read: the mean detection rate and mean expression of the signature and of the matched sets. Matching is called adequate if the median matched set is within 5 percent of the signature on both. Where it is not, the row is reported, marked as poorly matched, and left out of the summary sentence.

## Statistics

Six data sets at raw depth: GSE106474, GSE112294, GSE113074, GSE169210, GSE223922 and its second draw. Conditional skill on gene count and on the four primitives jointly; the permutation floor on gene count for the first 200 matched sets. The signature's value is compared with the 1,000 matched sets.

CytoTRACE itself smooths its signature, so it is compared with matched sets that pass through the same pipeline (similarity matrix, non-negative least squares, diffusion, chunk seed): 100 sets each on GSE106474, GSE112294 and GSE223922, as in family A3 of `PREREG.md`.

## Predictions

| row | prediction | fails if |
|---|---|---|
| K1 | On each data set more than half of the first 200 matched sets are above the floor on gene count (six rows). | the share is one half or less |
| K2 | The signature exceeds the 97.5th percentile of the matched sets on gene count on GSE106474 and GSE112294, and does not on the other four (six rows). | the outcome on a data set is the other one |
| K3 | Jointly it exceeds it on GSE106474, GSE112294 and GSE113074, and does not on the other three (six rows). | the same |
| K4 | CytoTRACE exceeds the 97.5th percentile of the matched sets in its own pipeline on gene count on GSE106474, GSE112294 and GSE223922 (three rows). | it does not |
| K5 | Jointly it does so on GSE106474 and GSE112294, and does not on GSE223922 (three rows). | the outcome is the other one |

## How the paper uses it

If K4 holds on a series, the paper says that CytoTRACE's increment there is not explained by the expression level or detection of its genes. If it fails, the paper says that on that series equally expressed genes in the same pipeline do as well. K1 decides whether the statement about arbitrary sets extends to highly expressed ones. Network scores have no 200-gene signature and are outside this plan; the paper says so. Failed rows go into the deviations table and no other matching is tried.
