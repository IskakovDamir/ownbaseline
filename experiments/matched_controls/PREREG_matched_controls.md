# Random gene sets matched to CytoTRACE's signature: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: ratified by the author before anything below ran.

Ratified by the author: 2026-12-19 02:02 Almaty time (UTC+5), in writing, on a summary in Russian of all six plans. The full texts were sent with the summary; whether the author read them is not recorded here. The text ratified is that of commit `b94dc90`.

The rules of `../PREREG_common_rules_2026_12.md` are part of this plan.

## The question

CytoTRACE starts from the 200 genes most correlated with the gene count. They are highly expressed and widely detected, and the random sets of November were drawn from all genes. Does the signature, and does CytoTRACE, exceed random sets of genes that are equally expressed and equally detected?

## What is already known

All results of the November plans, including the signature's and CytoTRACE's place among unmatched random sets, with and without CytoTRACE's smoothing. The expression and detection ranks of the signature genes were read, without labels, on GSE106474 and GSE169210 to see that matching is possible: 95 percent of them lie above the 81st and the 89th percentile of detection, with 3,364 and 1,632 other genes in that range. During the review of this plan a label-free trial drew matched sets on 4,000 cells of GSE106474 and GSE169210. With matching by bins the median set differed from the signature by +5.9 and -2.5 percent in detection and by +0.3 and -10.8 percent in expression. A second trial, on 5,000 cells of four series, gave 0 to +2 percent in detection and -3 to -1 percent in expression with nearest neighbours, and sets that share 32 to 48 percent of their genes. No matched set was scored against a stage.

## Matched sets

Universe: genes detected in at least 10 cells. Every gene has two coordinates, its detection rate and its mean log-normalised expression, each divided by its standard deviation over the universe. For each signature gene, taken in an order drawn at random for each set, one gene is drawn uniformly from the 10 closest genes (Euclidean distance) that are neither in the signature nor already in the set. 1,000 sets per data set, seeds in the code. An earlier draft matched by bins; the label-free trial above showed that bins miss the balance limit on several series, and nearest neighbours were chosen for that reason, before any score was computed.

Balance is reported before any label is read: the mean detection rate and mean expression of the signature and of the matched sets, the number of distinct candidate genes and the median share of genes two sets have in common. Matching is adequate if the median matched set differs from the signature by at most 10 percent of the signature's own value on both. Both differences are printed for every data set. On a poorly matched data set the rows are reported and their predictions are void. If fewer than four of the six data sets are adequately matched, the paper says that the question stays open, and K1 to K3 carry no general statement.

## Statistics

Six data sets at raw depth: GSE106474, GSE112294, GSE113074, GSE169210, GSE223922 and its second draw. Conditional skill on gene count and on the four primitives jointly; the permutation floor on gene count for the first 200 matched sets. The signature's value is compared with the 1,000 matched sets.

CytoTRACE itself smooths its signature, so it is compared with matched sets that pass through the same pipeline (similarity matrix, non-negative least squares, diffusion, chunk seed): 150 sets each on GSE106474, GSE112294 and the first draw of GSE223922. With 150 sets and none above the score, the upper 95 percent bound on the share of such sets is 2.4 percent.

## Predictions

| row | prediction | fails if |
|---|---|---|
| K1 | On each data set more than half of the first 200 matched sets are above the floor on gene count (six rows). | the share is one half or less |
| K2 | The signature exceeds the 97.5th percentile of the matched sets on gene count on GSE106474 and GSE112294, and does not on the other four (six rows). | the outcome on a data set is the other one |
| K3 | Jointly it exceeds it on GSE106474, GSE112294 and GSE113074, and does not on the other three (six rows). | the same |
| K4 | On gene count CytoTRACE lies above all 150 matched sets in its own pipeline on GSE106474, GSE112294 and GSE223922 (three rows). | any matched set reaches it |
| K5 | Jointly it lies above all 150 on GSE106474 and GSE112294, and does not on GSE223922 (three rows). | the outcome is the other one |

## How the paper uses it

If K4 holds on a series, the paper says that CytoTRACE's increment there lies above the range of 150 sets of equally expressed and equally detected genes in the same pipeline, and adds that co-expression and correlation with gene count were not matched. If it fails, the paper says that the increment lies inside that range. Both sentences give the number of the 150 sets at or above the score. On GSE223922 the outcome is reported as resting on one draw and is not stated as a finding about the series. The paper says that the matched sets come from a small pool and that their spread describes that pool. K1 decides whether the statement about arbitrary sets extends to highly expressed ones. Network scores have no 200-gene signature and are outside this plan; the paper says so. No other matching is tried.
