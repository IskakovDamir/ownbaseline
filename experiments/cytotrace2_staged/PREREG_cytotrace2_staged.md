# CytoTRACE 2 on the staged series: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: ratified by the author before anything below ran.

Ratified by the author: 2026-12-19 02:02 Almaty time (UTC+5), in writing, on a summary in Russian of all six plans. The full texts were sent with the summary; whether the author read them is not recorded here. The text ratified is that of commit `b94dc90`.

The rules of `../PREREG_common_rules_2026_12.md` are part of this plan.

## The question

The audit covers unsupervised scores. CytoTRACE 2 is a recent trained model by the same group as CytoTRACE. Does it order staged embryos beyond gene count, beyond the four primitives and beyond random gene sets?

## What is already known

All results of the November plans. In July an earlier probe of this repository compared CytoTRACE 2 with the gene count on three data sets outside this audit. The registered prediction, that it adds little to the gene count, failed: CytoTRACE 2 ordered the cells better on all three. No staged embryo series was touched. Label-free, on 18 December: 93 percent of the model's 14,271 genes are found in GSE169210, 62 to 65 percent in the zebrafish and Xenopus series.

## Two families, kept apart

The model was trained on human and mouse. **In species:** GSE169210, mouse. **Out of species:** GSE106474, GSE112294, GSE223922 (first draw) and GSE113074, reached by matching upper-case symbols to the human gene list. The paper's main text and Methods report no other species. Matching symbols is no orthology, and genes central to pluripotency are among those lost. These four rows are therefore descriptive: they carry no prediction, stay out of the abstract, Table 1 and any sentence about trained scores, and are run only if time allows. So a poor result there says nothing against the method and a good one is not quoted as support for it; the paper says that beside the numbers. The share of matched genes and of counts that reach the model is reported per series. GSE169210 is not among the method's data sets, but mouse embryo data sets of neighbouring stages are, and the paper says so beside C1 to C4. The embryo time of GSE169210 was estimated by its authors in part from transcription.

## The run

`cytotrace2-py` 1.1.0.4 in its own environment, versions frozen in this folder; `species="mouse"` with the original symbols on GSE169210 and `species="human"` on the rest; seed 14; raw counts; cells shuffled once (seed in the code) and split into round(n / 5,000) chunks of nearly equal size, because the input is dense; `batch_size` 10,000 and `smooth_batch_size` 1,000, the defaults. Where upper-casing gives a symbol twice, the first row is kept and the number dropped is recorded. The scored column is `CytoTRACE2_Score`; `preKNN_CytoTRACE2_Score`, the value after diffusion and binning and before nearest-neighbour smoothing, is a sensitivity without a verdict. The number of matched model genes is recorded per series. If it is below 9,000, where the tool warns, the row is reported and flagged; the flag changes no verdict. All of this reads no label and is hashed before the analysis.

Order: GSE169210, GSE106474, GSE112294, GSE223922, GSE113074. Installation gets two hours. Scores not on disk by Sunday 20 December, 12:00 Almaty time, are void in v1 and move to v2. No other column, species branch, chunking, seed or depth is tried after the results are seen.

## Statistics

Raw depth, all cells. The Spearman correlation with stage; conditional skill on gene count with its permutation floor, 200 draws; conditional skill on the four primitives jointly; its place among the 1,000 random gene sets of November on both; the trend over units, the November test, where the series has units. CytoTRACE 2 declares no primitive. Gene count is used because it is the basis of CytoTRACE, the predecessor. The row stands outside the tally of nine scores.

## Predictions

In species, GSE169210:

- **C1.** The score falls with embryo time, Spearman -0.1 or below.
- **C2.** Its conditional skill on gene count is above its permutation floor.
- **C3.** It exceeds the 97.5th percentile of the random sets on the four primitives jointly.
- **C4.** Its residual trend is supported over embryos.

C3 is the row that bears on the paper's claim. The embryos were ordered by transcriptional similarity, which favours any transcriptome score in C1, C2 and C4; the random sets share that advantage, so C3 is partly protected from it.

## How the paper uses it

One row in the results table for the mouse series and a flagged block for the other four. All are raw-depth results; the paper says so beside them, says that direction at equal depth was not tested for CytoTRACE 2, and names it in Limitations.

- If C1 and C3 hold, the paper says that at raw depth, with four primitives removed, a score trained on mouse and human potency labels exceeds unsmoothed random gene sets on mouse embryos, where none of the four unsupervised scores run there did, and gives the outcome of C4 in the same sentence. If C4 fails, the increment is called not established over embryos.
- If C3 holds and C1 fails, it says that the score runs against its authors' direction there and makes no claim that it adds.
- If C3 fails, it says that none of the five scores run on this series (CytoTRACE, SR, CCAT, MCE, CytoTRACE 2) exceeds unsmoothed random gene sets on the four primitives jointly.

Each sentence carries the caveat about how the embryos were timed.
