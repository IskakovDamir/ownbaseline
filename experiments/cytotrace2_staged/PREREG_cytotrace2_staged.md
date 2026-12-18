# CytoTRACE 2 on the staged series: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: awaiting the author's ratification. Nothing below runs before the ratification time is entered here and this file is committed.

Ratified by the author: PENDING

## The question

The audit covers unsupervised scores. CytoTRACE 2 is a trained model and the current reference method. Does it order staged embryos beyond gene count, beyond the four primitives and beyond random gene sets?

## What is already known

All results of the November plans. In July an earlier probe of this repository compared CytoTRACE 2 with the gene count on three adult or foetal data sets and its registered prediction failed; no staged embryo series was touched. Label-free, on 18 December: 93 percent of the model's 14,271 genes are found in GSE169210, 62 to 65 percent in the zebrafish and Xenopus series.

## Two families, kept apart

The model was trained on human and mouse. **In species:** GSE169210, mouse. **Out of species:** GSE106474, GSE112294, GSE223922 (first draw) and GSE113074, reached by matching upper-case symbols to the human gene list. Its authors tested no other species, so a failure there says nothing against the method in its own domain, and the paper says that beside the numbers. The embryo time of GSE169210 was estimated by its authors in part from transcription.

## The run

`cytotrace2-py` 1.1.0.4 in its own environment, versions frozen in this folder; `species="mouse"` with the original symbols on GSE169210 and `species="human"` on the rest; seed 14; raw counts; cells shuffled once (seed in the code) and passed in chunks of 5,000, because the input is dense. The scored column is `CytoTRACE2_Score`; `preKNN_CytoTRACE2_Score` is a sensitivity without a verdict. The number of matched model genes is recorded per series. If it is below 9,000, where the tool warns, the row is reported and flagged. All of this reads no label and is hashed before the analysis.

Order: GSE169210, GSE106474, GSE112294, GSE223922, GSE113074. Installation gets two hours. Scores not on disk by Sunday 20 December, 12:00 Almaty time, are void in v1 and move to v2.

## Statistics

Raw depth, all cells. The Spearman correlation with stage; conditional skill on gene count with its permutation floor, 200 draws; conditional skill on the four primitives jointly; its place among the 1,000 random gene sets of November on both; the trend over units, the November test, where the series has units. CytoTRACE 2 declares no primitive. Gene count is used because its authors compare against it. The row stands outside the tally of nine scores.

## Predictions

In species, GSE169210:

- **C1.** The score falls with embryo time, Spearman -0.1 or below.
- **C2.** Its conditional skill on gene count is above its permutation floor.
- **C3.** It exceeds the 97.5th percentile of the random sets on the four primitives jointly.
- **C4.** Its residual trend is supported over embryos.

Out of species, one row per series:

- **C5.** The score falls with stage, Spearman -0.1 or below, on each of the four series.
- **C6.** It exceeds the random sets jointly on GSE106474 and does not on the other three.

## How the paper uses it

One row in the results table for the mouse series and a flagged block for the other four. If C3 holds, the paper says that a trained score adds to arbitrary gene sets on mouse embryos where no unsupervised score did. If it fails, the paper says that no score tested, trained or not, exceeds arbitrary gene sets there. Both sentences carry the caveat about how the embryos were timed.
