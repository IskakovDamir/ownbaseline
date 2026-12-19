# The CytoTRACE port against the authors' R function: plan

Written on 20 December 2026, before either program was run on the cells below. The plan is no pre-registration in the sense of the other plans: the scores of the port and every result built on them are known. What is not known is how close the two programs are.

## Why

The paper reads CytoTRACE through a Python port (`scores/cytotrace_full.py`). It says the port follows the authors' core functions and was not compared numerically with the R package. The main positive result rests on that port.

## The reference

`R/CytoTRACE.R` of CytoTRACE 0.3.3 from cytotrace.stanford.edu, sourced unmodified (sha256 of the archive `52aea13107546abe1acd933d8039cd907bac40afd47f6205e0cc04de0a801ec6`). The file is identical to the one of version 0.3.1 on GitHub (commit `f4ff6c0`, sha256 of the file `7dafcfa42c792eaffe1048f4716cb54105b31f2ad01c4f0c26868c10593b155d`). It calls HiClimR, ccaPP and nnls. The package itself is not installed, because its other imports serve plots and batch correction, which this function does not use here. The authors' code is not in this repository.

## What reading the source already shows

Three steps of the R function differ from the port.

1. **Census step.** R rescales each cell to the number of its detected genes before the second logarithm (`census_normalize`). The port scales every cell to the median library size and has no such step.
2. **Gene-count signature.** R takes the mean of log2 values. The port takes the exponential of the mean of natural logarithms. The order of cells is the same for equal input, the regression that follows is not.
3. **Final rank.** R ranks cells inside each chunk and joins the ranks. The port ranks the smoothed values over all cells.

So I expect the comparison to fail the line below.

## Part A: the comparison

- Cells: five disjoint chunks of 1,000 cells from each of the six data sets (GSE106474, GSE112294, GSE113074, GSE169210, GSE223922 and its second draw), drawn without replacement with numpy `default_rng(20261220 + index of the data set)`, raw counts, all genes of the prepared matrix. No stage label is read.
- R: `CytoTRACE(mat, enableFast = FALSE)` on each chunk.
- Port: `cytotrace_v1_full` with its defaults on the same chunk.
- Quantity: Spearman's correlation between the two scores over the cells of a chunk, also for the gene-count signature.
- **Line: 0.99 in every one of the 30 chunks.** It was set in the plan for version 2 of the paper on 19 December. If every chunk reaches it, the sentence in the paper becomes "agrees with the R function at a Spearman of at least x on 30 chunks of 1,000 cells". If one does not, the port is not the published method, and the paper has to say so.

## Part B: a transcription that keeps R's steps

`r_steps` in `compare.py` repeats the R function line by line in numpy. It counts as faithful if its Spearman with R is at least 0.9999 in every chunk. One difference at a time is then switched back to the port's version, so that the gap can be assigned to the three steps.

## Part C: what it does to the paper, only if A fails and B holds

The transcription runs on all cells of the six data sets, in the same chunks as the port (seed 42), at raw depth and at 1,000 counts on the thinned counts of the November and December plans. Every CytoTRACE value the main text uses is computed again with the code that made it: conditional skill on gene count and on the joint set, the number of the same 1,000 random sets at or above it, direction, and the trend over units. Old and new values stand side by side, whatever they say. Random sets, floors, seeds and thresholds stay as they are. Sets that went through the port's own smoothing are comparisons with the port and are marked as such until they are run again.

The manuscript is not changed before the author has seen the table.

## Added after the first run of part A, 20 December 2026

The first run left the transcription at 0.935 to 0.954 on the five mouse chunks and at 1.00000 on the other 25. The cause is a fourth step of the R function that the list above misses: it drops every gene whose name holds "ERCC-" before it normalizes. The mouse matrix holds 92 such spike-in genes with 0.8 to 0.9 percent of the counts; the other matrices hold none. `compare.py` now drops them for the transcription, and the column `port_without_spikes` shows the port on the same genes. The port's own column did not change, and neither did any row of another series.
