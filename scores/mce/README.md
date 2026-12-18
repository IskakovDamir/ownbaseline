# MCE: where to get it

MCE, Markov chain entropy, is the score of Shi et al. 2020, Briefings in Bioinformatics
21(1):248-261, [doi 10.1093/bib/bby093](https://doi.org/10.1093/bib/bby093). Its authors
publish their implementation, `MCE.m`, in the article's supplementary data:

1. Open <https://academic.oup.com/bib/article/21/1/248/5115275#supplementary-data> in a
   browser. The publisher asks for a human check, so no script here can fetch it.
2. Download `bby093_supp.zip`. It holds `MCE.m` and the supplementary tables.
3. Compare the file with the one the audit used:
   `shasum -a 256 MCE.m` gives `c8ad11f2cdadc979cc303a21785f65eba77a41dfe565ace2beffaeae265fdce2`.

It runs in MATLAB and, unmodified, in GNU Octave 11.3.0.

## Why it is not here

Until version 0.2.4 this folder's place was taken by `scores/mce.py`, a line-by-line port of
`MCE.m` to Python. `MCE.m` carries no licence, so this repository has no right to pass on a
port of it under the MIT licence, and the port was removed in 0.3.0 together with its tests.
The tests held a second copy, a literal transcription of `MCE.m`, and went out in the source
archives of 0.2.3 and 0.2.4. No replacement was written.

## What still runs, and what does not

Every MCE value of the paper was computed with the port before it was removed. The per-cell
scores are stored with the data, and the port was checked against `MCE.m` in Octave on 500
cells (`experiments/w5_new_rows/discovery/mce_validation.json`). Analyses that read stored
scores run as before. Three scripts compute MCE and stop with a pointer to this file:

| script | stops |
|---|---|
| `experiments/w5_new_rows/score_mce.py` | at start |
| `experiments/w5_new_rows/validate_mce.py` | at start |
| `experiments/specificity/equal_depth_scores.py blind` | when it reaches MCE; `analyse` reads stored scores and runs |

The records of those runs are kept as they were written. `experiments/w5_new_rows/REPORT.md` and
`DISCOVERY.md`, and the scripts beside them, name `tests/test_mce.py` and give the command
`python3 tests/test_mce.py`. That file went with the port, so the command no longer runs.

To run MCE on your own data, give `MCE.m` a genes x cells matrix and the 0/1 network. The audit
gave it log2(x + 1.1) of counts scaled to the median library size, over the genes of SCENT's
network, and `MCE.m` sets the diagonal of the network to 1 itself. Pass the resulting column
to `ownbaseline check` or `ownbaseline requirements` as any other score.
