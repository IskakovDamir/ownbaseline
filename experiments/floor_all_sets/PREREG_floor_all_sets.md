# The share of random gene sets above the permutation floor, on all 1,000 sets: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: ratified by the author before anything below ran.

Ratified by the author: 2026-12-19 02:02 Almaty time (UTC+5), in writing, on a summary in Russian of all six plans. The full texts were sent with the summary; whether the author read them is not recorded here. The text ratified is that of commit `b94dc90`.

The rules of `../PREREG_common_rules_2026_12.md` are part of this plan.

## What prompted it

`PREREG_breadth_3.md` measured the permutation floor on the first 200 of the 1,000 random 200-gene sets of five data sets. The lowest share is 101 of 200 (Shannon entropy, GSE106474; Wilson 95 percent interval 43.6 to 57.4), the next 106 of 200 (Shannon entropy, GSE169210). Two hundred sets cannot say on which side of one half those shares lie. GSE113074 has a floor on 20 sets only.

## A departure, stated first

`PREREG_breadth_3.md` ends with "No further variant is run." This plan runs one. It extends the same quantity to the sets that plan left out, after its result was seen. Two rules contain the risk: the predictions below are scored only on sets whose floors nobody has computed, and the new shares are reported whichever side of one half they fall on. The departure goes into the deviations table of the paper.

## What is already known

The conditional skill of all 1,000 sets on every primitive, the comparison of all of them with the audit's simulated floor, the permutation floors' medians, and the shares above the permutation floor for sets 1 to 200 on GSE106474, GSE112294, GSE223922, its second draw and GSE169210 and for sets 1 to 20 on GSE113074. No set beyond those was compared with a permutation floor. The outcomes can be anticipated closely from what is on file, so the predictions are informed and are not blind. What is new is the count and its interval.

## What is computed

`floor_extend.py`'s procedure, unchanged: the same strata, 200 draws per set, the same random streams, conditional skill with alignment on one primitive at a time, the floor the 97.5th percentile of the draws. New sets: 201 to 1,000 on the five data sets, 21 to 200 on GSE113074. The floor of every set computed here is stored in a new file. As a check, the floors of sets 1 to 50 (1 to 20 on GSE113074) are recomputed on every data set and primitive. Their share and their 2.5th, 50th and 97.5th percentiles must equal those in the November result files to 1e-9. If they do not on a data set, its new shares are not pooled with the old counts and are reported alone.

Reported per data set and primitive: the share above its own floor and its Wilson 95 percent interval, (a) on the new sets and (b) on all sets together, printed side by side. The share describes the cell-level floor. Whether random sets carry stage over the replicated unit is the question of `unit_level_controls`.

## Predictions, scored on the new sets only

- **G1.** The share is above one half on gene count, PCC(x, degree) and library size on each of the five data sets (15 cells).
- **G2.** The share is above one half on Shannon entropy on GSE112294, GSE223922, its second draw and GSE169210.
- **G3.** On Shannon entropy of GSE106474 the Wilson interval contains one half.
- **G4.** On GSE113074 the share is above one half on each of the four primitives.

G1, G2 and G4 are scored on the point share, as their November counterparts were. The code writes the verdicts.

## How the paper uses it

The paper quotes the shares on all sets and gives the range. The abstract and the introduction give the number of cells that are above one half, undecided and below one half, by the shared rule, with and without the four mouse cells, and name the cells of the second and third kind. "Above one half in every case" is written only if all cells are of the first kind.

## If the machine runs out of time

Order: GSE106474, GSE169210, GSE112294, GSE223922, GSE223922b, GSE113074. A data set that has not finished on all four primitives by the shared stopping time keeps its November value, and the paper says so. No further sets or draws are run after this plan.
