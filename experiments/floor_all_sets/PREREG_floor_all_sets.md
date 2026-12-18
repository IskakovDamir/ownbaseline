# The share of random gene sets above the permutation floor, on all 1,000 sets: pre-registration

Written on 2026-12-19. Drafted by an AI agent (Claude Code) under the author's instruction. Status: awaiting the author's ratification. Nothing below runs before the ratification time is entered here and this file is committed.

Ratified by the author: PENDING

## What prompted it

`PREREG_breadth_3.md` measured the permutation floor on the first 200 of the 1,000 random 200-gene sets of five data sets. The lowest share is 101 of 200 (Shannon entropy, GSE106474; Wilson 95 percent interval 43.6 to 57.4), the next 106 of 200 (Shannon entropy, GSE169210). Two hundred sets cannot say on which side of one half those shares lie. GSE113074 has a floor on 20 sets only.

## A departure, stated first

`PREREG_breadth_3.md` ends with "No further variant is run." This plan runs one. It extends the same quantity to the sets that plan left out, after its result was seen. Two rules contain the risk: the predictions below are scored only on sets whose floors nobody has computed, and the new shares are reported whichever side of one half they fall on. The departure goes into the deviations table of the paper.

## What is already known

The conditional skill of all 1,000 sets on every primitive (22 November), the floors and shares of sets 1 to 200 on GSE106474, GSE112294, GSE223922, its second draw and GSE169210, and of sets 1 to 20 on GSE113074. No set beyond those was compared with any floor.

## What is computed

`floor_extend.py`'s procedure, unchanged: the same strata, 200 draws per set, the same random streams, conditional skill with alignment on one primitive at a time, the floor the 97.5th percentile of the draws. New sets: 201 to 1,000 on the five data sets, 21 to 200 on GSE113074. The floor of every set is stored. As a check, the floors of sets 1 to 4 are recomputed on every data set and primitive and their shares and medians compared with the stored run.

Reported per data set and primitive: the share above its own floor and its Wilson 95 percent interval, (a) on the new sets and (b) on all sets together.

## Predictions, scored on the new sets only

- **G1.** The share is above one half on gene count, PCC(x, degree) and library size on each of the five data sets (15 cells).
- **G2.** The share is above one half on Shannon entropy on GSE112294, GSE223922, its second draw and GSE169210.
- **G3.** On Shannon entropy of GSE106474 the Wilson interval contains one half.
- **G4.** On GSE113074 the share is above one half on each of the four primitives.

A prediction holds if every cell it names holds, and fails otherwise. The code writes the verdicts.

## How the paper uses it

The paper quotes the shares on all sets, as counts with intervals, and gives the range. The word "majority" is used only for a cell whose interval lies entirely above one half. If a share falls below one half, the abstract and the introduction say how many of the 24 cells lie above one half and name the exception.

## If the machine runs out of time

Order: GSE106474, GSE169210, GSE112294, GSE223922, GSE223922b, GSE113074. The stopping time is Monday 21 December, 12:00 Almaty time. A data set that has not finished on all four primitives by then keeps its November value, and the paper says so. No other rule stops the run.
