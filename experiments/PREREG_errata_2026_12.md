# Errata to the plans of December 2026

The plans were ratified on 2026-12-19 at 02:02 and are not edited after that. What is found wrong or unclear in them is recorded here, with the time, before the analysis it concerns has read a label.

## `unit_level_controls`, 2026-12-19 02:15, before its run

Found by the agent that wrote the code, on synthetic units.

1. **The chance level of "passes over units".** The plan says that a set with no trend would pass in about 2.5 percent of cases. That holds where the primitive decides the sign of the alignment. Where the residual decides it, alignment points the residual upward, every supported set passes, and the level is about 5 percent. Random sets correlate weakly with PCC(x, degree), so the higher level is the likelier one on that primitive.
2. **The sentence about 5 percent.** The plan does not say on which primitive "no more than 5 percent of the sets pass over units on every data set" is read. It is read on gene count, the primitive of U1. Both primitives are reported.
3. **A trend that does not pass.** With a planted trend every set was supported and about a third did not pass, because the primitive had turned their alignment. A low passing share is therefore no proof of a missing trend, and the share supported in either direction is printed beside it.
4. **The two-by-two count** covers the sets whose floor is stored one by one, 1 to 50 and 201 to 1,000. November kept only counts for sets 51 to 200.

## All six plans, 2026-12-19 02:22, before the runs of the other five

1. **What had run before the ratification.** The plans say they were ratified "before anything below ran". The code was written and tested while they awaited ratification. Those tests ran on synthetic cells and on the first 1,500 real cells of each data set, with stage labels drawn at random; some of them scored those cells, at raw depth and at 1,000 counts. No real stage label was read, and no score was compared with the deposit. The first analysis to read a real label started at 02:12, after the ratification at 02:02 and the commit `37320a7`.
2. **`equal_depth_scores_2`.** In such a test StemFinder used 79 of its 82 markers on 1,500 cells at 1,000 counts. The limit of 41 markers was in the plan before that. Fidelity at raw depth is judged per score and series: a series that fails voids its own rows only.
