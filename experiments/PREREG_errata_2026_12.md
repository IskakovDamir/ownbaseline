# Errata to the plans of December 2026

The plans were ratified on 2026-12-19 at 02:02 and are not edited after that. What is found wrong or unclear in them is recorded here, with the time, before the analysis it concerns has read a label.

Added on 2026-12-19, 16:20: the judges, auditors, sceptics, readers and reviewers named below are AI agents (Claude Code) that the working session asked to check a plan, a result or the text. No outside person took part. Sections written after a run say so in their heading.

## `unit_level_controls`, 2026-12-19 02:15, before its run

Found by the agent that wrote the code, on synthetic units.

1. **The chance level of "passes over units".** The plan says that a set with no trend would pass in about 2.5 percent of cases. That holds where the primitive decides the sign of the alignment. Where the residual decides it, alignment points the residual upward, every supported set passes, and the level is about 5 percent. Random sets correlate weakly with PCC(x, degree), so the higher level is the likelier one on that primitive.
2. **The sentence about 5 percent.** The plan does not say on which primitive "no more than 5 percent of the sets pass over units on every data set" is read. It is read on gene count, the primitive of U1. Both primitives are reported.
3. **A trend that does not pass.** With a planted trend every set was supported and about a third did not pass, because the primitive had turned their alignment. A low passing share is therefore no proof of a missing trend, and the share supported in either direction is printed beside it.
4. **The two-by-two count** covers the sets whose floor is stored one by one, 1 to 50 and 201 to 1,000. November kept only counts for sets 51 to 200.

## All six plans, 2026-12-19 02:22, before the runs of the other five

1. **What had run before the ratification.** The plans say they were ratified "before anything below ran". The code was written and tested while they awaited ratification. Those tests ran on synthetic cells and on the first 1,500 real cells of each data set, with stage labels drawn at random; some of them scored those cells, at raw depth and at 1,000 counts. No real stage label was read, and no score was compared with the deposit. The first analysis to read a real label started at 02:12, after the ratification at 02:02 and the commit `37320a7`.
2. **`equal_depth_scores_2`.** In such a test StemFinder used 79 of its 82 markers on 1,500 cells at 1,000 counts. The limit of 41 markers was in the plan before that. Fidelity at raw depth is judged per score and series: a series that fails voids its own rows only.

## Correction of this file

The clock times in the two headings above were written from memory and are wrong. The first section was committed at 02:11:57 (`37320a7`), 55 seconds before the run of `unit_level_controls` started at 02:12:52. The second was committed at 02:20:40 (`08aafe6`), after that run and before the runs of the other five plans. An independent judge of the results found this. The commit times are the ones to use.

## `unit_level_controls`, after its run: how the result may be read

From the judge's exploratory checks, which were not registered and change no verdict.

1. **GSE223922.** Stages are compared only inside lanes, and a lane spans at most 10 of the 106 hours. For a trend of the size the random sets show over the whole series the test finds 11 to 14 percent of sets of typical skill. The 122 of 1,000 sets that pass on each draw do not show that the other sets carry no trend, and the paper does not say that averaging over samples removes them.
2. **Wilson intervals** treat the sets as independent. With one permutation applied to all sets at once, the share with p below 0.05 reaches 17 to 62 percent by chance in 2.5 percent of draws, depending on the data set. The shares on GSE106474 and GSE112294 are far above that, those on GSE223922 barely.
3. **GSE112294** has one library per stage and no batches, so its share may include batch effects that follow stage.
4. **GSE169210** depends on one sort session: without session 190527 about 220 sets pass on gene count in place of 359.

## `cytotrace2_staged`, 2026-12-19 02:54, before its run

1. **Correction to the section on all six plans.** It says that the code tests before the ratification used the first 1,500 real cells of each data set. One of them, the dry run of this plan, used all cells of its five series, with stages and units drawn at random, 40 random gene sets and a made-up score. No real label was read, and no real cell had been scored by CytoTRACE 2 when this was written.
2. **`batch_size`.** The plan calls 10,000 the default. Version 1.1.0.4 ships 20,000. The run uses 10,000, as the plan says. With chunks of at most 5,250 cells either value gives the same scores.
3. **Original symbols of the mouse series.** 2,163 rows of the plate table list several aliases. The alias the November preparation chose is taken, in its original spelling.

## `equal_depth_controls` and `matched_controls`, 2026-12-19 02:56, before their runs

1. **The raw arm of `equal_depth_controls`.** The section on statistics places the floors, the trend over units and the unit comparison in the thinned arm, while the section on the paper wants the raw arm beside every row. Both arms get them. The predictions are scored on the thinned arm only, and the raw floors run last.
2. **Limits the plans do not give.** Where the raw arm must return the November values, the limit is 1e-6. SR and CCAT are used on GSE169210 and GSE223922 only if the port returns the November scores at a Spearman correlation of 0.999 on 2,000 cells. In `matched_controls` the rerun of the signature and of CytoTRACE must agree with the stored scores to 1e-6.
3. **Scale of SR, CCAT and MCE in the raw arm.** They are the November values, scaled to the median library size of all cells, while the gene sets are scaled to that of the kept cells. This can matter on GSE113074, which loses 30 percent of its cells.
4. **`matched_controls`.** The 150 sets that pass through the CytoTRACE pipeline are the first 150 of the 1,000. On a poorly matched data set K4 and K5 are void as well.

## `cytotrace2_staged`, 2026-12-19 03:00, second section, before its run

Found by the agent that reviewed the code, on made-up rows. No real cell had been scored by CytoTRACE 2 when this was written.

1. **C3 holds and C1 fails.** For this case the plan has the paper say that the score runs against its authors' direction. C1 also fails for a Spearman correlation between -0.1 and 0, where the score falls with embryo time, as its authors define it, by less than the registered 0.1. In that range the paper says this and makes no claim that the score adds. From 0 upward the sentence of the plan stands. No verdict changes.

## `equal_depth_scores_2`, after its run: how the result may be read

Written on 19 December 2026 after the run of 04:33. Nothing here was registered and nothing changes a verdict: L1, L2, L4 and L5 held, L3 and L6 failed. An independent judge recomputed every value of the result file with own code and reached the same six verdicts.

1. **The smoothing rule left out StemFinder.** The shared rules ask that a smoothed score be compared with smoothed random sets and name CytoTRACE and CytoTRACE 2. StemFinder scores a cell from about 198 neighbours, so it is smoothed as well, and the registered comparison with unsmoothed sets is uneven. `exploratory_2026_12/stemfinder_smoothing.py` gives the sets the same step. StemFinder then no longer exceeds them jointly, or lies at the boundary, at 1,000 counts and at raw depth. The paper prints this beside L5 and beside the November value.
2. **The trend over samples does not single StemFinder out.** Most random sets pass the same test on the same cell-cycle score (same script).
3. **ORIGINS over samples.** The registered p of 0.087 is near the threshold. `exploratory_2026_12/origins_draws_batches.py` repeats the test on 20 further draws: the trend is supported on 5 of them, with p from 0.023 to 0.152. The verdict of L6 for ORIGINS stands and depends on the draw. The script also reads both scores inside each batch at 1,000 counts: ORIGINS falls below its permutation floor in DS2, StemFinder stays above its floor in all four.
4. **Settings of StemFinder.** The plan says "with its raw-depth settings". The rules of the runner were kept. The numbers they return moved from 7 components and 199 neighbours to 10 and 198.
5. **Checks made by reviewers whose scripts are not kept here.** On three further draws ORIGINS exceeded the random sets jointly on none, with 100 to 122 of 1,000 sets at or above it, and its trend over samples had p of 0.065, 0.034 and 0.065. With every cell thinned by the same fraction, so that library sizes stay unequal, ORIGINS does not exceed the sets either (0.085 against 0.098, one draw). The paper therefore writes "at 1,000 counts" and does not credit the loss to equal depth as such.
6. **Labels read early.** In these checks the stage labels of GSE106474 were read against the raw arm of `equal_depth_controls` (ORIGINS and the random sets) between 04:35 and 05:07, before the registered analysis of that plan. Its code was fixed at `ab376b9` and its blind files at `f838378`, and neither was changed afterwards.

## Correction of the section on `equal_depth_scores_2`, 2026-12-19

Two readers of the paper's text found these. No verdict changes.

1. **Item 1 misstates the shared rule.** The rule says that CytoTRACE and CytoTRACE 2 are smoothed and that sentences comparing them with the random sets have to say "unsmoothed random gene sets". It asks for no comparison with smoothed sets. It leaves StemFinder out of that wording. The comparison with smoothed sets is an addition of ours.
2. **Item 1 is too broad.** With only the three primitives removed, StemFinder still exceeds the sets passed through its own formula, at 0.215 against 0.202, with 17 of 1,000 sets at or above it. That row is at the boundary, as is the joint one with 27 sets, where it does not exceed them.
3. **Item 2 applies to ORIGINS as well.** On PCC(x, degree) 963 of the 1,000 sets pass over the samples at raw depth (`unit_level_controls`), more than the 694 on StemFinder's cell-cycle score.
4. **Item 6 gives too short a window.** The kept script `stemfinder_smoothing.py` read the same raw arm against the stage labels again, in runs that ended at 05:22:03 and 05:50:46. The registered analysis of `equal_depth_controls` started at 05:21:44.
5. **The judge's script is not in this repository.** Its recomputation covers the statistics of the result file. It did not rerun the scores.

## `equal_depth_controls`, 2026-12-19, after its run: how the result may be read

Written after the run of 05:21. Nothing here was registered and nothing changes a verdict: E1, E4, E5 and E6 held, E2, E3, E7 and E8 failed, and 34 of the 42 rows held.

1. **The fixed sentence names no covariates.** The plan fixed a sentence on CytoTRACE and the zebrafish series: above the unsmoothed random sets at raw depth on all three, if the raw arm shows it, and at 1,000 counts on the two early ones only. It did not foresee that on GSE223922 the raw arm would show this on gene count (6 and 4 of 1,000 sets at or above CytoTRACE on the two draws) and not jointly (144 and 45). The paper uses the sentence for gene count only. That choice was made after the result was seen.
2. **GSE223922 jointly.** At 1,000 counts CytoTRACE does not exceed the sets jointly on either draw. The raw arm does not show it there either, so the loss is not credited to depth. November's value was at the boundary, with 20 of 1,000 sets at or above it on each draw.
3. **Xenopus.** On GSE113074 CytoTRACE exceeds the sets on gene count at 1,000 counts, which it did not in November. The raw arm shows the same, so the change comes with dropping 29.7 percent of the cells and computing the score again on the rest, not with thinning.
4. **Two labels in the result file.** "The cell filter or the missing fourth primitive" can only mean the filter on a row where one primitive is removed, because nothing is missing there. "None" says that the outcome at 1,000 counts is November's and is silent on the raw arm. For signalling entropy on GSE113074 it hides that the raw arm differs from both: there the score does not exceed the sets, on PCC(x, degree) or jointly, and in November and at 1,000 counts it does.
5. **Checks made after the result.** Two reviewers made them, and `exploratory_2026_12/equal_depth_checks.py` repeats them with the registered code.
   - Library size. At 1,000 counts it is the same for every cell, at raw depth it is not. With gene count and library size both removed at raw depth, 26 and 8 of 1,000 sets reach CytoTRACE on the two draws of GSE223922. On the first draw it then no longer exceeds them and the row is at the boundary, so the first half of the sentence in item 1 does not hold on both draws under this reading. On GSE106474 and GSE112294 no set reaches it.
   - Matched sets. 1,000 sets matched to CytoTRACE's signature on detection rate and mean expression at 1,000 counts differ from it by at most 5.3 percent. None reaches CytoTRACE on GSE106474, GSE112294 and GSE169210. On GSE223922 997 and 998 do on gene count, 737 and 809 jointly. On GSE113074 881 do on gene count and none jointly; the unsmoothed signature is reached by 241 and by none.
   - One sample left out. CytoTRACE's trend over the 28 samples of GSE106474 at 1,000 counts has p from 0.005 to 0.084 when one of them is left out. Without any one of three samples (ZF3S_WT_DS5, ZF6S_WT_DS5, ZF6S_WT_DS5b) it is not supported, and without any one of three others p is 0.049. It is not supported without batch DS2, DS3 or DS4 either. A reviewer had counted six samples, with 20,000 permutations where the plan has 100,000. The strata and the residual are those of all cells, as in his check. Computed again on the cells left, in a run whose script is not kept here, six samples lose the support (the two of stage 6S, ZF3S_WT_DS5, ZF60_WT_DS2, ZF60_WT_DS3 and ZF75_WT_DS2), with p from 0.008 to 0.084. So the trend hangs on single samples, and how many depends on the design of the check.
   - Random sets through CytoTRACE's own pipeline at 1,000 counts. The stage is written and had been tried on two sets of one data set when this was committed. A reviewer's own version had run on all six data sets, so its answer was known. The run ended on 19 December, after this section was first written. The first 300 of the plan's sets were passed through. At or above CytoTRACE lie on GSE106474 0 on gene count and 0 jointly (as drawn: 0 and 0); on GSE112294 0 on gene count and 0 jointly (as drawn: 0 and 0); on GSE223922 142 on gene count and 136 jointly (as drawn: 28 and 45); on GSE223922b 139 on gene count and 146 jointly (as drawn: 32 and 58); on GSE113074 3 on gene count and 0 jointly (as drawn: 0 and 0); on GSE169210 0 on gene count and 0 jointly (as drawn: 0 and 0). The 97.5th percentile of the sets on gene count rises from 0.155 to 0.269, 0.141 to 0.335, 0.154 to 0.259, 0.180 to 0.270, 0.173 to 0.231, 0.075 to 0.137 in the same order. The sets are drawn from all genes and are not matched in expression. Not registered; no verdict changes.
6. **Reliability of CytoTRACE.** CytoTRACE smooths inside chunks of about 1,000 cells. The split-half check cuts both halves into the same chunks, so the printed value is the favourable one.
7. **Labels read early.** The registered analysis of this plan started at 05:21:44. Before that the stage labels had also been read against the raw arm of GSE113074, in a reviewer's check of ORIGINS that ended at 04:46. The registered run of `equal_depth_scores_2`, started at 04:32:53, had scored the thinned random sets of GSE106474 and GSE113074, and with the three primitives removed these are the bars of E3 to E6 on those series. The code had been fixed at `ab376b9` and the blind files at `f838378`, and neither was changed afterwards.

## `matched_controls`, 2026-12-19, after its run: how the result may be read

Nothing here was registered and nothing changes a verdict: K1, K3 and K5 held, K2 and K4 failed, and 22 of the 24 rows held. An independent judge recomputed every set, floor and verdict with own code and found no difference.

1. **The analysis was started twice.** The first call began at 07:15:11 and was stopped from outside about half a minute later, to give the machine to another job. It had read the stage labels of GSE106474 and finished blocks on gene count there. The second call, at 07:18:45, reused them. Plan, code and manifest were the same. The result file names only the second call.
2. **GSE223922 jointly.** K5 held there because it had predicted no exceedance. All 150 sets lie above CytoTRACE, so the plan's phrase for a failed K4, that the increment lies inside the range, fits gene count only.
3. **GSE112294.** CytoTRACE and its signature rise with stage there at raw depth, against their authors' direction, while the matched sets fall. By the shared rules the exceedance is no support for the score. In the authors' direction it is shown on GSE106474 only.
4. **Mouse.** The signature's place on gene count, with 13 of 1,000 sets at or above it, lies near the line. A judge's second drawing of the matched sets gave 18, which is at the boundary.
5. **Matched sets are no stricter control everywhere.** On gene count their 97.5th percentile is lower than that of the sets from all genes on GSE106474 and GSE112294, and higher on GSE113074 and GSE223922.
6. **What was not matched.** Every matched gene correlates less with gene count than the genes of the signature, by construction: on GSE106474 the mean is 0.093 against 0.306. The increment there cannot be separated from the rule that picks the genes.
7. **Checks by reviewers whose scripts are not kept here.** Without CytoTRACE's smoothing 119 and 31 of 1,000 matched sets reach it on gene count on the two draws of GSE223922, and 689 and 278 jointly, so smoothing alone does not explain the failed K4. The 150 sets in the pipeline are close to one score: the median Spearman correlation between two of them is 0.883 on GSE106474, 0.986 on GSE112294 and 0.994 on GSE223922.
8. **What the pooled cells hide, checked by a reviewer whose script is not kept here.** On GSE106474 the place on gene count holds inside each of the four batches, with 0 of 150 sets at or above CytoTRACE, and without any one stage, batch or sample. The joint place does not: inside batch DS5, which holds seven of the twelve stages, 114 of 150 sets reach CytoTRACE, and none does inside the other three. Without the stage at 75 percent epiboly 3 of 150 reach it. On GSE223922 the place on gene count differs between experiments, from no set inside TC2, TC7 and TC8 to 146 and 150 inside TC1 and TC4. After gene count is removed the 200 sets behind K1 count for far fewer, with a participation ratio between 1.1 and 3.6.
9. **The bound.** The plan's 2.4 percent for no set among 150 is the exact bound. The Wilson interval in the result file ends at 2.497 percent.

## `cytotrace2_staged`, 2026-12-19, after its run: how the result may be read

Nothing here was registered and nothing changes a verdict: C1 to C4 held. An independent judge recomputed the statistics of all five series from the stored scores with own code and found no difference.

1. **C4 removes gene count only.** The plan's fixed sentence joins C3, with four primitives removed, and C4. The paper names what each removes.
2. **The sensitivity column is no unsmoothed score.** `preKNN_CytoTRACE2_Score` has been through a diffusion and a binning. It cannot show how much hangs on smoothing.
3. **Smoothed random sets, checked by reviewers whose scripts are not kept here.** Averaged over 30 neighbours inside the tool's chunks, the random sets reach a joint 97.5th percentile of 0.244 in place of 0.105, and none of 1,000 reaches the score of 0.321. Sent through the same post-processing as the score, they reach 0.28 to 0.31, and 2 to 6 of 1,000 reach it. The exceedance stays and most of the gap goes. The value before the last step, 0.248, is then at the boundary.
4. **Single genes, same reservation.** Dnmt3b alone, unsmoothed, keeps 0.306 jointly. C3 shows information on stage beyond arbitrary genes and no potency.
5. **The trend over embryos** is passed by 359 of 1,000 random sets on gene count (`unit_level_controls`), so C4 alone is weak.
6. **The four descriptive series.** On GSE106474 the trend has p 0.047 although the conditional skill lies below its permutation floor. GSE112294 and GSE223922 pass the tool's limit of 9,000 genes by 19 and 13. The tool warned of many cells with few genes on GSE223922 and GSE113074. The field `an_exceedance_is_support` in the result file describes the direction only.
7. **Files of the method.** None of its weights, gene tables or code is in a tracked file of this repository.

Added later the same day, after a sceptic's report. These checks are not registered either, all concern GSE169210, and their scripts are not kept here.

8. **Item 3, all recipes.** Over seven ways of smoothing the random sets their joint 97.5th percentile lies between 0.233 and 0.308. The score stays above it under each, once at the boundary. With gene count alone removed it is at the boundary under one recipe (19 of 1,000 sets) and inside the sets under another (94 of 1,000).
9. **The contrast with the unsupervised scores.** Averaged over 30 similar cells, signalling entropy, CCAT and MCE exceed the unsmoothed sets jointly (2, 9 and 1 of 1,000 sets at or above them). None of them exceeds sets smoothed in the same way. The contrast does not isolate the training.
10. **The time range.** In the 26 embryos from E7.8 on the score's Spearman correlation with time is 0.001, and 466 of 1,000 sets reach its joint value. Before E7.8 it is -0.523 and no set does. The cut was chosen after the result was seen.
11. **Markers.** Of five pluripotency genes only Dnmt3b comes close. With all five removed as measured the score keeps 0.152 against 0.064, and with the five smoothed as the tool smooths it keeps 0.030 against 0.044.
12. **In the score's favour.** With four primitives removed the trend over embryos has a tau of 0.540, and no random set reaches it. C3 holds with any one of the 18 sort sessions left out, at 0.292 to 0.363.

## `floor_all_sets`, 2026-12-19, after its run: how the result may be read

Written after the run of 09:00. Nothing here was registered and nothing changes a verdict: G1 to G4 held. On all sets the share is above one half in 23 of the 24 combinations of data set and primitive, undecided in one and below in none. Without GSE169210 it is 19 of 20, with the same undecided one: Shannon entropy on GSE106474, 496 of 1,000 sets. A judge who imported none of this code recomputed every skill, count, interval and verdict and found no difference. An auditor and a sceptic then read the plan and the proposed text.

1. **One sentence of the plan was overtaken before the run.** The plan says that no set beyond the first 20 on GSE113074 had been compared with a permutation floor. That was true when it was ratified at 02:02. The raw arm of `equal_depth_controls`, written at 07:15, then put the first 200 sets against a permutation floor on the 89,755 cells that reach 1,000 counts, for three primitives. This analysis started at 09:01. By then three of the four outcomes behind G4 could be foreseen. The prediction was fixed earlier and was not influenced.
2. **The predictions were informed.** Counting the new sets whose stored skill lies above November's median floor gives the right reading in all 24 combinations and each share within four points. Four held predictions are no sign of foresight.
3. **F1 and F2 of `PREREG_breadth_3.md`.** Their registered outcomes are those on 200 sets and do not change. On all sets, and on the new ones alone, F1 would fail, because the share for Shannon entropy on GSE106474 is 49.6 and 49.4 percent. F2 would fail again.
4. **The count of 23 of 24.** GSE223922 is in it twice, and the four primitives are read on the same sets and cells. Without the second draw and without mouse it is 15 of 16.
5. **The mouse series on Shannon entropy is at the edge.** It has 536 of 1,000 sets, and 531 is the smallest count whose whole interval lies above one half. Two reviewers drew all its floors again with their own random numbers and got 531 and 536. On the new sets alone they got 425 of 800, which is undecided, and 430. With an interval corrected for 24 comparisons this share and that for PCC(x, degree) on the second draw of GSE223922 are undecided.
6. **A share near one half does not show a specific floor.** One reviewer measured both ends of the null for all 1,000 sets with Shannon entropy removed. On GSE106474 497 sets lie above their null, 45 inside it and 458 below it. On GSE169210 the counts are 536, 82 and 382. Alignment fixes the sign of a set by its overall trend, so a set whose remainder runs the other way falls below.
7. **What the interval covers.** It covers the draw of gene sets on these cells and labels. The two draws of GSE223922 read 91.3 and 85.2 percent on gene count and 76.6 and 70.0 on Shannon entropy, 4.3 and 3.3 standard errors of a difference between two shares apart. With one permutation applied to all sets at once the share that passes by chance reaches 17 to 29 percent in 2.5 percent of draws on that series; the observed shares were reached in 1 and 2 of 600 such draws on PCC(x, degree).
8. **Negative floors.** With gene count removed the permutation floor is below zero for many sets on GSE223922, and 24 and 20 of the 850 sets with a stored floor pass there with a conditional skill at or below zero. "Above its permutation floor" is the correct wording, "keeps a positive conditional skill" is not.
9. **Comparisons with other shares.** The shares of `equal_depth_controls` are on 200 sets and on the cells that reach 1,000 counts, those of `matched_controls` on matched sets. With PCC(x, degree) removed on GSE223922 the share is 54.9 percent here and 64.5 percent at 1,000 counts, which is no rise: on the same cells at raw depth it is 74.5 percent.
10. **More sets after the plan.** The plan ends with "No further sets or draws are run after this plan". The floors that reviewers drew again (items 5 to 7) are checks of this result. None of them enters a share in the paper, and their scripts are not kept here.
11. **Two more plans of that day** measured a share of sets above a permutation floor after `PREREG_breadth_3.md` had ended with "No further variant is run": `equal_depth_controls` on thinned cells and `matched_controls` on matched sets. Their plans do not mention that sentence. The deviations table of the paper does.

**The count that `unit_level_controls` asked for.** Its plan wanted the sets crossed by the floor over cells and the test over units once this result existed. `unit_level_controls.py cell-floor` wrote it to `unit_level_controls_cell_floor.json` after this run. November kept no floor for sets 51 to 200, so the cross covers 850 of the 1,000 sets.
