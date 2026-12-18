# Rules shared by the six plans of December 2026

This file is part of each plan that names it and is locked with it: `floor_all_sets`, `unit_level_controls`, `equal_depth_controls`, `matched_controls`, `equal_depth_scores_2`, `cytotrace2_staged`.

**Status.** The plans were drafted by an AI agent (Claude Code) under the author's instruction, after every November result was known. Two AI agents that did not write them, one in the role of a statistician and one of a field reviewer, criticised the drafts before ratification, and the text was changed. The author ratifies each plan from a summary in Russian or from the full text; the plan records the time and which of the two it was.

**Lock.** Everything computed without labels is hashed in a manifest that is committed before the stage that reads labels. That stage refuses to run if the plan, this file, its code or the manifest differs from the commit. It records the commit and writes new result files. Nothing under `experiments/specificity` is written.

**"Exceeds".** A score exceeds the random sets if its conditional skill lies above the 97.5th percentile of theirs on the same covariates and cells. The number of sets at or above the score is printed with its Wilson 95 percent interval. Where that interval contains 2.5 percent, the row is labelled "at the boundary", the paper adds that the outcome depends on the sets drawn, and the row carries no sentence in the abstract. The interval covers the draw of sets and says nothing about the draw of cells or embryos.

**Direction.** Alignment takes a score's sign from the labels, so a score can exceed the random sets while it runs against its authors' definition. Every such row prints the score's direction and its authors' polarity. Only an exceedance in the authors' direction with an absolute Spearman correlation of at least 0.1 is called support for the score.

**Smoothing.** CytoTRACE and CytoTRACE 2 smooth their values over similar cells and the random sets are not smoothed. Sentences that compare them say "unsmoothed random gene sets" unless a smoothed family was beaten as well.

**Shares above a floor.** Every share is given as a count with a Wilson 95 percent interval. A specific floor would pass about 2.5 percent of random sets, and the paper gives that reference beside the shares. One half is a convenient line for a prediction and has no other meaning. A share is called above one half if the whole interval is, undecided if the interval contains one half, and below one half if the whole interval is.

**Missing parts.** A prediction that names several cells fails if any finished cell fails. Otherwise it is reported as held on k of m, the rest void. Rows not finished by Monday 21 December 2026, 12:00 Almaty time, are void in v1 and listed as void. No row is left out for another reason.

**Failed and void rows** go into the deviations table of the paper. No other setting is tried after the results are seen. Held and failed predictions are counted per plan and are not added up across plans.

**GSE169210.** It is described as an embryo-resolved mouse series timed by its authors from transcription and size. A high share of random sets there is expected for that reason and is not counted as independent support (`PREREG_breadth.md`).

**GSE223922.** Its two draws share embryos and lanes and count as one series in any sentence about how many series agree: five series, one of them sampled twice. A statement about that series stands as a finding only where its row holds on both draws (`PREREG_breadth_2.md`).

**Thresholds.** One half, 2.5 and 97.5 percent, a Spearman correlation of 0.1, 1,000 counts and the limits on fidelity and balance are conventions. They were taken over from the November plans or set here before the run. None was derived from the data.
