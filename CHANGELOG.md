# Changelog

Versions of `own-baseline` on PyPI. A version's files never change after its tag, and no
registered number of the paper changed in any of them.

## 0.3.0, DAY-OF-TAG

Added

- `own_baseline.requirements`: the three requirements of the paper as documented functions.
  Random gene sets as negative controls (`gene_universe`, `draw_gene_sets`,
  `score_gene_sets`, `control_skill`, `percentile`, `place_among_controls`), the permutation
  floor of one score or of many (`permutation_floors`), the sample as the unit of inference
  (`stratum_residual`, `sample_trend_test`) and equal depth (`thin_counts`).
  `run_requirements` runs the three. Given the registered keys the functions return the
  registered numbers wherever they were compared: `experiments/specificity/library_check.py`
  does so for GSE106474, and the README lists what that check leaves out.
- `ownbaseline requirements`: the same from the command line, on a `.h5ad` or on a plain
  counts table with a cells table. `--example DIR` writes a synthetic series to try it on.
- `reproduce.py --paper`: every generated table and macro of the paper from the committed
  result files, compared with what is committed. CI runs it.
- `reproduce.py --recompute`: those result files again, from the data deposit.
- `OWNBASELINE_DEPOSIT`, the place of the data deposit.

Changed

- `ownbaseline check --kernel weighted` read its floor from the column of another kernel. It
  computes weightedtau with `rank=True` and read the `rank=False` floor, which is lower: at
  n = 39,505 and rho = 0.5 it read 0.0998 where the kernel's own floor is 0.2238. It now reads
  its own column, and the receipt names the kernel it computed. The default kernel, Kendall
  tau_b, is unaffected, and no number of the paper used the weighted floor.
- `floors.KERNELS` has no `weighted-ranked` entry any more; `weighted` is that kernel.

Removed

- `scores/mce.py`, a port of the authors' `MCE.m`, and its tests. The authors' file carries
  no licence. `scores/mce/README.md` says where they publish it. The stored MCE scores are
  unchanged. No wheel held the port or its tests. The source archives of 0.2.3 and 0.2.4 did
  hold `tests/test_mce.py`, and with it a line-by-line transcription of `MCE.m`.

## 0.2.4, 2026-11-29

- `conditional_null.gcm()` and `permutation_floor()` refuse inputs they could not read: a
  NaN, an unknown residual, cells too few to condition on. A score in exact rank agreement
  with its primitive gets no value. On valid input no number changes.

## 0.2.3, 2026-11-29

- First release with `own_baseline.conditional_null`, a floor measured on the user's own cells.
- Package metadata: preferred citation, `codemeta.json`, project URLs.

## 0.2.2, 2026-09-05

- `__version__` agrees with the released version; 0.2.1 still reported 0.2.0.

## 0.2.1, 2026-09-05

- Installs on Python 3.9.

## 0.2.0, 2026-09-04

- First release on PyPI: the command `ownbaseline` with `check`, `floors`, `primitives` and
  `verify`, and the shipped null grid.
