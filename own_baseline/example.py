"""
A small synthetic series for `ownbaseline requirements`, with a known answer.

    ownbaseline requirements --example DIR

writes DIR/counts.csv.gz (cells in rows, genes in columns) and DIR/cells.csv (stage,
embryo, batch and two scores). Eighteen embryos, one per stage in each of three batches,
60 cells each, 800 genes.

What is planted. Many genes drift with stage, so a random gene set orders the cells.
Expression concentrates on fewer genes as stage rises, so at one depth late cells detect
fewer genes; library size rises with stage faster than that, so at raw depth they detect
more. Fifty genes named PRG* fall with stage on top of the drift.

  potency     mean log-normalised expression of the PRG genes. It should pass.
  diversity   detected genes among every second gene. It restates the gene count and
              changes its direction at equal depth.

Both are functions below, so `--score own_baseline.example:potency` lets the command
recompute the score on the thinned counts.
"""
from __future__ import annotations

import csv
import gzip
from pathlib import Path
from typing import Any, Dict, Tuple, Union

import numpy as np

from .requirements import as_counts, log_normalise

__all__ = ["make_series", "write_series", "potency", "diversity"]

STAGES, BATCHES, CELLS_PER_EMBRYO, GENES, PROGRAM = 6, 3, 60, 800, 50


def make_series(seed: int = 7) -> Dict[str, Any]:
    """Counts (cells x genes), gene names, and stage, embryo and batch per cell."""
    rng = np.random.default_rng(seed)
    names = np.array([f"PRG{j + 1:02d}" if j < PROGRAM else f"G{j + 1:03d}" for j in range(GENES)])
    level = rng.normal(0.0, 1.0, GENES)
    drift = np.where(rng.random(GENES) < 0.4, rng.normal(0.0, 0.10, GENES), 0.0)
    level[:PROGRAM], drift[:PROGRAM] = rng.normal(0.8, 0.3, PROGRAM), -0.25
    blocks, stage, embryo, batch = [], [], [], []
    for b in range(BATCHES):
        of_batch = rng.normal(0.0, 0.10, GENES)
        for s in range(1, STAGES + 1):
            of_embryo = drift * s + of_batch + rng.normal(0.0, 0.10, GENES)
            concentration = 1.0 + 0.10 * s + rng.normal(0.0, 0.15, (CELLS_PER_EMBRYO, 1))
            rate = np.exp(level * concentration + of_embryo)
            depth = np.exp(rng.normal(np.log(900.0 + 450.0 * s), 0.2, (CELLS_PER_EMBRYO, 1)))
            blocks.append(rng.poisson(depth * rate / rate.sum(axis=1, keepdims=True)))
            stage += [s] * CELLS_PER_EMBRYO
            embryo += [f"embryo{b * STAGES + s:02d}"] * CELLS_PER_EMBRYO
            batch += [f"batch{b + 1}"] * CELLS_PER_EMBRYO
    return {"counts": np.vstack(blocks), "genes": names, "stage": np.array(stage, dtype=float),
            "embryo": np.array(embryo), "batch": np.array(batch)}


def potency(data: Any) -> np.ndarray:
    """Mean log-normalised expression of the PRG genes. `data` carries X and var_names, as an AnnData does."""
    cols = np.flatnonzero([str(g).startswith("PRG") for g in data.var_names])
    return np.asarray(log_normalise(data.X)[0][:, cols].mean(axis=1)).ravel()


def diversity(data: Any) -> np.ndarray:
    """Genes detected among every second gene."""
    return np.asarray((as_counts(data.X)[:, ::2] > 0).sum(axis=1)).ravel().astype(float)


def write_series(folder: Union[str, Path], seed: int = 7) -> Tuple[Path, Path]:
    """Write counts.csv.gz and cells.csv into the folder and return their paths."""
    from types import SimpleNamespace
    d = make_series(seed)
    view = SimpleNamespace(X=d["counts"], var_names=d["genes"])
    p, v = potency(view), diversity(view)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    ids = [f"cell{i + 1:04d}" for i in range(len(p))]
    counts, cells = folder / "counts.csv.gz", folder / "cells.csv"
    with gzip.open(counts, "wt", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", *d["genes"]])
        w.writerows([i, *row] for i, row in zip(ids, d["counts"].tolist()))
    with open(cells, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", "stage", "embryo", "batch", "potency", "diversity"])
        w.writerows([i, int(s), e, b, repr(float(a)), int(g)]
                    for i, s, e, b, a, g in zip(ids, d["stage"], d["embryo"], d["batch"], p, v))
    return counts, cells
