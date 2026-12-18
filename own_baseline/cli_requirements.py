"""
`ownbaseline requirements`: random gene sets, the sample as the unit, equal depth.

    ownbaseline requirements cells.h5ad --score obs:cytotrace --ordinal obs:stage \\
        --ordinal-source experimental --sample obs:embryo --batch obs:lane
    ownbaseline requirements counts.csv.gz --cells cells.csv --score obs:myscore ...
    ownbaseline requirements --example DIR

The arithmetic is own_baseline.requirements.run_requirements. This module reads the input,
prints the result and writes the receipt. It takes raw counts, because two of the three
requirements are computed from them, and it reads them from a .h5ad or from a plain table.

A stored score cannot be read at equal depth: it carries the depth it was computed at. The
command therefore recomputes a score that is given as module:callable, reads one that was
recomputed elsewhere through --score-at-depth, and otherwise writes the thinned counts with
--write-thinned and says that the third requirement was not decided.
"""
from __future__ import annotations

import csv
import gzip
import json
import sys
import textwrap
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp

from . import requirements as rq
from . import style as _s

__all__ = ["add_parser", "cmd_requirements", "read_counts_table"]

TABLE_SUFFIXES = (".csv", ".tsv", ".txt", ".csv.gz", ".tsv.gz", ".txt.gz")
NO_LABEL = ("", "nan", "NaN", "NA", "<NA>", "None")


# ------------------------------------------------------------------ the input

def _die(msg, code=2):
    from .cli import _die as die
    die(msg, code)


class _Columns(dict):
    """The columns of a cells table, with the two things the CLI asks of an AnnData .obs."""
    @property
    def columns(self):
        return list(self)

    def __getitem__(self, name):
        return SimpleNamespace(values=dict.__getitem__(self, name))


def _is_table(path):
    return str(path).lower().endswith(TABLE_SUFFIXES)


def _open(path):
    return gzip.open(path, "rt", newline="") if str(path).endswith(".gz") else open(path, newline="")


def _delimiter(path):
    return "," if ".csv" in Path(path).name.lower() else "\t"


def read_counts_table(path, genes_in_rows=False):
    """
    A counts table as (CSR cells x genes, cell ids, gene names).

    One line per cell and one column per gene, the cell id first and a header line of gene
    names; genes_in_rows reads the transposed layout. Read line by line, so only the
    non-zero counts are held.
    """
    indptr, indices, data, ids = [0], [], [], []
    with _open(path) as fh:
        rows = csv.reader(fh, delimiter=_delimiter(path))
        head = next(rows, None)
        if not head or len(head) < 2:
            _die(f"{path}: expected a header line and a delimiter that matches the suffix "
                 f"(comma for .csv, tab for .tsv and .txt)")
        for i, row in enumerate(rows, 2):
            if not row:
                continue
            # R writes a header one name short, with no name over the row names
            names = head[1:] if len(head) == len(row) else head
            if len(row) != len(names) + 1:
                _die(f"{path}: line {i} has {len(row)} fields, the header {len(head)}")
            try:
                v = np.array(row[1:], dtype=float)
            except ValueError:
                _die(f"{path}: line {i} holds something that is not a number")
            nz = np.flatnonzero(v)
            ids.append(row[0])
            indices.append(nz)
            data.append(v[nz])
            indptr.append(indptr[-1] + len(nz))
    if not ids:
        _die(f"{path}: no line after the header")
    x = sp.csr_matrix((np.concatenate(data), np.concatenate(indices), np.array(indptr)), shape=(len(ids), len(names)))
    ids, names = np.array(ids), np.array(names)
    return (x.T.tocsr(), names, ids) if genes_in_rows else (x, ids, names)


def _read_cells_table(path, ids):
    """The cells table as columns in the order of the counts table's cells."""
    with _open(path) as fh:
        rows = [r for r in csv.reader(fh, delimiter=_delimiter(path)) if r]
    head, body = rows[0], rows[1:]
    at = {r[0]: i for i, r in enumerate(body)}
    if len(at) != len(body):
        _die(f"--cells {path}: {len(body) - len(at)} cell ids are repeated")
    absent = [c for c in ids if c not in at]
    if absent:
        _die(f"--cells {path}: {len(absent):,} of the {len(ids):,} cells of the counts table are not in it, "
             f"{str(absent[0])!r} among them. The first column of both must be the cell id; if the counts "
             f"table has one line per gene, pass --genes-in-rows")
    order = [at[c] for c in ids]
    return _Columns({name: np.array([body[i][j] for i in order]) for j, name in enumerate(head) if j})


def _load(args):
    """
    The input as an object with var_names, obs_names, obs and the raw counts in X, and the counts.

    X holds the counts even where a .h5ad keeps them in a layer, because a callable score is
    called twice, on these cells and on the thinned ones, and has to find the same thing there.
    """
    if not _is_table(args.data):
        from .cli import _load_adata
        if args.cells or args.genes_in_rows:
            _die("--cells and --genes-in-rows go with a counts table; a .h5ad carries its own .obs")
        ad = _load_adata(args.data)
        if args.layer and args.layer not in ad.layers:
            _die(f"no layer {args.layer!r}. Present: {', '.join(sorted(ad.layers)) or 'none'}")
        raw = ad.layers[args.layer] if args.layer else ad.X
    else:
        x, ids, genes = read_counts_table(args.data, args.genes_in_rows)
        obs = _read_cells_table(args.cells, ids) if args.cells else _Columns()
        ad = SimpleNamespace(X=x, var_names=genes, obs_names=ids, obs=obs, n_obs=len(ids))
        raw = x
    try:
        ad.X = rq.as_counts(raw)
        return ad, ad.X
    except ValueError as e:
        _die(f"{args.data}: {e}" + ("" if _is_table(args.data) else ". Pass --layer NAME if the counts are in a layer"))


def _subset(ad, x, rows, layer=None):
    """The same kind of object on some of the cells, with x as its matrix and as its counts layer."""
    if hasattr(ad, "obs_keys"):                                     # an AnnData
        import anndata
        return anndata.AnnData(X=x.copy(), obs=ad.obs.iloc[rows].copy(), var=ad.var.copy(),
                               layers={layer: x.copy()} if layer else None)
    obs = _Columns({k: dict.__getitem__(ad.obs, k)[rows] for k in ad.obs.columns})
    return SimpleNamespace(X=x, var_names=ad.var_names, obs_names=ad.obs_names[rows], obs=obs, n_obs=len(rows))


def _numbers(spec, ad, what):
    from .cli import _read_vector
    try:
        return _read_vector(spec, ad, what)[0]
    except ValueError:
        _die(f"--{what} {spec!r} is not a column of numbers")


def _labels(spec, ad, n, what):
    """One label per cell, from obs:<column> or from a file with one label per line."""
    if spec.startswith("obs:"):
        if spec[4:] not in ad.obs:
            _die(f"no .obs column {spec[4:]!r}. Present: {', '.join(sorted(map(str, ad.obs.columns))[:12])}")
        return np.asarray(ad.obs[spec[4:]].values).astype(str)
    if not Path(spec).is_file():
        _die(f"--{what} {spec!r} is neither obs:<column> nor an existing file")
    with open(spec) as fh:
        v = [ln.strip().split(",")[0] for ln in fh if ln.strip()]
    v = v[1:] if len(v) == n + 1 else v                             # a header line
    if len(v) != n:
        _die(f"--{what} {spec} holds {len(v)} labels for {n} cells")
    return np.array(v)


def _primitives(args, ad, x, n):
    """(name -> vector, what is missing and why), computed from the sparse counts unless a vector was given."""
    from .cli import PRIMITIVE_NAMES, load_scaffold, primitives_from_file
    from_file = primitives_from_file(args)
    have, missing = {}, []
    for w in args.primitive or list(PRIMITIVE_NAMES):
        label, spec = PRIMITIVE_NAMES[w], getattr(args, w.replace("-", "_"), None)
        if label in from_file:
            have[label] = from_file[label]
        elif spec:
            have[label] = _numbers(spec, ad, w)
        elif w == "gene-count":
            have[label] = rq.detected_genes(x)
        elif w == "entropy":
            have[label] = rq.shannon_entropy(x)
        elif w == "log-libsize":
            have[label] = np.log10(np.asarray(x.sum(axis=1)).ravel() + 1.0)
        else:
            sc = load_scaffold(args, ad)
            if sc is None:
                missing.append((label, "needs an interaction scaffold: --scaffold, or --string-links with "
                                       "--string-info, or the vector itself with --pcc-degree"))
                continue
            have[label] = rq.degree_correlation(rq.log_normalise(x)[0][:, sc["col_idx"]], sc["degree"])
    for k, v in have.items():
        if len(v) != n:
            _die(f"primitive {k!r} has length {len(v)}, the matrix has {n} cells")
    return have, missing


def _write_thinned(path, thin):
    if str(path).endswith(".h5ad"):
        if not hasattr(thin, "write_h5ad"):
            _die("--write-thinned to .h5ad needs a .h5ad input; write a .csv.gz instead")
        thin.write_h5ad(path)
    elif _is_table(path):
        with (gzip.open(path, "wt", newline="") if str(path).endswith(".gz") else open(path, "w", newline="")) as fh:
            w = csv.writer(fh, delimiter=_delimiter(path))
            w.writerow(["cell", *thin.var_names])
            x = sp.csr_matrix(thin.X)
            for i, c in enumerate(thin.obs_names):
                w.writerow([c, *x[i].toarray().ravel().astype(int).tolist()])
    else:
        _die(f"--write-thinned {path}: the suffix must be .h5ad, .csv, .tsv or either with .gz")


# ---------------------------------------------------------------- the command

def cmd_requirements(args):
    if args.example:
        from .example import write_series
        counts, cells = write_series(args.example)
        print(f"wrote {counts} and {cells}: a synthetic series of 1,080 cells and 800 genes\n")
        for score in ("potency", "diversity"):
            print(f"  ownbaseline requirements {counts} --cells {cells} \\\n"
                  f"      --score own_baseline.example:{score} --ordinal obs:stage \\\n"
                  f"      --ordinal-source experimental --sample obs:embryo --batch obs:batch\n")
        return 0
    from .cli import _receipt, _sha256_array, refuse_ordinal
    absent = [f"--{k.replace('_', '-')}" for k in ("score", "ordinal", "ordinal_source") if not getattr(args, k)]
    if not args.data or absent:
        _die("requirements needs " + " and ".join((["a .h5ad or a counts table"] if not args.data else []) + absent)
             + ". `ownbaseline requirements --example DIR` writes a small series to try it on")
    refuse_ordinal(args)
    if args.depth < 1 or args.sets < 1 or args.genes_per_set < 1:
        _die("--depth, --sets and --genes-per-set must be positive")

    ad, x = _load(args)
    n = x.shape[0]
    score, ordinal = _numbers(args.score, ad, "score"), _numbers(args.ordinal, ad, "ordinal")
    for what, v in (("score", score), ("ordinal", ordinal)):
        if len(v) != n:
            _die(f"--{what} holds {len(v)} values, the matrix has {n} cells")
    sample = _labels(args.sample, ad, n, "sample") if args.sample else None
    batch = _labels(args.batch, ad, n, "batch") if args.batch else None
    if batch is not None and sample is None:
        _die("--batch stratifies the test over samples, so it needs --sample")
    prims, missing = _primitives(args, ad, x, n)
    if not prims:
        _die("no primitive could be computed. " + "; ".join(f"{k}: {why}" for k, why in missing))

    mask = np.isfinite(score) & np.isfinite(ordinal)
    for v in prims.values():
        mask &= np.isfinite(v)
    for v in (sample, batch):
        if v is not None:
            mask &= ~np.isin(v, NO_LABEL)                           # cells without a label are not one more sample
    rows = np.flatnonzero(mask)
    if len(rows) < n:
        score, ordinal, x = score[rows], ordinal[rows], x[rows]
        prims = {k: v[rows] for k, v in prims.items()}
        sample = None if sample is None else sample[rows]
        batch = None if batch is None else batch[rows]
        ad = _subset(ad, x, rows, args.layer)
    levels = np.unique(ordinal)
    if len(levels) < 3:
        _die(f"the ordinal has {len(levels)} distinct levels. Three is the minimum this tool will run on.", 3)

    callable_score = ":" in args.score and not args.score.startswith("obs:") and not Path(args.score).is_file()

    written = []

    def rescore(keep, thinned):
        if not (callable_score or args.write_thinned or args.score_at_depth):
            return None
        if args.score_at_depth:
            v = _numbers(args.score_at_depth, None, "score-at-depth")
            if len(v) != len(keep):
                _die(f"--score-at-depth holds {len(v):,} values; {len(keep):,} cells reach {args.depth:,} counts, in the "
                     f"row order of the file --write-thinned writes with the same --seed and --depth")
            return v
        thin = _subset(ad, thinned, keep, args.layer)
        if args.write_thinned:
            _write_thinned(args.write_thinned, thin)
            written.append(args.write_thinned)
        return _numbers(args.score, thin, "score") if callable_score else None

    prog = _s.Progress(enabled=not args.quiet)

    def on_step(label, j, k):
        prog.update(f"  {_s.accent('·')} {label}  {_s.dim(f'{j:,}/{k:,}')}")

    try:
        res = rq.run_requirements(x, score, ordinal, prims, sample=sample, batch=batch, rescore=rescore,
                                  n_sets=args.sets, genes_per_set=args.genes_per_set, depth=args.depth,
                                  n_draws=args.draws, n_perm=args.permutations, floor_sets=args.floor_sets,
                                  seed=args.seed, on_step=on_step)
    except ValueError as e:
        prog.done()
        _die(str(e))
    prog.done()
    report = {"command": "requirements", "score_name": args.score, "ordinal_spec": args.ordinal,
              "ordinal_source_declared": args.ordinal_source, "ordinal_levels": int(len(levels)),
              "n_input": n, "n_used": int(len(rows)), "n_dropped": n - int(len(rows)),
              "primitives_not_computed": [{"primitive": k, "reason": w} for k, w in missing],
              "thinned_counts_written_to": written[0] if written else None, **res}
    args.kernel = "taub"
    report["receipt"] = _receipt(args, {
        "n": int(len(rows)), "ordinal_levels": int(len(levels)),
        "sha256": {"score": _sha256_array(score), "ordinal": _sha256_array(ordinal), "counts": _sha256_array(x.data),
                   **{k: _sha256_array(v) for k, v in prims.items()}}})
    to_stdout = args.json != "-"
    _print(report, args, out=sys.stdout if to_stdout else sys.stderr)
    if args.json == "-":
        json.dump(report, sys.stdout, indent=2)
        sys.stdout.write("\n")
    elif args.json:
        Path(args.json).write_text(json.dumps(report, indent=2))
        print(f"\nwrote {args.json}")
    return 0 if all(res[k]["ran"] for k in ("random_gene_sets", "sample_level", "equal_depth")) else 1


def _print(r, args, out):
    from . import __author__, __version__
    L = []

    def put(line, context=False):
        """One line of the report. --quiet drops the lines marked as context."""
        if not (context and args.quiet):
            L.append(line)

    def note(text, context=False):
        for seg in textwrap.wrap(text, 74, break_on_hyphens=False):
            put("    " + seg, context)

    drop = f", dropped {r['n_dropped']:,} with a missing value or label" if r["n_dropped"] else ""
    put(f"  score    {r['score_name']}", True)
    put(f"  ordinal  {r['ordinal_spec']}  " + _s.dim(f"{r['ordinal_levels']} levels"), True)
    put(f"  n        {r['n_used']:,} cells, {r['genes']:,} genes{_s.dim(drop)}   {_s.dim('seed ' + str(args.seed))}   "
        f"{_s.dim(r['receipt']['kernel'])}", True)

    one = r["random_gene_sets"]
    put("", True)
    put(_s.section("1  RANDOM GENE SETS") + _s.dim(f"   {one['sets']:,} sets of {one['genes_per_set']} genes out of {one['universe']:,}"))
    held, lost = [], []
    for name, row in one["by_primitive"].items():
        put(f"    vs {name}")
        if row.get("refused"):
            put(f"      NO VALUE. {row['refused']}.")
            lost.append(name)
            continue
        fl = f"   own floor {row['permutation_floor']:+.4f}" if "permutation_floor" in row else ""
        put(f"      conditional skill {row['conditional_skill']:+.4f}{_s.dim(fl)}")
        put(f"      random sets       {row['control_median']:+.4f} median, {row['control_p975']:+.4f} at the 97.5th percentile")
        share = row.get("random_sets_above_their_floor")
        if share:
            put(f"                        {share['share']:.0%} of the first {share['sets']} sit above their own permutation floor")
        (held if row["exceeds_p975"] else lost).append(name)
        put("      " + (_s.good("-> ABOVE the random sets") if row["exceeds_p975"] else _s.bad("-> NOT ABOVE the random sets"))
            + f"   percentile {100 * row['percentile']:.1f}")

    two = r["sample_level"]
    put("", True)
    put(_s.section("2  THE SAMPLE AS THE UNIT"))
    sup, against, unsup = [], [], []
    if not two["ran"]:
        note("NOT RUN: " + two["reason"] + ".")
        note("Cells of one sample are not independent, so a p-value over cells says little. Pass --sample, and --batch where "
             "samples were processed in batches.", True)
    else:
        for name, t in two["by_primitive"].items():
            if t.get("refused"):
                put(f"    vs {name:22s} NO VALUE, the score is a rank-preserving function of it")
                unsup.append(name)
                continue
            (unsup if not t["supported"] else sup if t["S"] > 0 else against).append(name)
            put(f"    vs {name:22s} tau {t['tau']:+.3f}   p {t['p_two_sided']:.5f}   "
                + (_s.bad("-> NOT SUPPORTED") if not t["supported"] else
                   _s.good("-> SUPPORTED") if t["S"] > 0 else _s.warn("-> SUPPORTED, against the score's own direction")))
        t = next((t for t in two["by_primitive"].values() if "samples" in t), None)
        if t:
            note(f"{t['samples_in_tested_batches']} of {t['samples']} samples in {t['batches']} batch{'es' if t['batches'] > 1 else ''}, "
                 f"{t['n_perm']:,} permutations of the stage between samples" + (" of a batch." if two["batches_given"] else "."), True)
            if t["samples_dropped"]:
                note(f"{t['samples_dropped']} samples with fewer than {rq.MIN_CELLS_PER_SAMPLE} cells were left out.", True)
            least = 2 / t["arrangements"]
            if least >= rq.ALPHA:
                note(f"NOTE: the design allows {t['arrangements']} distinct stage assignments, and the reverse of one is as extreme "
                     f"as the one itself. The exact two-sided p cannot fall below 2/{t['arrangements']} = {least:.2g}, and this "
                     f"test asks for a p below {rq.ALPHA}.")

    three = r["equal_depth"]
    put("", True)
    put(_s.section("3  EQUAL DEPTH") + _s.dim(f"   {three['cells_at_depth']:,} of {r['n_used']:,} cells hold {three['depth']:,} counts"))
    put(f"    library size against the ordinal, Spearman {three['spearman_library_size_with_ordinal']:+.3f}")
    if "detected_genes" in three:
        put(_s.dim(f"    {'Spearman with the ordinal':26s} {'all cells':>10s} {'those cells':>12s} {'equal depth':>12s}"))
        for label, key in (("gene count", "detected_genes"), ("the score", "score")):
            v = three.get(key)
            if v:
                flips = np.sign(v["raw_on_kept_cells"]) != np.sign(v["equal_depth"])
                put(f"    {label:26s} {v['raw']:>+10.3f} {v['raw_on_kept_cells']:>+12.3f} {v['equal_depth']:>+12.3f}"
                    + ("   " + _s.warn("CHANGES SIGN") if flips else ""))
                if np.sign(v["raw"]) != np.sign(v["raw_on_kept_cells"]):
                    note(f"NOTE: leaving out the {r['n_used'] - three['cells_at_depth']:,} cells below {three['depth']:,} counts "
                         f"changes the sign of {label} at raw depth. That change comes from which cells are read. The mark "
                         f"CHANGES SIGN compares the last two columns, the same cells at two depths.")
    if not three["ran"]:
        note("NOT DECIDED for the score: " + three["reason"] + ".")
        if three.get("score_recomputed") is False:
            if r["thinned_counts_written_to"]:
                note(f"The thinned counts are in {r['thinned_counts_written_to']}. Compute the score on them and pass the values "
                     f"back with --score-at-depth, one per row of that file, with the same --seed and --depth.", True)
            else:
                note("Give the score as module:callable, or write the thinned counts with --write-thinned, score them, and pass "
                     "the values back with --score-at-depth.", True)
    elif three.get("refused"):
        put(f"    NO VALUE. {three['refused']}.")
    else:
        ok = three["clears_permutation_floor"]
        put(f"    conditional skill on the gene count at equal depth {three['conditional_skill_on_gene_count']:+.4f}, "
            f"floor {three['permutation_floor']:+.4f}")
        put("    " + (_s.good("-> CLEARS its floor at equal depth") if ok else _s.bad("-> DOES NOT CLEAR its floor at equal depth")))

    put("", True)
    line = ("above the random sets on every condition" if not lost else
            f"above the random sets on {', '.join(held)}; not on {', '.join(lost)}" if held else "above the random sets on none")
    put("  " + _s.head("SUMMARY") + f"  1  {line}")
    if not two["ran"]:
        line = "not run"
    elif not against and not unsup:
        line = "supported on every primitive"
    else:
        line = "; ".join(f"{word} {', '.join(on)}" for word, on in
                         (("supported on", sup), ("against the score on", against), ("not on", unsup)) if on)
    put(f"           2  {line}")
    put("           3  " + ("not decided for the score" if not three["ran"] else
                              ("the score changes direction at equal depth" if three["score_changes_direction"] else
                               "the score keeps its direction at equal depth")
                              + (", on the cells that reach it" if three["dropped_cells_change_direction"] else "")))
    put("  Scope: the three ask whether a score orders cells beyond arbitrary genes, whether", True)
    put("  the order holds over samples, and whether sequencing depth sets its direction. None", True)
    put("  of them asks whether the score measures potency.", True)
    if r["primitives_not_computed"]:
        put("", True)
        put(_s.section("NOT COMPUTED, and therefore not controlled for"))
        for m in r["primitives_not_computed"]:
            note(f"{m['primitive']}: {m['reason']}")
    title = f"own-baseline {__version__}"
    if __author__:
        title += f"  {_s.dim('·')}  {_s.volt(__author__)}"
    for line in _s.frame(L, title):
        out.write(line + "\n")


def add_parser(sub, add_input_args, add_global_flags):
    import argparse
    p = sub.add_parser(
        "requirements", formatter_class=argparse.RawDescriptionHelpFormatter,
        help="random gene sets, the sample as the unit, equal depth",
        description="Three requirements a score has to meet beyond its own floor:\n\n"
                    "  1  its conditional skill is above that of random gene sets on the same cells\n"
                    "  2  its residual trend holds over the samples the stages were assigned to\n"
                    "  3  its direction holds when every cell is drawn down to one depth",
        epilog="Raw counts are needed. Exit code 1 means that at least one of the three did not run;\n"
               "the output says which and what it needs.")
    add_input_args(p, required=False)
    p.add_argument("--ordinal-source", choices=["experimental", "derived"],
                   help="required, as in `check`: experimental, or derived, which is refused")
    p.add_argument("--sample", metavar="LABELS", help="the biological sample of each cell, obs:<col> or a file with one label per line")
    p.add_argument("--batch", metavar="LABELS", help="the batch of each cell; stages are permuted between the samples of a batch only")
    p.add_argument("--cells", metavar="TABLE", help="with a counts table: the per-cell table obs:<col> reads, the cell id in its first column")
    p.add_argument("--genes-in-rows", action="store_true", help="the counts table holds one line per gene")
    p.add_argument("--layer", help="with a .h5ad: the layer that holds the raw counts, instead of .X")
    p.add_argument("--sets", type=int, default=rq.N_SETS, help="random gene sets (default 1000)")
    p.add_argument("--genes-per-set", type=int, default=rq.GENES_PER_SET, help="genes in a set (default 200)")
    p.add_argument("--floor-sets", type=int, default=0, metavar="N",
                   help="also measure how many of the first N random sets sit above their own permutation floor; slow on large data")
    p.add_argument("--depth", type=int, default=rq.DEPTH, help="counts per cell for the third requirement (default 1000)")
    p.add_argument("--score-at-depth", metavar="VEC", help="the score recomputed on the thinned counts, a .csv or .npy with one value per kept cell")
    p.add_argument("--write-thinned", metavar="PATH", help="write the thinned counts, .h5ad or .csv.gz, to score them yourself")
    p.add_argument("--draws", type=int, default=rq.N_DRAWS, help="draws of each permutation floor (default 200)")
    p.add_argument("--permutations", type=int, default=rq.N_PERM, help="permutations of the sample test (default 100000)")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--json", metavar="PATH", help="write the full report here; \"-\" writes it to stdout and the prose to stderr")
    p.add_argument("--i-checked-this-is-not-derived", dest="i_checked", action="store_true")
    p.add_argument("--example", metavar="DIR", help="write a small synthetic series there, print the commands to run on it, and exit")
    add_global_flags(p, suppress=True)
    p.set_defaults(func=cmd_requirements)
