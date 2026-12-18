"""`ownbaseline requirements` from the command line: the two inputs, the guards, the exit codes."""
import csv
import gzip
import json

import numpy as np
import pytest

from own_baseline import example
from own_baseline.cli import main
from own_baseline.cli_requirements import read_counts_table

FAST = ["--sets", "60", "--draws", "40", "--permutations", "2000", "--primitive", "gene-count", "--primitive", "entropy"]
STAGED = ["--ordinal", "obs:stage", "--ordinal-source", "experimental"]
UNITS = ["--sample", "obs:embryo", "--batch", "obs:batch"]


@pytest.fixture(scope="module")
def series(tmp_path_factory):
    return example.write_series(tmp_path_factory.mktemp("series"))


def _run(args, tmp):
    out = tmp / "r.json"
    if out.exists():
        out.unlink()
    try:
        code = main(["requirements", *map(str, args), "--json", str(out), "-q"])
    except SystemExit as e:
        code = int(e.code or 0)
    return code, (json.loads(out.read_text()) if out.is_file() else None)


def _table(series, *more, score="obs:potency"):
    return [series[0], "--cells", series[1], "--score", score, *STAGED, *FAST, *more]


def test_the_example_is_written_and_its_commands_are_printed(tmp_path, capsys):
    assert main(["requirements", "--example", str(tmp_path / "d")]) == 0
    text = capsys.readouterr().out
    assert (tmp_path / "d" / "counts.csv.gz").is_file() and (tmp_path / "d" / "cells.csv").is_file()
    assert "--score own_baseline.example:potency" in text and "--sample obs:embryo" in text


def test_a_callable_score_runs_all_three_and_exits_zero(series, tmp_path):
    code, r = _run(_table(series, *UNITS, score="own_baseline.example:potency"), tmp_path)
    assert code == 0
    assert all(r[k]["ran"] for k in ("random_gene_sets", "sample_level", "equal_depth"))
    assert r["receipt"]["own_baseline_version"] and set(r["receipt"]["sha256"]) >= {"score", "ordinal", "counts"}
    assert r["sample_level"]["by_primitive"]["gene_count"]["samples"] == 18


def test_a_column_runs_the_first_and_the_exit_code_says_what_is_missing(series, tmp_path, capsys):
    code, r = _run(_table(series), tmp_path)
    assert code == 1 and r["random_gene_sets"]["ran"]
    assert not r["sample_level"]["ran"] and not r["equal_depth"]["ran"]
    text = capsys.readouterr().out
    assert "NOT RUN" in text and "NOT DECIDED" in text


def test_a_score_computed_on_the_thinned_file_gives_the_callable_s_answer(series, tmp_path):
    thin = tmp_path / "thin.csv.gz"
    _run(_table(series, "--write-thinned", thin), tmp_path)
    x, ids, genes = read_counts_table(thin)
    assert np.all(np.asarray(x.sum(axis=1)).ravel() == 1000)
    np.save(tmp_path / "s.npy", example.potency(type("D", (), {"X": x, "var_names": genes})))
    _, by_hand = _run(_table(series, "--score-at-depth", tmp_path / "s.npy"), tmp_path)
    _, by_call = _run(_table(series, score="own_baseline.example:potency"), tmp_path)
    assert by_hand["equal_depth"] == by_call["equal_depth"]
    code, _ = _run(_table(series, "--depth", "900", "--score-at-depth", tmp_path / "s.npy"), tmp_path)
    assert code == 2                                        # another depth keeps other cells


def test_a_score_that_is_constant_at_depth_is_not_decided_and_gets_no_advice_to_rescore(series, tmp_path, capsys):
    np.save(tmp_path / "s.npy", np.zeros(1068))
    code, r = _run(_table(series, "--score-at-depth", tmp_path / "s.npy"), tmp_path)
    assert code == 1 and "NaN" not in (tmp_path / "r.json").read_text()
    text = _words(capsys)
    assert "NOT DECIDED for the score: the recomputed score is the same in every cell" in text
    assert "3 not decided for the score" in text and "Give the score as" not in text


def test_a_table_with_genes_in_rows_and_cells_in_another_order_reads_the_same(series, tmp_path):
    x, ids, genes = read_counts_table(series[0])
    turned = tmp_path / "genes_in_rows.tsv"
    with open(turned, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(ids)                                     # as R writes it, no name over the row names
        w.writerows([g, *col] for g, col in zip(genes, x.T.toarray().astype(int).tolist()))
    with open(series[1], newline="") as fh:
        rows = list(csv.reader(fh))
    shuffled = tmp_path / "cells.csv"
    with open(shuffled, "w", newline="") as fh:
        csv.writer(fh).writerows([rows[0], *rows[:0:-1]])
    _, a = _run(_table(series, *UNITS), tmp_path)
    _, b = _run([turned, "--genes-in-rows", "--cells", shuffled, "--score", "obs:potency", *STAGED, *FAST, *UNITS], tmp_path)
    for k in ("random_gene_sets", "sample_level", "equal_depth"):
        assert a[k] == b[k]


def test_an_h5ad_gives_the_table_s_answer_and_the_layer_is_read(series, tmp_path):
    ad = pytest.importorskip("anndata")
    import pandas as pd
    x, ids, genes = read_counts_table(series[0])
    obs = pd.read_csv(series[1], index_col=0)
    a = ad.AnnData(X=np.log1p(x.toarray()), obs=obs, var=pd.DataFrame(index=genes))
    a.layers["counts"] = x
    path = tmp_path / "cells.h5ad"
    a.write_h5ad(path)
    args = ["--score", "obs:potency", *STAGED, *FAST, *UNITS]
    assert _run([path, *args], tmp_path)[0] == 2            # .X is not counts
    _, from_h5ad = _run([path, "--layer", "counts", *args], tmp_path)
    _, from_table = _run(_table(series, *UNITS), tmp_path)
    for k in ("random_gene_sets", "sample_level", "equal_depth"):
        assert from_h5ad[k] == from_table[k]
    # a callable finds the raw counts in .X at both depths, though .X of the file is normalised
    called = ["--score", "own_baseline.example:potency", *STAGED, *FAST, *UNITS]
    _, from_h5ad = _run([path, "--layer", "counts", *called], tmp_path)
    _, from_table = _run(_table(series, *UNITS, score="own_baseline.example:potency"), tmp_path)
    for k in ("random_gene_sets", "sample_level", "equal_depth"):
        assert from_h5ad[k] == from_table[k]


def test_cells_with_a_missing_score_or_label_are_dropped_and_counted(series, tmp_path):
    with open(series[1], newline="") as fh:
        rows = list(csv.reader(fh))
    for i, col, gap in ((1, "potency", "nan"), (50, "embryo", ""), (400, "embryo", "NA")):
        rows[i][rows[0].index(col)] = gap
    cells = tmp_path / "cells.csv"
    with open(cells, "w", newline="") as fh:
        csv.writer(fh).writerows(rows)
    _, r = _run([series[0], "--cells", cells, "--score", "obs:potency", *STAGED, *FAST, *UNITS], tmp_path)
    assert (r["n_input"], r["n_used"], r["n_dropped"]) == (1080, 1077, 3)
    assert r["sample_level"]["by_primitive"]["gene_count"]["samples"] == 18, "a gap became a sample"


def _words(capsys):
    """What was printed, without the frame and on one line."""
    return " ".join(capsys.readouterr().out.translate({ord(c): " " for c in "│▌"}).split())


def _write(path, rows):
    with open(path, "w", newline="") as fh:
        csv.writer(fh).writerows(rows)
    return path


def test_a_design_that_cannot_reach_the_level_is_told_its_bound(series, tmp_path, capsys):
    with open(series[1], newline="") as fh:
        head, *cells = csv.reader(fh)
    with gzip.open(series[0], "rt", newline="") as fh:
        genes, *counts = csv.reader(fh)
    four = [i for i, c in enumerate(cells) if c[head.index("embryo")] in ("embryo01", "embryo02", "embryo03", "embryo04")]
    _, r = _run([_write(tmp_path / "x.csv", [genes, *(counts[i] for i in four)]), "--cells",
                 _write(tmp_path / "c.csv", [head, *(cells[i] for i in four)]), "--score", "obs:potency", *STAGED, *FAST,
                 "--sample", "obs:embryo"], tmp_path)
    tests = r["sample_level"]["by_primitive"].values()
    assert all(t["arrangements"] == 24 and t["p_two_sided"] > 0.06 for t in tests)
    assert "cannot fall below 2/24 = 0.083" in _words(capsys)
    _run(_table(series, *UNITS), tmp_path)
    assert "cannot fall below" not in _words(capsys)


def test_a_sign_changed_by_the_cells_left_out_gets_a_line_of_its_own(tmp_path, capsys):
    from test_requirements import shallow_cells_against_the_trend
    x, stage, score, deep = shallow_cells_against_the_trend()
    ids = [f"c{i}" for i in range(len(stage))]
    counts = _write(tmp_path / "x.csv", [["cell", *(f"g{j}" for j in range(x.shape[1]))], *([i, *row] for i, row in zip(ids, x.tolist()))])
    cells = _write(tmp_path / "c.csv", [["cell", "stage", "score"], *zip(ids, stage, score)])
    np.save(tmp_path / "s.npy", score[deep])
    _, r = _run([counts, "--cells", cells, "--score", "obs:score", "--score-at-depth", tmp_path / "s.npy", *STAGED, *FAST], tmp_path)
    assert not r["equal_depth"]["score_changes_direction"] and r["equal_depth"]["dropped_cells_change_direction"]
    out = _words(capsys)
    assert "leaving out the 240 cells below 1,000 counts changes the sign of the score at raw depth" in out
    assert "3 the score keeps its direction at equal depth, on the cells that reach it" in out
    assert "CHANGES SIGN" not in out.split("the score -")[1].split("NOTE")[0], "the row itself is marked"


def test_a_thinned_file_is_named_only_when_it_was_written(series, tmp_path):
    thin = tmp_path / "thin.csv"
    _, r = _run(_table(series, "--write-thinned", thin, "--depth", "100000"), tmp_path)
    assert r["thinned_counts_written_to"] is None and not thin.exists()
    _, r = _run(_table(series, "--write-thinned", thin), tmp_path)
    assert r["thinned_counts_written_to"] == str(thin) and thin.is_file()


@pytest.mark.parametrize("change,code,says", [
    (lambda a: [x if x != "experimental" else "derived" for x in a], 3, "not a valid ground truth"),
    (lambda a: [x if x != "obs:potency" else "obs:embryo" for x in a], 2, "not a column of numbers"),
    (lambda a: [x if x != "obs:potency" else "obs:nothere" for x in a], 2, "no .obs column"),
    (lambda a: a[1:], 2, "counts table"),
    (lambda a: [x for x in a if x not in ("--ordinal-source", "experimental")], 2, "--ordinal-source"),
    (lambda a: [*a, "--genes-in-rows"], 2, "--genes-in-rows"),
    (lambda a: [*a, "--batch", "obs:batch"], 2, "needs --sample"),
    (lambda a: [*a, "--genes-per-set", "5000"], 2, "5000 genes cannot be drawn"),
    (lambda a: [*a, "--depth", "0"], 2, "must be positive"),
])
def test_the_guards_refuse_and_say_why(series, tmp_path, capsys, change, code, says):
    got, report = _run(change([str(x) for x in _table(series)]), tmp_path)
    assert got == code and report is None
    assert says in capsys.readouterr().err


def test_a_table_that_is_not_one_names_the_line(tmp_path, capsys):
    bad = tmp_path / "bad.csv.gz"
    with gzip.open(bad, "wt") as fh:
        fh.write("cell,a,b\nc1,1,2\nc2,1\n")
    with pytest.raises(SystemExit):
        read_counts_table(bad)
    assert "line 3" in capsys.readouterr().err


def test_verify_lists_the_hashes_of_a_requirements_receipt_and_does_not_rerun_it(series, tmp_path, capsys):
    _run(_table(series), tmp_path)
    assert main(["verify", str(tmp_path / "r.json")]) == 0
    assert "counts" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        main(["verify", str(tmp_path / "r.json"), "--rerun"])
