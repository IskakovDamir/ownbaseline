"""The generated numbers of the paper: the November output is frozen, the registry adds to it."""
from __future__ import annotations

import hashlib
import json
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPECIFICITY = ROOT / "experiments" / "specificity"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(SPECIFICITY))
import floor_predictions  # noqa: E402
import make_tex  # noqa: E402

# sha256 of generated_numbers.tex and generated_tables.tex as shipped with the manuscript of 22 November 2026
NOVEMBER = ("da62038eb8822b6e4a65897a999339a7b36735366f5ae3f0bbe3eaddb64edaa1",
            "efcde094be3f9699d28bc896cfa404b278a8dcb5fa29cec078cbf01c75792bb5")
MACRO = re.compile(r"^\\newcommand\{\\([A-Za-z]+)\}\{", re.M)


def november():
    d, perm, batch, cal = make_tex.load()
    rows = make_tex.scorecard(d, perm, batch)
    tex, raw = make_tex.numbers(d, rows, cal)
    return tex, raw, make_tex.tables(d, rows, cal)


def with_registry(entries, into="numbers", taken=(), folder=SPECIFICITY / "results"):
    """registered() over a registry of its own, so that a test leaves the real one alone."""
    real, make_tex.REGISTRY = make_tex.REGISTRY, entries
    try:
        return make_tex.registered(into, set(taken), folder)
    finally:
        make_tex.REGISTRY = real


def raises(fn):
    try:
        fn()
    except SystemExit as e:
        return str(e)
    raise AssertionError("expected SystemExit")


def test_the_november_macros_and_tables_are_byte_identical():
    tex, _, tab = november()
    assert tuple(hashlib.sha256(t.encode()).hexdigest() for t in (tex, tab)) == NOVEMBER


def test_the_registry_reads_files_that_exist_and_collides_with_nothing():
    tex, raw, tab = november()
    more, record, missing = make_tex.registered("numbers", set(raw))
    table, _, missing_tab = make_tex.registered("tables", set(raw) | set(record) | set(MACRO.findall(tab)))
    assert missing == missing_tab == []
    names = MACRO.findall(tex + more + tab + table)
    assert len(names) == len(set(names))
    assert set(MACRO.findall(more)) == set(record)
    assert json.loads((SPECIFICITY / "results" / "numbers_registry.json").read_text()) == record


def test_the_equal_depth_table_keeps_every_row_of_november():
    tables = november()[2] + make_tex.registered("tables", set())[0]
    old, new = ([line for line in tables.split(r"\newcommand{\%s}{" % name)[1].split(r"\bottomrule")[0].splitlines() if line.startswith("GSE")]
                for name in ("depththreetable", "equaldepthtable"))
    assert (len(old), len(new)) == (8, 11) and [line for line in new if line in old] == old
    assert all((r"\dagger" in line) == (line not in old) for line in new)        # the later rows hold one number from the unregistered check


def test_numbers_of_the_unregistered_checks_keep_a_prefix_of_their_own():
    record = make_tex.registered("numbers", set())[1]
    unregistered = {make_tex.SMOOTHING, make_tex.DRAWS}
    assert all(bool(unregistered & set(r["files"])) == name.startswith("eqx") for name, r in record.items())
    assert all(json.loads((SPECIFICITY / "results" / f).read_text())["registered"] is False for f in unregistered)
    d = json.loads((SPECIFICITY / "results" / make_tex.SMOOTHING).read_text())
    # The text says "at the boundary" by hand. These are the rows it has to say it of, and what they show.
    rows = {(depth, family, k): r for depth in ("at_1000_counts", "at_raw_depth") for family in ("averaged_sets", "formula_on_sets")
            for k, r in d[depth][family].items()}
    assert {key: r["exceeds"] for key, r in rows.items() if r["label"]} == {
        ("at_1000_counts", "formula_on_sets", "three"): True, ("at_1000_counts", "formula_on_sets", "three_and_cell_cycle"): False}
    assert len(rows) == 8 and not any(r["exceeds"] for r in rows.values() if not r["label"])


def test_a_missing_file_gives_an_error_that_names_it_and_leaves_other_macros_alone():
    def entry():
        yield "newShare1", lambda d: d["no such key"]
    tex, record, missing = with_registry([(entry, ("not_there.json",), "numbers", json.loads)])
    assert missing == ["not_there.json"] and record["newShareone"]["value"] is None
    assert r"\PackageError" in tex and "results/not_there.json" in tex and "newShareone" in tex


def test_a_name_collision_stops_the_script():
    def entry():
        yield "ctlSets", lambda d: "1"
    said = raises(lambda: with_registry([(entry, ("floor_extended.json",), "numbers", json.loads)], taken={"ctlSets"}))
    assert "ctlSets" in said


def test_a_dry_run_file_stops_the_script():
    def entry():
        yield "anything", lambda d: "1"
    with tempfile.TemporaryDirectory() as folder:
        Path(folder, "dry.json").write_text('{"dry_run": true}')
        assert "dry run" in raises(lambda: with_registry([(entry, ("dry.json",), "numbers", json.loads)], folder=Path(folder)))


def test_shares_that_do_not_follow_from_their_counts_stop_the_script():
    fx = json.loads((SPECIFICITY / "results" / "floor_extended.json").read_text())
    xen = json.loads((SPECIFICITY / "results" / "specificity_GSE113074.json").read_text())
    assert len(make_tex.floor_shares(fx, xen)) == 24
    fx["GSE106474"]["shannon_entropy"]["above"] += 1
    assert "GSE106474" in raises(lambda: make_tex.floor_shares(fx, xen))


def test_the_recorded_outcomes_of_f1_and_f2_are_the_computed_ones():
    fx = json.loads((SPECIFICITY / "results" / "floor_extended.json").read_text())
    out = floor_predictions.outcomes(fx)
    assert out == json.loads((SPECIFICITY / "results" / "predictions_breadth_3.json").read_text())
    assert [r["outcome"] for r in out] == ["held", "failed"]
    fx["GSE106474"]["shannon_entropy"]["share"] = 0.5          # one half is not above one half
    assert floor_predictions.outcomes(fx)[0]["outcome"] == "failed"
    for g in ("GSE223922", "GSE223922b"):
        fx[g]["pcc_x_degree"]["wilson95"][0] = 0.49
    assert floor_predictions.outcomes(fx)[1]["outcome"] == "held"


def test_words():
    assert [make_tex.word(n) for n in (0, 11, 20, 24, 99)] == ["zero", "eleven", "twenty", "twenty-four", "ninety-nine"]
