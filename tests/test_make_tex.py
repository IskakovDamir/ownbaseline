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

# sha256 of the macros and tables of 22 November 2026, with CytoTRACE by the steps of the R function since 20 December: 158 of the 902 macros and 44 table lines moved,
# all of CytoTRACE, its signature, the sets in its pipeline and the outcomes counted from them; four macros are new (ablFCtAbove and its like)
NOVEMBER = ("0b0e6af84f1150a004f631062da635ca8c9b691d3a67fcc8cffa4b6b9e595c3e",
            "bcb437ac68a94a9129abb9a26c34eb42f3a2f81df483501d762560f438812e1f")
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
    unregistered = {"eqx": {make_tex.SMOOTHING, make_tex.DRAWS}, "eqy": {make_tex.LIBRARY_REMOVED, make_tex.MATCHED_AT_DEPTH, make_tex.LEFT_OUT}, "eqz": {make_tex.THROUGH_PIPELINE}}
    for prefix, files in unregistered.items():
        assert all(bool(files & set(r["files"])) == name.startswith(prefix) for name, r in record.items())
        assert all(json.loads((SPECIFICITY / "results" / f).read_text())["registered"] is False for f in files)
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


def plan(name):
    return json.loads((SPECIFICITY / "results" / name).read_text())


def new_tables():
    """{macro: its lines between the rules, as lists of cells} for the tables of equal_depth_controls and matched_controls."""
    text = make_tex.registered("tables", set())[0]
    out = {}
    for name in ("eqdmaintable", "eqdcellstable", "eqdsharestable", "eqdrowstable", "eqdunitstable", "mtctable"):
        body = text.split(r"\newcommand{\%s}{" % name)[1].split(r"\midrule")[1].split(r"\bottomrule")[0]
        out[name] = [line.removesuffix(r" \\").split(" & ") for line in body.strip().splitlines() if not line.startswith(r"\addlinespace")]
    return out


def test_a_prediction_with_one_failed_row_counts_as_failed():
    """The tally of a plan counts rows, one per data set. The text counts predictions."""
    record = {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items()}
    for pre, file, failed, rows in (("eqd", make_tex.CONTROLS_AT_DEPTH, {"E2", "E3", "E7", "E8"}, ("42", "34")), ("mtc", make_tex.MATCHED, {"K3"}, ("24", "7")),
                                    ("ctt", make_tex.TRAINED, set(), ("4", "4"))):
        d = plan(file)
        assert {r["id"] for r in d["predictions"] if r["verdict"] == "failed"} == failed
        every, part = {r["id"] for r in d["predictions"]}, {r["id"] for r in d["predictions"] if r["verdict"] == "void"} - failed
        assert part == ({"K1", "K2", "K4", "K5"} if pre == "mtc" else set())
        assert tuple(record[f"{pre}Pred{o}"] for o in ("Failed", "Held", "Part")) == tuple(str(len(x)) for x in (failed, every - failed - part, part))
        assert record[f"{pre}PredAllWord"] == make_tex.word(len(every))
        assert (record[f"{pre}Rows"], record[f"{pre}RowsHeld"]) == rows


def test_the_commit_printed_for_a_plan_is_older_than_its_result():
    """The reruns of 20 December for CytoTRACE wrote their own commit into the result files. The paper names the one that fixed the plan."""
    record = {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items()}
    for pre, name in (("eqd", "equal_depth_controls"), ("mtc", "matched_controls")):
        assert record[f"{pre}Commit"] == make_tex.PLAN_LOCK[pre]
        assert make_tex.PLAN_LOCK[pre] in (SPECIFICITY.parent / "PREREG_errata_2026_12.md").read_text(), name


def test_the_sentence_on_batches_covers_every_batch():
    d = plan(make_tex.R_CHECK + "inside_batches.json")["inside"]["GSE106474"]
    assert d["sets"] == 150 and len(d["groups"]) == 4 and all(g["read"] for g in d["groups"].values())


def test_a_void_row_never_turns_into_a_held_prediction():
    """The shared rules of December: one failed row fails the prediction, and without one the void rows leave it held on the others only."""
    rows = lambda *v: {"plan": "x", "predictions": [{"id": "P", "verdict": x} for x in v]}  # noqa: E731
    for verdicts, outcome in ((("held", "held"), "held"), (("held", "void"), "part"), (("void", "void"), "void"), (("failed", "void"), "failed"),
                              (("held", "failed", "void"), "failed")):
        assert make_tex.prediction_outcomes(rows(*verdicts)) == {"P": outcome}
    assert "no rule" in raises(lambda: make_tex.prediction_outcomes(rows("held", "unknown")))


def test_a_number_of_the_two_plans_sits_where_its_name_says():
    record = {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items()}
    d, m = plan(make_tex.CONTROLS_AT_DEPTH)["data_sets"], plan(make_tex.MATCHED)["data_sets"]
    ct = lambda g, a: d[g][a]["rows"]["CytoTRACE"]  # noqa: E731
    assert record["eqdSurRawCytoTRACEJointNotBelow"] == str(ct("GSE223922", "raw")["jointly"]["at_or_above_the_score"]) == "53"
    assert record["eqdSurbCytoTRACENotBelow"] == str(ct("GSE223922b", "thinned")["on_primitive"]["at_or_above_the_score"]) == "128"
    assert record["eqdMouCytoTRACESampleP"] == "below 0.0001" and ct("GSE169210", "thinned")["trend_over_units"]["p_two_sided"] < 1e-4
    assert record["eqdXLostPct"] == "29.7" and 1 - d["GSE113074"]["thinned"]["cells"] / 127607 == make_tex.lost(d["GSE113074"]["raw"]["cells_kept_per_stage"].values())
    assert record["mtcSurCtNotBelow"] == str(m["GSE223922"]["rows"]["CytoTRACE"]["gene_count"]["at_or_above_the_score"]) == "147"
    assert record["mtcSurSigJointNotBelow"] == "1,000" and record["mtcXSigJointMed"] == "0.069"
    assert (record["mtcCommonMin"], record["mtcCommonMax"]) == ("59.5", "72.0")          # GSE113074 and GSE106474, the two adequately matched


def test_a_number_of_the_checks_on_equal_depth_sits_where_its_name_says():
    record = {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items() if k.startswith("eqy")}
    library, matched, left = (plan(f)["data_sets"] for f in (make_tex.LIBRARY_REMOVED, make_tex.MATCHED_AT_DEPTH, make_tex.LEFT_OUT))
    assert len(record) == 22
    for tag, g in (("Sur", "GSE223922"), ("Surb", "GSE223922b")):
        n = library[g]["gene_count_and_library_size"]["at_or_above_the_score"]
        assert [record[f"eqyLib{tag}{end}"] for end in ("", "Lo", "Hi")] == [str(n), *(f"{100 * v:.1f}" for v in make_tex.wilson(n, 1000))]
    for g, tag in make_tex.TAGS.items():
        for end, cond in (("", "gene_count"), ("Joint", "joint")):
            assert record.get(f"eqyMatch{tag}{end}") == (None if tag == "Mou" else f"{matched[g]['rows']['CytoTRACE'][cond]['at_or_above_the_score']:,}")
    assert record["eqyMatchXSig"] == f"{matched['GSE113074']['rows']['signature']['gene_count']['at_or_above_the_score']:,}"
    assert record["eqyMatchSur"] == record["eqyMatchSurb"] == "1,000"            # the abstract says in words that every matched set reaches CytoTRACE there
    assert {g for g, x in matched.items() if not x["balance"]["adequate"]} == {"GSE169210"} and float(record["eqyMatchBalance"]) <= 10      # mouse has no macro
    out = left["GSE106474"]["without_sample"]
    assert record["eqyLooSamples"] == str(len(out)) == str(left["GSE106474"]["all_samples"]["samples"])
    assert record["eqyLooFailed"] == str(sum(t["p_two_sided"] >= 0.05 for t in out.values()))                    # no sign turns: only p decides
    assert [record["eqyLooMin"], record["eqyLooMax"]] == [f"{v:.3f}" for v in (min(t["p_two_sided"] for t in out.values()), max(t["p_two_sided"] for t in out.values()))]


def test_the_new_tables_have_every_row_and_no_ragged_line():
    tables = new_tables()
    assert {k: len(v) for k, v in tables.items()} == {"eqdmaintable": 6, "eqdcellstable": 20, "eqdsharestable": 6, "eqdrowstable": 52, "eqdunitstable": 10, "mtctable": 9}
    assert {k: {len(line) for line in v} for k, v in tables.items()} == {"eqdmaintable": {11}, "eqdcellstable": {1, 7}, "eqdsharestable": {7}, "eqdrowstable": {9},
                                                                        "eqdunitstable": {11}, "mtctable": {10}}


def test_bold_and_the_double_dagger_follow_the_counts():
    """Bold where the file says a score exceeds its sets, a double dagger where the Wilson interval of the share of sets at or above it
    contains 2.5 percent. Both are worked out here again, from the numbers that are printed."""
    tables, d = new_tables(), plan(make_tex.CONTROLS_AT_DEPTH)["data_sets"]
    scores = [(g, s, reading) for g in make_tex.ROW_ORDER for s in d[g]["thinned"]["rows"] for reading in ("on_primitive", "jointly")]
    marked = set()
    for (g, s, reading), line in zip(scores, tables["eqdrowstable"]):
        for arm, cell in zip(("november", "raw", "thinned"), line[4:7]):
            assert cell.startswith(r"\textbf") == d[g][arm]["rows"][s][reading]["exceeds"], (g, s, reading, arm)
            count = re.search(r"\(([\d,]+)\)", cell)
            assert bool(count) == (arm != "november")
            if count:
                lo, hi = make_tex.wilson(int(count[1].replace(",", "")), 1000)
                assert (r"\ddagger" in cell) == (lo <= 0.025 <= hi)
            if r"\ddagger" in cell:
                marked.add((make_tex.TAGS[g], s, reading, arm))
    assert marked == {(tag, "SR", "on_primitive", arm) for tag in "FWX" for arm in ("november", "raw")}          # none of CytoTRACE since its correction
    assert [r"\ddagger" in cell for line in tables["eqdunitstable"] for cell in line].count(True) == 1         # CCAT on the second draw, raw
    assert [line[0] for line in tables["eqdsharestable"] if r"\ddagger" in " ".join(line)] == ["GSE106474", "GSE169210"]
    assert r"\ddagger" not in str(tables["mtctable"])
    poor = {make_tex.DRAW.get(g, g) for g, x in plan(make_tex.MATCHED)["data_sets"].items() if not x["balance"]["adequate"]}
    assert all(line[1].endswith(r"$\dagger$") == (line[1].removesuffix(r"$\dagger$") in poor) for line in tables["mtctable"])      # the void rows
    ways = {line[1].removesuffix(r"$\dagger$"): line[2] for line in tables["mtctable"][6:]}                 # CytoTRACE's three rows
    assert ["against" in ways[g] for g in ("GSE106474", "GSE112294", "GSE223922")] == [False, True, False]
    # the main table is CytoTRACE's part of the long one
    for i, g in enumerate(make_tex.ROW_ORDER):
        at = scores.index((g, "CytoTRACE", "on_primitive"))
        long = [re.sub(r" \([\d,]+\)", "", cell) for line in tables["eqdrowstable"][at:at + 2] for cell in line[4:7]]
        assert tables["eqdmaintable"][i][1:7] == long


def test_the_number_of_sets_above_a_november_score_agrees_with_the_raw_arm():
    """Two series lose no cell to the cut, so their raw arm is November again on one primitive, and it does hold the number."""
    d = plan(make_tex.CONTROLS_AT_DEPTH)
    november = {g: plan(f) for g, f in zip(make_tex.ROW_ORDER, make_tex.NOVEMBER)}
    for g in ("GSE112294", "GSE169210"):
        for s, r in d["data_sets"][g]["raw"]["rows"].items():
            assert round((1 - november[g]["rows"][s]["vs_controls"]["a1_g200"]["percentile"]) * 1000) == r["on_primitive"]["at_or_above_the_score"]
            assert make_tex.november_row(d, november, g, s, "on_primitive")["label"] == r["on_primitive"]["label"]
    november["GSE112294"]["rows"]["SR"]["vs_controls"]["a1_g200"]["control_p975"] += 1e-9
    assert "different random sets" in raises(lambda: make_tex.november_row(d, november, "GSE112294", "SR", "on_primitive"))


def test_the_unit_table_may_print_one_tau_for_both_tests_of_cytotrace():
    for x in plan(make_tex.CONTROLS_AT_DEPTH)["data_sets"].values():
        for a in ("raw", "thinned"):
            if "over_units" in x[a]:
                assert x[a]["over_units"]["scores"]["CytoTRACE"]["tau"] == x[a]["rows"]["CytoTRACE"]["trend_over_units"]["tau"]


def test_words():
    assert [make_tex.word(n) for n in (0, 11, 20, 24, 99)] == ["zero", "eleven", "twenty", "twenty-four", "ninety-nine"]


def test_the_trained_score_prints_its_mouse_row_and_no_other_series_as_a_number():
    d, record = plan(make_tex.TRAINED), make_tex.registered("numbers", set())[1]
    mouse = d["data_sets"]["GSE169210"]["score"]
    assert record["cttMouJointCs"]["value"] == f"{mouse['joint']['conditional_skill']:.3f}" and record["cttMouJointNotBelow"]["value"] == "0"
    assert all(name.startswith(("cttMou", "cttPred", "cttRows", "cttCommit")) for name in record if name.startswith("ctt"))
    above, below = make_tex.trained_score_rows(d).split(r"\midrule")[1:]
    assert "GSE169210" in above and "GSE169210" not in below and below.count("GSE") == 4
    assert r"$\tau$ ($p$)" in make_tex.trained_score_rows(d) and r"\\tau" not in make_tex.trained_score_rows(d)
    assert r"\textbf" in above and r"\textbf" not in below                                                 # no prediction, so no mark of success


def test_cytotrace_is_not_the_only_score_above_the_random_sets_once_gene_count_is_removed():
    """Section 6 says that on its own primitive no other score exceeds them on all three zebrafish series, and that with gene count removed
    CCAT does at both depths and MCE at raw depth."""
    d, units = plan(make_tex.CONTROLS_AT_DEPTH)["data_sets"], plan(make_tex.UNIT_LEVEL)["data_sets"]
    zebrafish = ("GSE106474", "GSE112294", "GSE223922", "GSE223922b")
    rows = {s: [d[g][a]["rows"][s] for g in zebrafish for a in ("raw", "thinned")] for s in ("SR", "CCAT")}
    assert all(r["on_the_other_primitives"]["detected_genes"]["exceeds"] for r in rows["CCAT"])
    assert not any(r["on_primitive"]["exceeds"] for r in rows["CCAT"]) and not all(r["on_primitive"]["exceeds"] for r in rows["SR"])
    for g in zebrafish:
        november = plan(dict(zip(make_tex.ROW_ORDER, make_tex.NOVEMBER))[g])["controls"]["a1_g200"]["detected_genes"]["conditional_skill"]
        assert units[g]["by_primitive"]["detected_genes"]["scores"]["MCE"]["conditional_skill"] > november["quantiles"]["0.975"], g


def test_the_december_plans_are_counted_and_their_predictions_are_not_added_up():
    record = {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items()}
    failed = [int(v) for k, v in record.items() if re.fullmatch(r"(unit|eqs|eqd|mtc|ctt|flr)PredFailed", k)]
    assert record["decPlanAllWord"] == make_tex.word(len(failed)) and record["decPlanFailedWord"] == make_tex.word(sum(f > 0 for f in failed))
    assert not [k for k in record if k.startswith("decPred")]


def test_the_shares_on_all_sets_follow_from_their_counts():
    d, record = plan(make_tex.FLOOR_ALL), {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items()}
    readings = []
    for g, tag in make_tex.TAGS.items():
        for q, c in make_tex.COVARIATES.items():
            every, new = (d["data_sets"][g]["by_primitive"][q][part] for part in ("all", "new"))
            lo, hi = make_tex.wilson(every["above"], every["sets"])
            assert [record[f"flr{tag}{c}{end}"] for end in ("Count", "Pct", "Lo", "Hi")] == [
                str(every["above"]), f"{100 * every['above'] / every['sets']:.1f}", f"{100 * lo:.1f}", f"{100 * hi:.1f}"], (g, q)
            assert every["above"] >= new["above"] and every["sets"] - new["sets"] == (20 if g == "GSE113074" else 200)
            readings.append((g, "Above" if lo > 0.5 else "Below" if hi < 0.5 else "Undecided"))
    once = [r[1] for r in readings if r[0] not in ("GSE169210", "GSE223922b")]
    assert [record["flrOneDrawCells"], record["flrOneDrawAbove"]] == [str(len(once)), str(once.count("Above"))] and record["flrSets"] == "1,000"
    for tag, cells in (("", readings), ("NoMouse", [r for r in readings if r[0] != "GSE169210"])):
        assert record[f"flr{tag}Cells"] == str(len(cells))
        assert [record[f"flr{tag}{k}"] for k in ("Above", "Undecided", "Below")] == [str([r[1] for r in cells].count(k)) for k in ("Above", "Undecided", "Below")]
    rows = make_tex.floor_on_all_sets_rows(d)
    assert rows.count("GSE") == 5 and rows.count("second draw") == 1
    marks = [x[part]["reading"] for v in d["data_sets"].values() for x in v["by_primitive"].values() for part in ("all", "new")]
    assert rows.count(r"$^\dagger$") >= marks.count("below one half") and rows.count(r"$^\ddagger$") >= marks.count("undecided")
    assert [rows.count(f"& {k} &") for k in ("November", "new", "all")] == [6, 6, 6]


def test_the_floor_over_cells_is_crossed_with_the_test_over_units():
    units, crossed, floors = plan(make_tex.UNIT_LEVEL), plan(make_tex.CELL_FLOOR), plan(make_tex.FLOOR_ALL)
    assert crossed["sha256"]["experiments/floor_all_sets/results/floor_all_sets.json"] == hashlib.sha256(
        (make_tex.HERE / "results" / make_tex.FLOOR_ALL).read_bytes()).hexdigest()
    rows = make_tex.cells_against_units_rows(units, crossed)
    for key, x in crossed["by_data_set_and_primitive"].items():
        g, q = key.split("|")
        assert x["above_the_floor_on_all_sets"] == floors["data_sets"][g]["by_primitive"][q]["all"]
        both, passing = x["above_the_floor_and_pass"] + x["pass_only"], units["data_sets"][g]["by_primitive"][q]["sets"]["pass_over_units"]["count"]
        assert both <= passing <= both + 150 and f"& {passing:,} & 850 &" in rows, key


def test_the_longest_runs_are_read_from_their_own_records():
    record = {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items()}
    seconds = {k: int(record[k].replace(",", "")) for k in record if k.startswith("seconds")}
    assert (record["secondsMceMou"], record["procsMceMouWord"]) == ("7,692", "four") and (record["secondsMceSurb"], record["procsMceSurbWord"]) == ("6,194", "five")
    for log, g in zip(make_tex.MCE_LOGS, ("GSE169210", "GSE223922b")):                # the log prints another series' name, so the cells decide
        cells = re.search(r"^MCE \S+ (\d+) cells in", (make_tex.HERE / "results" / log).read_text(), flags=re.M)[1]
        assert int(cells) == plan(f"breadth_{g}.json")["n"]
    november = ("secondsMceMou", "secondsMceSurb")          # the other November times are those of the reruns of 20 December, and the text does not quote them
    assert [seconds[k] for k in november] == sorted((seconds[k] for k in november), reverse=True)              # the order in which the text names them
    assert seconds["secondsFloorAll"] == max(seconds.values())


def test_the_smoothed_sets_at_equal_depth_are_the_first_of_the_plan():
    d, record = plan(make_tex.THROUGH_PIPELINE), {k: r["value"] for k, r in make_tex.registered("numbers", set())[1].items() if k.startswith("eqz")}
    registered = plan(make_tex.CONTROLS_AT_DEPTH)["data_sets"]
    assert d["registered"] is False and list(d["data_sets"]) and set(d["data_sets"]) == set(make_tex.ROW_ORDER)
    for g, tag in make_tex.TAGS.items():
        x, row = d["data_sets"][g], registered[g]["thinned"]["rows"]["CytoTRACE"]
        for end, cond, reading in (("", "gene_count", "on_primitive"), ("Joint", "joint", "jointly")):
            smoothed, drawn = x["in_its_pipeline"][cond], x["same_sets_unsmoothed"][cond]
            assert smoothed["controls"] == drawn["controls"] == d["sets"]
            assert smoothed["conditional_skill"] == drawn["conditional_skill"] and abs(smoothed["conditional_skill"] - row[reading]["conditional_skill"]) < 1e-9
            assert drawn["at_or_above_the_score"] <= row[reading]["at_or_above_the_score"]                 # the first of the plan's sets
            assert [record[f"eqz{tag}{end}"], record[f"eqz{tag}{end}Raw"]] == [str(r["at_or_above_the_score"]) for r in (smoothed, drawn)]
