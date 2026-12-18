"""The fast half of reproduce.py, and what stands where the MCE port was."""
import json
import shutil
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import reproduce  # noqa: E402
import reproduce_paper as rp  # noqa: E402

RESULTS = REPO / rp.SPEC / "results"


def test_every_generated_number_comes_back_from_the_committed_results(tmp_path, capsys):
    before = {f: f.read_bytes() for f in RESULTS.iterdir() if f.is_file()}
    assert rp.paper(out=tmp_path) == 0
    macros = (tmp_path / "generated_numbers.tex").read_text().splitlines()
    assert len(macros) == len(json.loads((RESULTS / "numbers.json").read_text()))
    assert "\\scorecardtable" in (tmp_path / "generated_tables.tex").read_text()
    assert before == {f: f.read_bytes() for f in RESULTS.iterdir() if f.is_file()}, "a committed result was written"
    assert "DIFFERS" not in capsys.readouterr().out


def test_a_changed_result_file_is_caught(tmp_path, capsys):
    src = tmp_path / "src"
    for part in ("experiments", "own_baseline", "scores"):
        shutil.copytree(REPO / part, src / part, ignore=shutil.ignore_patterns("__pycache__"))
    f = src / rp.SPEC / "results" / "specificity_GSE106474.json"
    d = json.loads(f.read_text())
    d["rows"]["CytoTRACE"]["conditional_skill"] -= 0.1
    f.write_text(json.dumps(d))
    assert rp.paper(out=tmp_path / "out", source=src) == 1
    assert "DIFFERS    experiments/specificity/results/numbers.json" in capsys.readouterr().out


def test_a_file_a_generator_writes_without_being_declared_is_caught(tmp_path, capsys):
    src = tmp_path / "src"
    for part in ("experiments", "own_baseline", "scores"):
        shutil.copytree(REPO / part, src / part, ignore=shutil.ignore_patterns("__pycache__"))
    with open(src / rp.SPEC / "make_tex.py", "a") as fh:
        fh.write('\nif __name__ == "__main__":\n    (HERE / "results" / "extra.json").write_text("{}")\n')
    assert rp.paper(out=tmp_path / "out", source=src) == 1
    assert "NOT COMMITTED experiments/specificity/results/extra.json" in capsys.readouterr().out


def test_a_manuscript_is_compared_and_not_written(tmp_path):
    ms = tmp_path / "ms"
    ms.mkdir()
    (ms / "generated_numbers.tex").write_text("\\newcommand{\\x}{1}\n")
    assert rp.paper(out=tmp_path / "out", manuscript=ms) == 1
    assert [f.name for f in ms.iterdir()] == ["generated_numbers.tex"]
    assert (ms / "generated_numbers.tex").read_text() == "\\newcommand{\\x}{1}\n"


def test_every_step_names_a_script_and_a_committed_result(capsys):
    for st in rp.STEPS:
        assert (REPO / rp.SPEC / st.argv[0]).is_file()
        for g in st.series:
            assert (RESULTS / st.result.format(geo=g)).is_file()
    rp.list_steps()
    assert "logged in total" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        rp.recompute(only=["nosuchstep"])


def test_the_comparison_sees_a_value_a_verdict_and_a_missing_key():
    a = {"seconds": 3, "x": [1.0, {"y": True, "z": float("nan")}], "only": 1}
    b = {"seconds": 9, "x": [1.25, {"y": False, "z": float("nan")}]}
    n, worst, other = rp._differences(a, b)
    assert (n, worst) == (3, 0.25)
    assert len(other) == 2 and any("only" in o for o in other) and any("True" in o for o in other)
    assert rp._differences(a, a) == (4, 0.0, [])


def test_the_ledger_uses_known_statuses_and_says_mce_is_blocked():
    known = {"RUNS", "RUNS-SEPARATELY", "BLOCKED", "NOT-A-MEASUREMENT", "NOT-IN-REPOSITORY", "TYPED"}
    assert {s for _, s, _ in reproduce.LEDGER} <= known
    (mce,) = [(s, note) for name, s, note in reproduce.LEDGER if name.startswith("MCE")]
    assert mce[0] == "BLOCKED" and "no licence" in mce[1]


def test_what_imports_the_mce_port_is_told_where_the_authors_publish_it():
    sys.path.insert(0, str(REPO / "scores"))
    sys.modules.pop("mce", None)
    import mce                                             # the registered scripts still say this
    assert not (REPO / "scores" / "mce.py").exists()
    with pytest.raises(ImportError) as e:
        mce.mce
    for word in ("Shi et al. 2020", "bby093", "no licence", "MCE.m"):
        assert word in str(e.value)
    with pytest.raises(ImportError):
        from mce import with_self_loops  # noqa: F401
