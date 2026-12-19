"""The fast half of reproduce.py, the guards of the slow half, and what stands where the MCE port was."""
import json
import re
import shutil
import subprocess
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
    macros = re.findall(r"^\\newcommand\{\\(\w+)\}", (tmp_path / "generated_numbers.tex").read_text(), re.M)
    assert len(macros) == len(set(macros))
    # numbers.json holds the numbers of 22 November; a later registry adds macros of its own
    assert set(json.loads((RESULTS / "numbers.json").read_text())) <= set(macros)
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
    out = capsys.readouterr().out
    assert "DIFFERS    experiments/specificity/results/REPORT.md" in out
    # make_tex.py writes another number, or stops because the December files disagree with the changed one
    assert "DIFFERS    experiments/specificity/results/numbers.json" in out or "FAILED     experiments/specificity/make_tex.py" in out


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
    nan, inf = float("nan"), float("inf")
    for old, new in ((0.5, nan), (nan, 0.5), (0.5, inf), (inf, -inf)):      # a difference no number can express
        n, worst, other = rp._differences({"x": old, "y": 1.0}, {"x": new, "y": 1.0})
        assert (n, worst, len(other)) == (2, 0.0, 1)
    assert rp._differences([nan, inf], [nan, inf]) == (2, 0.0, [])


# --recompute on a repository of two scripts: one writes a label-blind file, the other reads it
WRITER = """import os, pathlib
p = pathlib.Path(os.environ["OWNBASELINE_SCRATCH"]) / "specificity" / "toy.npz"
with open(p, "wb") as fh:                      # as numpy.savez opens it
    fh.write(b"computed here")
pathlib.Path("experiments/specificity/results/blind.json").write_text('{"value": 0.5}')
"""
READER = """import json, os, pathlib
p = pathlib.Path(os.environ["OWNBASELINE_SCRATCH"]) / "specificity" / "toy.npz"
pathlib.Path("experiments/specificity/results/read.json").write_text(json.dumps({"value": SHIFT + 0.5, "bytes": len(p.read_bytes())}))
"""
STORED = b"stored in November"


@pytest.fixture
def toy(tmp_path, monkeypatch):
    """A git repository, a store with one label-blind file, and run(step) -> exit code, all in tmp_path."""
    repo, store, work = tmp_path / "repo", tmp_path / "store", tmp_path / "work"
    (repo / rp.SPEC / "results").mkdir(parents=True)
    (store / "specificity").mkdir(parents=True)
    (store / "specificity" / "toy.npz").write_bytes(STORED)
    (repo / rp.SPEC / "results" / "blind.json").write_text('{"value": 0.5}')
    (repo / rp.SPEC / "results" / "read.json").write_text(json.dumps({"value": 0.5, "bytes": len(STORED)}))

    def commit(shift=0.0):
        (repo / rp.SPEC / "writer.py").write_text(WRITER)
        (repo / rp.SPEC / "reader.py").write_text(READER.replace("SHIFT", repr(shift)))
        git = ["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@example.org", "-c", "commit.gpgsign=false"]
        for more in (["init", "-q"], ["add", "-A"], ["commit", "-q", "--allow-empty", "-m", "toy"]):
            subprocess.run([*git, *more], check=True)

    commit()
    monkeypatch.setattr(rp, "REPO", repo)
    monkeypatch.setattr(rp, "STEPS", [
        rp.Step("read", "reads", ["reader.py"], result="read.json", reads=["toy.npz"]),
        rp.Step("write", "writes", ["writer.py"], result="blind.json", blind=["toy.npz"])])
    monkeypatch.setattr(rp, "paper", lambda **kw: 0)
    for name, at in (("SCRATCH", store), ("DEPOSIT", tmp_path / "none"), ("DATA_ROOT", tmp_path / "none")):
        monkeypatch.setenv(f"OWNBASELINE_{name}", str(at))
    return type("Toy", (), {"stored": store / "specificity" / "toy.npz", "here": work / "scratch/specificity/toy.npz",
                            "commit": staticmethod(commit), "run": staticmethod(lambda *only: rp.recompute(only=list(only) or None, work=work))})


def test_a_step_that_writes_never_writes_through_a_link_into_the_store(toy):
    assert toy.run("read") == 0 and toy.here.is_symlink()
    assert toy.run("write") == 0                             # the next run, in the same work folder
    assert toy.stored.read_bytes() == STORED
    assert not toy.here.is_symlink() and toy.here.read_bytes() == b"computed here"


def test_nor_within_one_run(toy):
    assert toy.run() == 0                                    # reads first, then writes the same name
    assert toy.stored.read_bytes() == STORED and toy.here.read_bytes() == b"computed here"


def test_a_value_that_did_not_come_back_gives_a_non_zero_exit_code(toy, capsys):
    assert toy.run("read") == 0
    assert "every recomputed value equals the committed one" in capsys.readouterr().out
    toy.commit(shift=0.3)
    assert toy.run("read") == 1
    text = capsys.readouterr().out
    assert "largest difference 0.3" in text and "did not come back: read" in text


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
