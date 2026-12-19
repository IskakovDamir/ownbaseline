"""
reproduce_paper.py: the generated numbers of the paper, from the committed results or from the data.

    python3 reproduce.py --paper                       every generated table and macro, about 2 s
    python3 reproduce.py --paper --manuscript DIR      and compare with the two files DIR holds
    python3 reproduce.py --recompute --list            the steps behind those results, their inputs and times
    python3 reproduce.py --recompute                   run them all
    python3 reproduce.py --recompute --only analyse --series GSE106474

--paper copies the committed results and their generators into a temporary folder, deletes the
generated files there, runs the generators, and compares what they write with what is
committed. It writes generated_numbers.tex and generated_tables.tex, the two files the
manuscript inputs, into reproduction/paper. It needs numpy, scipy and scikit-learn and no
data. CI runs it.

--recompute runs the registered scripts of experiments/specificity, unchanged, in a clone of
this repository under reproduction/recompute, so the committed results of 22 November 2026 are
read and never written. The scripts check their own lock there: the plan is committed, and
every label-blind file has the hash that was recorded before a stage was read. Each result is
then compared value by value with the committed one. The data come from three places, each
named by a variable of own_baseline/paths.py:

    OWNBASELINE_DEPOSIT      counts, cell tables and scores of GSE106474, GSE112294, GSE113074
                             and of the two sorted atlases
    OWNBASELINE_DATA_ROOT    breadth/<series>: the prepared files of GSE169210 and GSE223922
    OWNBASELINE_SCRATCH      specificity/: the label-blind files, where they are to be reused

A step reads the label-blind files computed in the same work folder. Where there are none it
links the stored ones and says so. The links are removed when a run starts, and before a step
writes a file of that name, so a stored file is read and never written. A step whose input is
missing is reported as not run. The exit code is 0 only when every chosen step ran and every
value equals the committed one.
"""
from __future__ import annotations

import gzip
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent
SPEC = "experiments/specificity"
NULL = "experiments/null_calibration"
EARLY, ATLASES = ("GSE106474", "GSE112294", "GSE113074"), ("GSE117498h", "GSE125970")
LATER = ("GSE169210", "GSE223922", "GSE223922b")
TEX = ("generated_numbers.tex", "generated_tables.tex")


def say(msg=""):
    print(msg, flush=True)


# --------------------------------------------------------------------------------------
# --paper
# --------------------------------------------------------------------------------------
# the command, and the committed files it has to write again
GENERATORS = [
    (f"{NULL}/consolidate.py", [], ["own_baseline/data/null_floors.csv.gz"]),
    (f"{SPEC}/report.py", [], [f"{SPEC}/results/REPORT.md", f"{SPEC}/results/predictions.json"]),
    (f"{SPEC}/breadth_analyse.py", ["report"], [f"{SPEC}/results/REPORT_breadth.md", f"{SPEC}/results/predictions_breadth.json"]),
    (f"{SPEC}/floor_predictions.py", [], [f"{SPEC}/results/predictions_breadth_3.json"]),
    (f"{SPEC}/make_tex.py", ["--out", "tex"], [f"{SPEC}/results/numbers.json", f"{SPEC}/results/SCORECARD.md"]),
]


def _content(path, rerun=False):
    if path.suffix == ".gz":
        return gzip.decompress(path.read_bytes())
    if rerun and path.suffix == ".md":        # a report prints the commit its run was locked at, another one in a rerun
        return re.sub(rb"([Ll]ocked at commit) `[0-9a-f]+`", rb"\1 `...`", path.read_bytes())
    return json.dumps(json.loads(path.read_text()), sort_keys=True).encode() if path.suffix == ".json" else path.read_bytes()


def _first_difference(a, b):
    old, new = a.decode(errors="replace").splitlines(), b.decode(errors="replace").splitlines()
    for i, (x, y) in enumerate(zip(old, new), 1):
        if x != y:
            at = next((k for k, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
            lo = max(0, at - 30)
            return f"line {i}: committed ...{x[lo:at + 40]!r}, regenerated ...{y[lo:at + 40]!r}"
    return f"{len(old)} lines committed, {len(new)} regenerated"


def paper(out=None, manuscript=None, source=REPO):
    """Regenerate and compare. Returns 0 when every committed file came back."""
    out = Path(out) if out else REPO / "reproduction" / "paper"
    out.mkdir(parents=True, exist_ok=True)
    bad = 0
    with tempfile.TemporaryDirectory() as tmp:
        tree = Path(tmp) / "repo"
        for part in ("experiments", "own_baseline", "scores"):
            shutil.copytree(Path(source) / part, tree / part, ignore=shutil.ignore_patterns("__pycache__", "*.log", "dryrun", "._*"))
        (tree / "tex").mkdir()
        before = {f.relative_to(tree): f.read_bytes() for f in (tree / "experiments").rglob("*") if f.is_file()}
        for script, args, written in GENERATORS:
            if script != f"{NULL}/consolidate.py":           # the later generators import the package, which reads the table
                for rel in written:
                    (tree / rel).unlink()
            r = subprocess.run([sys.executable, script, *args], cwd=tree, capture_output=True, text=True,
                               env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
            if r.returncode != 0:
                say(f"  FAILED     {script}\n{r.stderr.strip()[-1500:]}")
                bad += 1
                continue
            for rel in written:
                if not (tree / rel).is_file():
                    say(f"  NOT WRITTEN {rel} by {script}")
                    bad += 1
                    continue
                old, new = (_content(root / rel, rerun=Path(source) != REPO) for root in (REPO, tree))
                say(f"  {'identical ' if old == new else 'DIFFERS   '} {rel}")
                if old != new:
                    bad += 1
                    say(f"             {_first_difference(old, new)}")
        declared = {Path(rel) for _, _, written in GENERATORS for rel in written}
        for f in sorted((tree / "experiments").rglob("*")):           # a file a generator wrote and the table above does not name
            rel = f.relative_to(tree)
            if f.is_file() and "__pycache__" not in rel.parts and rel not in declared and f.read_bytes() != before.get(rel):
                say(f"  {'DIFFERS   ' if rel in before else 'NOT COMMITTED'} {rel}")
                bad += 1
        for name in TEX:
            if not (tree / "tex" / name).is_file():
                bad += 1
                continue
            shutil.copyfile(tree / "tex" / name, out / name)
            kind = ("macros", "\\newcommand") if "numbers" in name else ("tables", "\\begin{tabular}")
            say(f"  wrote      {out / name}, {(out / name).read_text().count(kind[1])} {kind[0]}")
            if manuscript:
                theirs = Path(manuscript) / name
                same = theirs.is_file() and theirs.read_bytes() == (out / name).read_bytes()
                bad += not same
                say(f"  {'identical ' if same else 'DIFFERS   '} {theirs}" + (
                    "" if same else f"\n             {_first_difference(theirs.read_bytes(), (out / name).read_bytes())}"
                    if theirs.is_file() else " is absent"))
    say("every committed report, table source and macro came back from the result files" if not bad else f"{bad} problem(s)")
    return 1 if bad else 0


# --------------------------------------------------------------------------------------
# --recompute
# --------------------------------------------------------------------------------------
def _logged(name, geo=None):
    """Seconds as the run itself logged them on 22 November 2026, read from the committed result file."""
    d = json.loads((REPO / SPEC / "results" / name).read_text())
    return (d if geo is None else d[geo])["seconds"]


class Step:
    """One registered command. `blind` names the label-blind files it writes, `reads` the ones it opens."""
    def __init__(self, name, what, argv, series=(None,), result=None, blind=(), reads=(), needs=(), logged=None, note=None):
        self.name, self.what, self.argv, self.series, self.result = name, what, argv, series, result
        self.blind, self.reads, self.needs, self.logged, self.note = blind, reads, needs, logged, note


STEPS = [
    Step("controls", "1,000 random gene sets and 1,000 degree permutations, scored without a label",
         ["controls.py", "signatures", "--series", "{geo}"], EARLY, "blind_signatures.json", blind=["{geo}_signatures.npz"],
         needs=["deposit"], logged=lambda g: _logged("blind_signatures.json", g)),
    Step("cytotrace", "CytoTRACE with 100 random gene sets in place of its own",
         ["controls.py", "cytotrace", "--series", "{geo}", "--procs", "{procs}"], EARLY[:2], "blind_cytotrace.json",
         blind=["{geo}_cytotrace_controls.npz"], needs=["deposit"], logged=lambda g: _logged("blind_cytotrace.json", g)),
    Step("thin", "every cell drawn down to 1,000, 500 and 2,000 counts, CytoTRACE again",
         ["controls.py", "thin", "--series", "{geo}", "--procs", "{procs}"], EARLY, "blind_thin.json",
         blind=["{geo}_thinned.npz"], needs=["deposit"], logged=lambda g: _logged("blind_thin.json", g)),
    Step("window", "the hours the two zebrafish series share", ["window.py", "--procs", "{procs}"], (None,), "blind_window.json",
         blind=[f"{g}_window.npz" for g in EARLY[:2]], needs=["deposit"],
         logged=lambda g: sum(_logged("blind_window.json", s) for s in EARLY[:2])),
    Step("analyse", "stages read: controls, rows against controls, the sample test, depth",
         ["analyse.py", "--series", "{geo}", "--procs", "{procs}"], EARLY, "specificity_{geo}.json",
         reads=["{geo}_signatures.npz", "{geo}_cytotrace_controls.npz", "{geo}_thinned.npz", "{geo}_window.npz"],
         needs=["deposit"], logged=lambda g: _logged(f"specificity_{g}.json")),
    Step("sorted-depth", "the two sorted atlases at equal depth", ["sorted_depth.py", "analyse"], (None,), "depth_2.json",
         reads=[f"{g}_depth2.npz" for g in ATLASES] + [f"{g}_pcc_depth2.npz" for g in EARLY], needs=["deposit"],
         note="reads the stored label-blind files; `sorted_depth.py blind` writes them"),
    Step("equal-depth", "SR, CCAT and MCE at 1,000 counts", ["equal_depth_scores.py", "analyse"], (None,), "depth_3.json",
         reads=[f"{g}_scores_depth3.npz" for g in EARLY] + [f"{g}_pcc_depth2.npz" for g in EARLY], needs=["deposit"],
         note="reads the stored scores; computing them again needs the authors' MCE.m, see scores/mce/README.md"),
    Step("breadth", "the same analysis on the mouse series and on two draws of the later zebrafish series",
         ["breadth_analyse.py", "{geo}", "--procs", "{procs}"], LATER, "breadth_{geo}.json", needs=["breadth/{geo}"],
         logged=lambda g: _logged(f"breadth_{g}.json"), note="from the prepared and label-blind files; those start from GEO downloads"),
    Step("floors", "the permutation floor of 200 random gene sets on five data sets", ["floor_extend.py", "--procs", "{procs}"],
         (None,), "floor_extended.json", needs=["deposit", "breadth/GSE169210"], logged=lambda g: 6140,
         note="reads the control values that analyse and breadth write"),
    Step("calibrate", "the simulations of the sample test and of the stratified concordance", ["calibrate.py", "{geo}", "--procs", "{procs}"],
         ("cluster", "concordance"), "calibration_{geo}.json", note="synthetic, needs no data; its time was not logged"),
]
IGNORED = {"seconds", "locked_at_commit", "file"}


def _clock(s):
    return "not logged" if s is None else f"{s:,.0f} s" if s < 600 else f"{s / 60:,.0f} min"


def list_steps():
    say("The steps behind the generated numbers of 22 November 2026, in order. Times are those the runs logged on an\n"
        "Apple M4 with 10 cores and 16 GB, some of them beside other work; `floors` is read from its start and end\n"
        "markers.\n")
    total = 0
    for st in STEPS:
        say(f"  {st.name:13s} {st.what}")
        for g in st.series:
            s = st.logged(g) if st.logged else None
            total += s or 0
            say(f"  {'':13s}   {g or 'all':12s} {_clock(s):>11s}   -> {st.result.format(geo=g)}")
        if st.note:
            say(f"  {'':13s}   {st.note}")
    say(f"\n  logged in total: {total / 3600:.1f} h. The last thing a run does is --paper on what it computed.")


def _differences(a, b, at=""):
    """(values compared, largest absolute difference, list of entries that differ in kind)."""
    if isinstance(a, dict) and isinstance(b, dict):
        n, worst, other = 0, 0.0, [f"{at}/{k} only in one of the two" for k in sorted(set(a) ^ set(b) - IGNORED) if k not in IGNORED]
        for k in a.keys() & b.keys() - IGNORED:
            m, w, o = _differences(a[k], b[k], f"{at}/{k}")
            n, worst, other = n + m, max(worst, w), other + o
        return n, worst, other
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        parts = [_differences(x, y, f"{at}[{i}]") for i, (x, y) in enumerate(zip(a, b))]
        return sum(p[0] for p in parts), max((p[1] for p in parts), default=0.0), [o for p in parts for o in p[2]]
    if all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in (a, b)):
        if a == b or (math.isnan(a) and math.isnan(b)):
            return 1, 0.0, []
        if math.isfinite(a) and math.isfinite(b):
            return 1, abs(a - b), []
    return 1, 0.0, [] if a == b else [f"{at}: committed {a!r}, recomputed {b!r}"]


def _prepare(work):
    """A clone at HEAD with the data linked in where the registered scripts look for them."""
    from own_baseline.paths import data_root, deposit_root
    clone, scratch = work / "repo", work / "scratch"
    if clone.exists():
        shutil.rmtree(clone)
    (scratch / "specificity").mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "clone", "--quiet", "--no-tags", str(REPO), str(clone)], check=True)
    for target, link in ((deposit_root(), clone / "data/deposit/ownbaseline-data-v1"), (data_root() / "breadth", clone / "data/runs/breadth")):
        if target.is_dir():
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to(target, target_is_directory=True)
    return clone, scratch


def _missing(step, geo, clone):
    places = {"deposit": "data/deposit/ownbaseline-data-v1"}
    out = []
    for need in step.needs:
        need = need.format(geo=geo)
        path = clone / places.get(need, f"data/runs/{need}")
        if not path.is_dir():
            out.append("the data deposit (OWNBASELINE_DEPOSIT)" if need == "deposit" else f"{need} under OWNBASELINE_DATA_ROOT")
    return out


def _drop_links(scratch, names=None):
    """Remove links to stored files, all or the named ones: a script that saves to such a name would write into the store."""
    folder = scratch / "specificity"
    for f in list(folder.iterdir()) if names is None else [folder / name for name in names]:
        if f.is_symlink():
            f.unlink()


def _link_stored(names, scratch):
    """Stored label-blind files for the ones this run did not compute. Returns (linked, absent)."""
    from own_baseline.paths import scratch_root
    linked, absent = [], []
    for name in names:
        here, stored = scratch / "specificity" / name, scratch_root() / "specificity" / name
        if here.exists():
            continue
        if stored.is_file():
            here.unlink(missing_ok=True)
            here.symlink_to(stored)
            linked.append(name)
        else:
            absent.append(name)
    return linked, absent


def recompute(only=None, series=None, procs=6, work=None):
    """Run the registered steps in a clone and compare each result with the committed one."""
    unknown = sorted(set(only or ()) - {s.name for s in STEPS})
    if unknown:
        raise SystemExit(f"unknown step {', '.join(unknown)}; see --recompute --list")
    work = Path(work) if work else REPO / "reproduction" / "recompute"
    clone, scratch = _prepare(work)
    _drop_links(scratch)                                     # those of an earlier run in this folder
    results = clone / SPEC / "results"
    env = {**os.environ, "OWNBASELINE_SCRATCH": str(scratch), "PYTHONDONTWRITEBYTECODE": "1"}
    say(f"clone at {clone}, its own scratch at {scratch}")
    summary = []
    for st in STEPS:
        if only and st.name not in only:
            continue
        for geo in st.series:
            if series and geo is not None and geo not in series:
                continue
            label = f"{st.name} {geo}" if geo else st.name
            gone = _missing(st, geo, clone)
            _drop_links(scratch, [b.format(geo=geo) for b in st.blind])
            caches = [f"{g}_counts_csr.npz" for g in ((geo,) if geo in EARLY else EARLY)] if st.blind else []
            _link_stored(caches, scratch)                    # a faster copy of the deposit's matrix, rebuilt when absent
            reads = [r.format(geo=geo) for r in st.reads if not (geo == "GSE113074" and ("cytotrace" in r or "window" in r))]
            linked, absent = _link_stored(reads, scratch)
            gone += [f"{a}, label-blind" for a in absent]
            if st.name == "floors":
                (results / "floor_extended.json").unlink()   # the script skips a series it finds there
                for g, kind in [(g, "breadth") for g in LATER] + [(g, "specificity") for g in EARLY[:2]]:
                    name = f"{kind}_{g}_control_values.npz"
                    if not (results / name).exists() and (REPO / SPEC / "results" / name).is_file():
                        (results / name).symlink_to(REPO / SPEC / "results" / name)
                    if not (results / name).exists():
                        gone.append(f"{name}, written by {'breadth' if kind == 'breadth' else 'analyse'}")
            if gone:
                say(f"\n===== {label}: NOT RUN, missing {'; '.join(gone)}")
                summary.append((label, "not run", False))
                continue
            argv = [sys.executable, f"{SPEC}/{st.argv[0]}", *(a.format(geo=geo, procs=procs) for a in st.argv[1:])]
            say(f"\n===== {label}: {' '.join(argv[1:])}" + (f"\n      stored label-blind files: {', '.join(linked)}" if linked else ""))
            t0 = time.time()
            r = subprocess.run(argv, cwd=clone, env=env, stdout=subprocess.DEVNULL)
            if r.returncode != 0:
                summary.append((label, f"FAILED with exit code {r.returncode}", False))
                continue
            took = time.time() - t0
            name = st.result.format(geo=geo)
            old, new = json.loads((REPO / SPEC / "results" / name).read_text()), json.loads((results / name).read_text())
            if st.blind and geo:
                old, new = old[geo], new[geo]
            n, worst, other = _differences(old, new)
            verdict = f"{n:,} values, largest difference {worst:.3g}" + (f", {len(other)} differ in kind" if other else "")
            say(f"      {took:,.0f} s, {name}: {verdict}")
            for o in other[:5]:
                say(f"      {o}")
            summary.append((label, verdict, n > 0 and worst == 0 and not other))
    say("\n===== the generated files from what was computed here")
    same = paper(out=work / "paper", source=clone) == 0
    say("\n===== summary")
    for label, verdict, _ in summary:
        say(f"  {label:26s} {verdict}")
    bad = [label for label, _, back in summary if not back] + ([] if same else ["the generated files"])
    if not summary:
        say("  no step was chosen")
    else:
        say(f"did not come back: {', '.join(bad)}" if bad else "every recomputed value equals the committed one")
    return 0 if summary and not bad else 1
