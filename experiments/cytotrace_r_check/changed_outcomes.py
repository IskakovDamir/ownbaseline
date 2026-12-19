#!/usr/bin/env python3
"""
Registered predictions whose outcome changed when CytoTRACE was computed again, from the result files before and after.

    python3 experiments/cytotrace_r_check/changed_outcomes.py

The results before 20 December 2026 are read from git, at the last commit that holds them, so that anyone can repeat this.
Writes results/changed_outcomes.json.
"""
import json
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BEFORE = "1620ab2"
E = "experiments/"
FILES = [E + "specificity/results/" + f for f in ("predictions.json", "predictions_breadth.json", "predictions_breadth_3.json")] + [
    E + f"{p}/results/{p}.json" for p in ("unit_level_controls", "equal_depth_controls", "matched_controls", "equal_depth_scores_2", "floor_all_sets")]
OUTCOME = {"outcome", "verdict", "observed", "held", "failed", "result"}


def leaves(d, path=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaves(v, (*path, str(k)))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            name = "|".join(str(v[k]) for k in ("id", "pid", "prediction", "data_set") if k in v) if isinstance(v, dict) else ""
            yield from leaves(v, (*path, name or str(i)))
    else:
        yield "/".join(path), d


def main():
    out = {"before": BEFORE, "files": {}}
    for f in FILES:
        was = json.loads(subprocess.run(["git", "show", f"{BEFORE}:{f}"], cwd=REPO, check=True, capture_output=True, text=True).stdout)
        now = json.loads((REPO / f).read_text())
        only = lambda d: {k: v for k, v in leaves(d) if k.split("/")[-1] in OUTCOME or "verdict" in k or "predictions" in k}  # noqa: E731
        a, b = only(was), only(now)
        out["files"][f] = {k: [a.get(k), b.get(k)] for k in sorted(a.keys() | b.keys()) if a.get(k) != b.get(k)}
        print(f, len(b), "fields read,", len(out["files"][f]), "changed")
        for k, (x, y) in out["files"][f].items():
            print("   ", k, "|", str(x)[:110], "->", str(y)[:110])
    old = json.loads(subprocess.run(["git", "show", f"{BEFORE}:{E}matched_controls/results/matched_controls.json"], cwd=REPO, check=True, capture_output=True, text=True).stdout)
    out["matched_sets_at_or_above_cytotrace_before"] = {g: {c: r["at_or_above_the_score"] for c, r in x["rows"]["CytoTRACE"].items()}
                                                        for g, x in old["data_sets"].items() if x["rows"]["CytoTRACE"]}
    (HERE / "results" / "changed_outcomes.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
