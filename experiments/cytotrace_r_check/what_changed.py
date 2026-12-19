#!/usr/bin/env python3
"""
Result files before and after the correction, value by value. Anything that moved outside the entries of CytoTRACE, its
signature and what is counted from them is printed, and the exit code is then 1.

  python3 what_changed.py <folder with the earlier files> <new file> ...
"""
import json
import sys
from pathlib import Path

OURS = ("cytotrace", "gcs", "gene_count_signature", "signature", "a3")
RECORD = ("seconds", "locked_at_commit", "head", "written", "seconds_this_call", "seconds_in_blocks", "procs", "code", "ratified", "blind_stage",
          "values_of_random_sets_reused", "tally", "versions", "file", "sha256", "november", "predictions", "cell_floor")


def moved(a, b, at=()):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k in RECORD:
                continue
            if k not in a or k not in b:
                yield at + (str(k),), "only before" if k in a else "only now"
            else:
                yield from moved(a[k], b[k], at + (str(k),))
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            yield from moved(x, y, at + (str(i),))
    elif a != b and not (a != a and b != b):
        yield at, f"{a} -> {b}"


def main():
    bad = 0
    for f in map(Path, sys.argv[2:]):
        a, b = json.loads((Path(sys.argv[1]) / f.name).read_text()), json.loads(f.read_text())
        d = list(moved(a, b))
        ours = [x for x in d if any(w in "/".join(x[0]).lower() for w in OURS)]
        other = [x for x in d if x not in ours]
        print(f"{f.name}: {len(ours)} values of CytoTRACE or its signature moved, {len(other)} others")
        for at, what in other[:12]:
            print("   ", "/".join(at), what[:120])
        bad += len(other)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
