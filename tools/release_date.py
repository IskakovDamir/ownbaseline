#!/usr/bin/env python3
"""
Set the release date in the three files that carry it, on the day of the tag.

    python3 tools/release_date.py 2026-12-31     write that date
    python3 tools/release_date.py --check        exit 1 unless the three hold one date

Between releases the date reads DAY-OF-TAG in CHANGELOG.md (the newest version),
CITATION.cff and codemeta.json. release.yml runs --check before it builds, so a tag pushed
without a date publishes nothing.
"""
from __future__ import annotations

import datetime
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PLACES = {"CHANGELOG.md": r"(?m)\A([\s\S]*?^## \d+\.\d+\.\d+, )(\S+)$",
          "CITATION.cff": r'(?m)(^date-released: ")([^"]+)(?=")',
          "codemeta.json": r'("dateModified": ")([^"]+)(?=")'}


def dates(root=REPO):
    return {f: re.search(rx, (root / f).read_text()).group(2) for f, rx in PLACES.items()}


def write(day, root=REPO):
    datetime.date.fromisoformat(day)
    for f, rx in PLACES.items():
        p = root / f
        p.write_text(re.sub(rx, lambda m: m.group(1) + day, p.read_text(), count=1))


def main(argv):
    if len(argv) != 1:
        sys.exit(__doc__)
    if argv[0] != "--check":
        write(argv[0])
    found = dates()
    for f, d in found.items():
        print(f"{f:14s} {d}")
    if len(set(found.values())) != 1 or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", next(iter(found.values()))):
        sys.exit("the release date is not set, or the three files disagree; run tools/release_date.py YYYY-MM-DD")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
