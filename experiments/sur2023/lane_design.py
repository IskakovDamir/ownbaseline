#!/usr/bin/env python3
"""
lane_design.py: how many collection times the lanes of GSE223922 hold and how many hours they span.

    python3 experiments/sur2023/lane_design.py

Reads the lane and the collection time of every drawn cell, both draws, and no expression value or score.
Writes experiments/specificity/results/lane_design_GSE223922.json, which make_tex.py reads.
"""
import csv
import json
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
out = {}
for draw in ("GSE223922", "GSE223922b"):
    lanes = defaultdict(set)
    with open(REPO / "data" / "runs" / "breadth" / draw / "labels" / "labels.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lanes[r["batch"]].add(float(r["ordinal"]))
    spans = [max(t) - min(t) for t in lanes.values() if len(t) > 1]
    times = set().union(*lanes.values())
    out[draw] = {"lanes": len(lanes), "lanes_with_several_times": len(spans), "shortest_span_hours": min(spans), "longest_span_hours": max(spans),
                 "first_time": min(times), "last_time": max(times)}
path = REPO / "experiments" / "specificity" / "results" / "lane_design_GSE223922.json"
path.write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out))
