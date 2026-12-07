"""Recompute the original-colour box slopes from the saved per-trial counts."""
import csv
import math
from pathlib import Path
import statistics

counts = {}
with (Path(__file__).resolve().parents[2] / "data/paired_frontiers.csv").open() as f:
    for row in csv.DictReader(f):
        key = tuple(int(row[k]) for k in ("sites", "trial", "boxes_per_side"))
        assert key not in counts
        counts[key] = int(row["original"])

print("sites\ttrials\tmean_slope\tstandard_error")
for n in sorted({key[0] for key in counts}):
    trials = sorted({i for size,i,_ in counts if size == n})
    slopes = [math.log(counts[n,i,64]/counts[n,i,16])/math.log(4) for i in trials]
    print(n, len(slopes), statistics.mean(slopes), statistics.stdev(slopes)/math.sqrt(len(slopes)), sep="\t")
