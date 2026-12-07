"""Summarize completed locality trials and check recorded invariants."""
import csv
import sys
from collections import defaultdict
from pathlib import Path

directory = Path(sys.argv[1])
trials = defaultdict(list)
cuts = defaultdict(list)
with (directory / "measurements.tsv").open() as rows:
    for row in csv.reader(rows, delimiter="\t"):
        if row[0] == "trial":
            seed, layout, n, disk, core, mismatch, unsafe_time, mismatch_time, brute = map(int, row[1:])
            assert mismatch_time <= unsafe_time <= n
            assert core <= disk <= n
            trials[layout].append((seed, n, disk, core, mismatch, unsafe_time, mismatch_time, brute))
        else:
            assert row[0] == "cut"
            cuts[int(row[3])].append(float(row[4]))
with (directory / "runtime.tsv").open() as rows:
    timing = list(csv.DictReader(rows, delimiter="\t"))
all_rows = [r for group in trials.values() for r in group]
assert len({r[0] for r in all_rows}) == len(timing) == len(all_rows)
print("layout trials arrivals disk_sites core_sites all_disk_parent_differences max_unsafe_time max_mismatch_time brute_queries")
for layout, group in sorted(trials.items()):
    print(layout, len(group), *(sum(r[j] for r in group) for j in range(1, 5)),
          max(r[5] for r in group), max(r[6] for r in group), sum(r[7] for r in group))
print("totals", len(all_rows), *(sum(r[j] for r in all_rows) for j in range(1, 5)),
      max(r[5] for r in all_rows), max(r[6] for r in all_rows), sum(r[7] for r in all_rows))
print("cut trials shortest_and_longest_trial_maximum_path_length")
for t in (1024, 65536, 1048576, 16777216):
    v = cuts[t]
    if v:
        print(t, len(v), min(v), max(v))
    else:
        print(t, 0, "no disk roots by this cut")
print("CPU_s", round(sum(float(r["cpu_seconds"]) for r in timing), 3))
print("wall_s", round(sum(float(r["wall_seconds"]) for r in timing), 3))
print("peak_KiB", max(int(r["max_child_rss_KiB"]) for r in timing))
