"""Run locality.cpp under an inherited CPU affinity and address-space limit."""
import argparse
import os
import resource
import subprocess
import time
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("executable")
parser.add_argument("output_directory", type=Path)
parser.add_argument("--trials", type=int)
args = parser.parse_args()
if len(os.sched_getaffinity(0)) != 1 or not 0 < resource.getrlimit(resource.RLIMIT_AS)[0] <= 900_000_000:
    raise RuntimeError("run pinned to one CPU with an address-space limit of at most 900 MB")
start = time.monotonic()
args.output_directory.mkdir(parents=True, exist_ok=True)
with (args.output_directory/"measurements.tsv").open("x") as out, (args.output_directory/"runtime.tsv").open("x") as timing:
    timing.write("trial\tseed\tlayout\tcpu_seconds\twall_seconds\tmax_child_rss_KiB\n")
    completed = 0
    previous_cpu = 0
    while True:
        begin = time.monotonic()
        seed = 26023100 + completed
        layout = completed % 4
        subprocess.run([args.executable, "25", str(seed), str(layout)], stdout=out, check=True)
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = usage.ru_utime + usage.ru_stime
        timing.write(f"{completed+1}\t{seed}\t{layout}\t{cpu-previous_cpu:.3f}\t{time.monotonic()-begin:.3f}\t{usage.ru_maxrss}\n")
        timing.flush()
        out.flush()
        completed += 1
        previous_cpu = cpu
        if args.trials is not None:
            if completed >= args.trials:
                break
        elif completed >= 4 and (cpu >= 1200 or time.monotonic()-start >= 3000):
            break
