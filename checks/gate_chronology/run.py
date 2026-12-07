"""Run independent spatial histories for the stress interval; retain each completed row."""
import argparse
import os
import resource
import subprocess
import sys
import time

parser = argparse.ArgumentParser()
parser.add_argument("--runs", type=int, help="replay an exact number of histories")
parser.add_argument("--sites", type=int, default=25_165_824)
args = parser.parse_args()
if len(os.sched_getaffinity(0)) != 1:
    sys.exit("set affinity to one CPU before starting")
cap = 900_000*1024
resource.setrlimit(resource.RLIMIT_AS, (cap,cap))
start = time.monotonic()
print("seed\tlayout\train\tcut\tcore\tunsafe\tmismatch\tguarded_mismatch\tlength_ge_quarter\tmax_length_in_radii", flush=True)
trial = 0
while True:
    subprocess.run(["./localize", str(args.sites), str(290000+trial), str(trial%2)], check=True)
    trial += 1
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = usage.ru_utime+usage.ru_stime
    elapsed = time.monotonic()-start
    print(f"trials={trial} cpu_s={cpu:.2f} wall_s={elapsed:.2f} maxrss_KiB={usage.ru_maxrss}", file=sys.stderr, flush=True)
    if args.runs is not None:
        if trial >= args.runs:
            break
    elif (cpu >= 1200 or elapsed >= 3600) and trial >= 2:
        break
