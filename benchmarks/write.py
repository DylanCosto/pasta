#!/usr/bin/env python3
"""Compare BGZF compression time and output size on the same uncompressed prefix."""

import argparse
import csv
import random
import subprocess
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent


def measure(a):
    rng = random.Random(20261219)
    binaries = {"pasta": a.bench, "noodles": a.bench}
    if a.before:
        binaries["before"] = a.before
    jobs = [(name, level) for name in binaries for level in a.levels]
    times = {job: [] for job in jobs}
    sizes = {}
    length = None
    a.csv.parent.mkdir(parents=True, exist_ok=True)
    with a.csv.open("x", newline="") as dest:
        writer = csv.writer(dest)
        writer.writerow(["file", "method", "level", "round", "wall_s", "input_bytes", "output_bytes", "workers"])
        for i in range(a.rounds + 1):
            rng.shuffle(jobs)
            for method, level in jobs:
                backend = "noodles" if method == "noodles" else "pasta"
                cmd = [binaries[method] / "write_check", a.input, str(level), backend, str(a.workers)]
                s, n, m = subprocess.check_output(cmd, text=True).split()
                writer.writerow([a.input, method, level, i, s, n, m, a.workers])
                dest.flush()
                if length is None:
                    length = int(n)
                if length != int(n) or not length:
                    raise ValueError("empty or inconsistent input")
                key = method, level
                if sizes.setdefault(key, int(m)) != int(m):
                    raise ValueError(f"output size changed for {key}")
                if i:
                    times[key].append(float(s))
    for key, values in times.items():
        elapsed = f"{median(values):.5f}s" if values else "verified"
        print(*key, elapsed, f"{sizes[key]:,} bytes", f"{sizes[key]/length:.2%} of input")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--bench", type=Path, default=HERE / "target/release")
    parser.add_argument("--before", type=Path)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--levels", type=int, nargs="+", default=[1, 5, 6])
    parser.add_argument("--workers", type=int, default=0, help="compression workers (0 for serial)")
    args = parser.parse_args()
    if not 0 <= args.workers <= 256:
        parser.error("choose a worker count from 0 to 256")
    if args.rounds < 0 or not all(0 <= n <= 12 for n in args.levels):
        parser.error("use a nonnegative round count and levels from 0 to 12 supported by both writers")
    if len(args.levels) != len(set(args.levels)):
        parser.error("levels must be distinct")
    measure(args)
