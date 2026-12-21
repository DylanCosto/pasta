#!/usr/bin/env python3
"""Summarize completed run.py and write.py suites as one CSV on stdout."""

import argparse
import csv
import math
import sys
from pathlib import Path
from statistics import median

from measure import mad, regression

COLUMNS = [
    "suite", "case", "method", "rounds", "median_wall_s", "mad_wall_s",
    "median_cpu_s", "rss_bytes", "first_output_s", "input_bytes", "output_bytes",
    "output_sha256", "speedup_vs_before", "regression",
]


def elapsed(row):
    value = float(row["wall_s"])
    if not math.isfinite(value) or value <= 0:
        raise ValueError("expected a positive wall time")
    return value


def summarize(rows, name):
    cases = {}
    for row in rows:
        case = row["case"] if "case" in row else f"write-{row['level']}"
        if "case" not in row and row.get("workers", "0") != "0":
            case += f"-{row['workers']}"
        method = row["method"]
        samples = cases.setdefault(case, {}).setdefault(method, {})
        i = int(row["round"])
        if i in samples:
            raise ValueError(f"{name} {case} {method} has two results for round {i}")
        samples[i] = row
    if not cases:
        raise ValueError(f"{name} is empty")

    for case, methods in cases.items():
        n = len(next(iter(methods.values())))
        if any(set(samples) != set(range(n)) for samples in methods.values()):
            raise ValueError(f"{name} {case} has incomplete or unpaired rounds")
        hashes = {samples[0].get("sha256") for samples in methods.values()}
        if len(hashes) != 1 or "" in hashes:
            raise ValueError(f"{name} {case} has missing or inconsistent output hashes")
        times = {m: [elapsed(samples[i]) for i in range(1, n)]
                 for m, samples in methods.items()}
        for method, samples in methods.items():
            first = samples[0]
            wall = times[method]
            before = times.get("before")
            cpu = [float(samples[i]["cpu_s"]) for i in range(1, n) if "cpu_s" in first]
            yield {
                "suite": name, "case": case, "method": method, "rounds": n - 1,
                "median_wall_s": median(wall) if wall else None,
                "mad_wall_s": mad(wall) if wall else None,
                "median_cpu_s": median(cpu) if cpu else None,
                "rss_bytes": first.get("rss_bytes"),
                "first_output_s": first.get("first_output_s"),
                "input_bytes": first.get("input_bytes"),
                "output_bytes": first["output_bytes"],
                "output_sha256": first.get("sha256"),
                "speedup_vs_before": median(before) / median(wall) if before else None,
                "regression": regression(before, wall)
                if before and len(wall) >= 7 and method == "pasta" else None,
            }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    args = parser.parse_args()
    writer = csv.DictWriter(sys.stdout, fieldnames=COLUMNS)
    writer.writeheader()
    for path in args.files:
        with path.open(newline="") as source:
            writer.writerows(summarize(csv.DictReader(source), str(path)))
