"""Measure how a local SAM, BAM or CRAM scan scales with the worker count.

Build the release example once. Time separate processes with the
same output reduction and interleave configurations in reproducible order.
"""

import argparse
import csv
import json
import os
import random
import re
import subprocess
import sys
import time
from pathlib import Path
from statistics import median


def build(kit):
    kit = kit.resolve(strict=True)
    if (kit / "cargo-paired").is_file():
        cargo = kit / "cargo-paired"
    elif (kit / "pasta/examples/scan.rs").is_file():
        cargo = "cargo"
    else:
        raise ValueError(
            "pass --root with the workspace directory or --scan with the scan executable"
        )
    result = subprocess.run(
        [
            cargo,
            "build",
            "--release",
            "--locked",
            "-p",
            "pasta-hts",
            "--example",
            "scan",
            "--message-format=json-render-diagnostics",
        ],
        cwd=kit,
        stdout=subprocess.PIPE,
        check=True,
        text=True,
    )
    for line in result.stdout.splitlines():
        msg = json.loads(line)
        if (
            msg["reason"] == "compiler-artifact"
            and msg["target"]["name"] == "scan"
            and "example" in msg["target"]["kind"]
            and msg["executable"]
        ):
            return Path(msg["executable"])
    raise ValueError("Cargo did not report the scan example")


def defaults():
    try:
        limit = len(os.sched_getaffinity(0))
    except AttributeError:
        limit = os.cpu_count() or 1
    return sorted({min(n, limit) for n in (1, 4, 8, 16)})


def choose_modes(args):
    base = "ml-sum" if args.task == "ml" else "alignments"
    modes = [base]
    if args.sequential:
        modes.append(base + "-seq")
    if args.prefetch:
        modes.append(base + "-prefetch")
    if args.task == "ml" and (args.indexed or args.selective_cram):
        raise ValueError("the ML example uses the common reader only")
    if args.indexed or args.selective_cram:
        with args.input.open("rb") as src:
            is_cram = src.read(4) == b"CRAM"
        if args.selective_cram and not is_cram:
            raise ValueError("--selective-cram requires a CRAM input")
        if args.indexed:
            if is_cram:
                modes.append("cram-indexed-checked")
            elif args.input.suffix.lower() == ".bam":
                modes.append("bam-indexed")
            else:
                raise ValueError("use a .bam file or a CRAM input for --indexed")
            associated_index(args.input, modes)
        if args.selective_cram:
            modes.append("cram-select")
            if args.indexed:
                modes.append("cram-indexed")
                if sys.platform.startswith("linux"):
                    modes.append("cram-indexed-random")
    return modes


def associated_index(path, modes):
    if "cram-indexed-checked" in modes:
        suffixes = [".crai"]
    elif "bam-indexed" in modes:
        suffixes = [".bai", ".csi"]
    else:
        return None
    for suffix in suffixes:
        candidate = Path(str(path) + suffix)
        if candidate.is_file():
            return candidate
    raise ValueError("missing associated index with suffix " + " or ".join(suffixes))


def identity(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns


def sources(path, modes):
    index = associated_index(path, modes)
    return identity(path), (index, identity(index)) if index else None


def warmup_command():
    # Python's wait4 can include the interpreter's previous peak. Use
    # the native time utility for the warm-up only, if available.
    path = "/usr/bin/time"
    if not os.access(path, os.X_OK):
        return [], None, 1
    if sys.platform == "darwin":
        return [path, "-l"], rb"(\d+)\s+maximum resident set size", 1
    version = subprocess.run([path, "--version"], capture_output=True, check=False)
    if b"GNU" in version.stdout + version.stderr:
        return [path, "-f", r"\nscan_rss=%M"], rb"scan_rss=(\d+)", 1024
    return [], None, 1


def run_scan(cmd, monitor):
    prefix, pattern, unit = monitor
    start = time.perf_counter_ns()
    result = subprocess.run(
        [*prefix, *cmd],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE if prefix else None,
    )
    ns = time.perf_counter_ns() - start
    if result.returncode and result.stderr:
        print(result.stderr.decode(errors="replace"), end="", file=sys.stderr)
    result.check_returncode()
    matches = re.findall(pattern, result.stderr) if pattern else []
    rss = int(matches[-1]) * unit if matches else None
    raw = result.stdout.strip()
    if not raw.isdigit():
        raise ValueError(f"{cmd[1]} returned an invalid result")
    return ns, int(raw), rss


def measure(args, modes, scan):
    trials = []
    groups = {(mode, n): [] for mode in modes for n in args.workers}
    expected = None
    rng = random.Random(48730)
    initial = sources(args.input, modes)
    warmup = warmup_command()
    for r in range(args.rounds + 1):
        order = list(groups)
        if r:
            rng.shuffle(order)
        for mode, n in order:
            print(
                f"Round {r}/{args.rounds}  {mode}  workers={n}",
                file=sys.stderr,
                flush=True,
            )
            cmd = [scan, mode, args.input, str(n)]
            ns, value, rss = run_scan(cmd, warmup if not r else ([], None, 1))
            if expected is None:
                expected = value
            if value != expected:
                raise ValueError(
                    f"{mode} at {n} workers gave {value}, expected {expected}"
                )
            if sources(args.input, modes) != initial:
                raise ValueError("input changed during timing (data or index)")
            trials.append([mode, n, r, ns, value, initial[0][2], rss])
            if r:
                groups[mode, n].append(ns)
    return groups, trials


def report(groups, trials, dest):
    if dest:
        with dest.open("x", newline="") as output:
            writer = csv.writer(output)
            writer.writerow(
                [
                    "mode",
                    "workers",
                    "round",
                    "wall_ns",
                    "result",
                    "input_bytes",
                    "warmup_peak_bytes",
                ]
            )
            writer.writerows(trials)
    peaks = {(row[0], row[1]): row[6] for row in trials if not row[2]}
    walls = {key: median(times) for key, times in groups.items()}
    ref, count = next(iter(groups))
    baseline = walls[ref, count]
    print(f"Result {trials[0][4]} matched in {len(trials)} scans including warm-ups.")
    print(f"The reference is {ref} with a worker count of {count}.")
    print(
        f"{'mode':<22}{'workers':>8}{'median (s)':>14}{'MAD (s)':>12}{'speedup':>10}{'warm MiB':>12}"
    )
    for (mode, n), times in groups.items():
        t = walls[mode, n]
        mad = median(abs(x - t) for x in times)
        rss = peaks[mode, n]
        peak = f"{rss / 2**20:.1f}" if rss is not None else "-"
        print(
            f"{mode:<22}{n:8}{t / 1e9:14.6f}{mad / 1e9:12.6f}{baseline / t:9.2f}x{peak:>12}"
        )
    print("Warm MiB is the peak resident memory in the warm-up, when available.")
    if len({key[0] for key in groups}) > 1:
        print("The recommendation for each mode uses only that mode's timings.")
    for mode in dict.fromkeys(k[0] for k in groups):
        best = min(t for (m, _), t in walls.items() if m == mode)
        workers = min(
            n for (m, n), t in walls.items() if m == mode and t <= 1.05 * best
        )
        print(
            f"For {mode}, {workers} was the smallest worker count within 5% of its best median."
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--task", choices=["flags", "ml"], default="flags")
    p.add_argument("--workers", nargs="+", type=int, default=defaults())
    p.add_argument("--rounds", type=int, default=3)
    p.add_argument(
        "--sequential",
        action="store_true",
        help="also try a per-file Linux read-ahead hint on whole-file scans",
    )
    p.add_argument(
        "--prefetch",
        action="store_true",
        help="also try bounded prefetch during whole-file scans on Linux",
    )
    p.add_argument(
        "--indexed",
        action="store_true",
        help="also scan with a matching BAM index or CRAI and check all blocks",
    )
    p.add_argument(
        "--selective-cram",
        action="store_true",
        help="also try skipping unused blocks and their CRCs on CRAM",
    )
    p.add_argument(
        "--csv", type=Path, help="new file for all samples including warm-ups"
    )
    bin_opt = p.add_mutually_exclusive_group()
    bin_opt.add_argument(
        "--scan", type=Path, help="use an existing compiled scan example"
    )
    bin_opt.add_argument(
        "--root",
        "--kit",
        dest="kit",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Pasta workspace root or unpacked pasta-io kit",
    )
    args = p.parse_args()
    if not args.input.is_file():
        p.error("a stable regular input file is required")
    if args.rounds < 1 or not all(1 <= n <= 256 for n in args.workers):
        p.error("use positive rounds and 1..256 workers")
    if args.csv and args.csv.exists():
        p.error("choose a new CSV path")
    args.workers = sorted(set(args.workers))
    try:
        modes = choose_modes(args)
        if (args.sequential or args.prefetch) and not sys.platform.startswith("linux"):
            print(
                "On this system all whole-file modes use an ordinary open.",
                file=sys.stderr,
            )
        if args.selective_cram:
            print(
                "Selective CRAM runs leave skipped block CRCs unchecked.",
                file=sys.stderr,
            )
        scan = args.scan.resolve(strict=True) if args.scan else build(args.kit)
        print(
            f"Running {len(modes) * len(args.workers) * (args.rounds + 1)} scans, including warm-ups.",
            file=sys.stderr,
        )
        groups, trials = measure(args, modes, scan)
        report(groups, trials, args.csv)
    except (subprocess.CalledProcessError, OSError, ValueError) as error:
        p.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
