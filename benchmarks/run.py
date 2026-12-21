#!/usr/bin/env python3
"""Run equivalent public-API and CLI workloads. See README.md for fixture contracts."""

import argparse
import os
import platform
import subprocess
import sys
from pathlib import Path

from measure import Suite

HERE = Path(__file__).resolve().parent


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bench", type=Path, default=HERE / "target/release")
    p.add_argument("--cli", type=Path, help="directory with ntools and vtools")
    p.add_argument("--hts", type=Path, help="directory with samtools and bcftools")
    p.add_argument("--hts-gt", type=Path, help="optional HTSlib genotype probe from hts_gt.c")
    p.add_argument("--hts-read", type=Path, help="optional HTSlib reader probe from hts_read.c")
    p.add_argument("--only", nargs="+", metavar="CASE", help="case names without worker suffixes")
    p.add_argument("--before", type=Path, help="baseline directory with the same binaries")
    p.add_argument("--legacy", action="store_true", help="baseline predates borrowed scans")
    p.add_argument("--rounds", type=int, default=7, help="0 just verifies outputs")
    p.add_argument("--gate", action="store_true", help="fail on confirmed regressions")
    p.add_argument("--workers", type=int, nargs="+", default=[0, 4])
    p.add_argument("--csv", type=Path, required=True)
    p.add_argument("--evict", action="store_true", help="advise eviction of the input before runs")
    p.add_argument("--pipe", action="store_true", help="also stream the alignment inputs on stdin")
    p.add_argument("--sam", type=Path, help="plain uncompressed SAM with normalized placement fields")
    p.add_argument("--bam", type=Path)
    p.add_argument("--bai", type=Path, help="run partitioned BAM scans and optional --regions queries")
    p.add_argument("--regions", nargs="+", help="regions in an indexed BAM")
    p.add_argument("--cram", type=Path)
    p.add_argument("--crai", type=Path, help="also run selective scans using independent CRAM streams")
    p.add_argument("--reference", type=Path, help="indexed FASTA for full CRAM decode")
    p.add_argument("--variants", type=Path, help="a VCF or BCF")
    p.add_argument("--gt", action="store_true", help="all records have GT")
    p.add_argument("--filter", metavar="EXPR", help="view -f PASS -i EXPR")
    a = p.parse_args()
    if not any([a.sam, a.bam, a.cram, a.variants]):
        p.error("supply a SAM, BAM, CRAM, VCF or BCF")
    if a.rounds < 0 or any(n < 0 for n in a.workers):
        p.error("rounds and worker counts must be nonnegative")
    if len(a.workers) != len(set(a.workers)):
        p.error("worker counts must be distinct")
    if a.pipe and not (a.sam or a.bam or a.cram):
        p.error("--pipe needs an alignment input")
    if a.hts_gt and not a.gt:
        p.error("--hts-gt needs --gt")
    if a.legacy and not a.before:
        p.error("--legacy needs --before")
    if a.reference and not a.cram:
        p.error("--reference needs --cram")
    if a.gate and (not a.before or a.rounds < 7):
        p.error("use --gate with --before and at least seven paired rounds")
    if a.evict and not all(hasattr(os, attr) for attr in ("posix_fadvise", "POSIX_FADV_DONTNEED")):
        p.error("this system lacks posix_fadvise")
    if (a.hts or a.pipe or (a.regions and not a.bai) or a.filter) and not a.cli:
        p.error("CLI comparisons require --cli")
    if a.bai and not a.bam:
        p.error("--bai needs --bam")
    if a.crai and not a.cram:
        p.error("--crai needs --cram")
    if a.regions and not a.bam:
        p.error("regions need an indexed --bam")
    if (a.gt or a.filter) and not a.variants:
        p.error("--gt and --filter need --variants")
    return a


def cases(suite, a):
    probe = "pasta-io-bench"
    selected = set()
    verified_gt = False

    def enabled(name):
        if not a.only or name in a.only:
            selected.add(name)
            return True
        return False

    def api(name, path, n, op, *extra, compare=()):
        nonlocal verified_gt
        if not enabled(name):
            return
        args = [path, str(n), *extra]
        # The index is an argument only for the new whole-file scan.
        indexed = op in ("index-core", "index-decode") or op.endswith("-index")
        simple_args = args[:2] if indexed else args
        if op == "inflate":
            subprocess.run([a.bench / probe, "verify-inflate", *args], check=True)
        if op in {"gt", "gt-fold", "ac"} and not verified_gt:
            subprocess.run([a.bench / probe, "gt-verify", path], check=True)
            verified_gt = True
        commands = {"pasta": [a.bench / probe, op, *args]}
        if a.before:
            fallback = {"scan": "reuse", "core": "reuse", "array": "array-iter",
                        "cram-array": "cram-array-owned", "cram-array-select": "cram-array-owned",
                        "cram-array-index": "cram-array-owned",
                        "cram-array-checked-index": "cram-array-owned",
                        "cram-scan-checked-index": "cram-owned",
                        "cram-scan": "cram-owned", "cram-scan-select": "cram-owned",
                        "cram-scan-index": "cram-owned", "index-core": "reuse",
                        "index-decode": "decode",
                        "cram-scan-full": "cram-full", "regions-fold": "regions",
                        "regions-scan": "regions", "gt-fold": "gt",
                        "decode-fold": "decode", "decode-shared": "decode",
                        "decode-selected": "decode",
                        "first-deferred": "first"}
            if name == "sam-flags":
                fallback[op] = "sam-read"
            old = fallback.get(op, op) if a.legacy else op
            before_args = simple_args if a.legacy else args
            commands["before"] = [a.before / probe, old, *before_args]
        if a.hts_read and name == "sam-flags":
            commands["htslib"] = [a.hts_read, "scan", *args]
        if a.hts_gt and op in {"gt", "gt-fold", "ac"}:
            commands["htslib"] = [a.hts_gt, path, "ac" if op == "ac" else "gt", str(n)]
        if a.hts_read and op in {
            "inflate", "scan", "core", "array", "reuse", "first", "first-deferred",
            "cram-scan", "cram-scan-full", "cram-array", "sites",
            "regions", "regions-scan", "regions-fold",
        }:
            commands["htslib"] = [a.hts_read, op, *args]
        for other in compare:
            commands[other] = [a.bench / probe, other, *simple_args]
        suite.case(f"{name}-{n}", commands, path)

    def cli(name, tool, path, n, options, pipe=False):
        if not enabled(name):
            return
        args = ["view", *options, "--threads", str(n), "-" if pipe else path]
        commands = {"pasta": [a.cli / tool, *args]}
        if a.before:
            commands["before"] = [a.before / tool, *args]
        if a.hts:
            ref = "samtools" if tool == "ntools" else "bcftools"
            commands["hts"] = [a.hts / ref, *args]
        if n:
            commands["serial"] = [a.cli / tool, "view", *options, "-" if pipe else path]
        suite.case(f"{name}-{n}", commands, path, pipe=pipe)

    for n in a.workers:
        if a.sam:
            if n:
                api("sam-flags", a.sam, n, "unified-flags",
                    compare=["unified-records", "sam-prefix", "sam-read", "noodles-sam"])
            else:
                api("sam-flags", a.sam, n, "sam-prefix", compare=["sam-read", "noodles-sam"])
        if a.cram:
            api("cram-flags", a.cram, n, "cram-scan", compare=["cram-owned"])
            api("cram-array", a.cram, n, "cram-array", compare=["cram-array-iter", "cram-array-owned"])
            if n:
                api("cram-select", a.cram, n, "cram-scan-select", compare=["cram-scan"])
                api("cram-array-select", a.cram, n, "cram-array-select", compare=["cram-array"])
                if a.crai:
                    api("cram-checked-index", a.cram, n, "cram-scan-checked-index", a.crai,
                        compare=["cram-scan"])
                    api("cram-array-checked-index", a.cram, n, "cram-array-checked-index", a.crai,
                        compare=["cram-array"])
                    api("cram-array-indexed", a.cram, n, "cram-array-index", a.crai,
                        compare=["cram-array", "cram-array-select"])
                    api("cram-indexed", a.cram, n, "cram-scan-index", a.crai,
                        compare=["cram-scan", "cram-scan-select"])
            if a.reference:
                api("cram-full", a.cram, n, "cram-scan-full", a.reference, compare=["cram-full"])
        if a.bam:
            api("bgzf", a.bam, n, "inflate", compare=["noodles-inflate"])
            api("bam-first", a.bam, n, "first", compare=["noodles-first"])
            if n:
                api("bam-first-deferred", a.bam, n, "first-deferred",
                    compare=["first", "noodles-first"])
            api("bam-read", a.bam, n, "reuse", compare=["noodles"])
            api("bam-scan", a.bam, n, "scan", compare=["reuse", "noodles"])
            api("bam-core", a.bam, n, "core", compare=["scan", "noodles"])
            api("bam-array", a.bam, n, "array", compare=["array-iter", "noodles-array"])
            api("bam-iter", a.bam, n, "iter", compare=["reuse", "noodles-iter"])
            api("bam-decode", a.bam, n, "decode", compare=["reuse", "noodles-decode"])
            api("bam-decode-selected", a.bam, n, "decode-selected", compare=["decode"])
            if n >= 2:
                api("bam-decode-fold", a.bam, n, "decode-fold", compare=["decode"])
                api("bam-decode-shared", a.bam, n, "decode-shared",
                    compare=["decode", "decode-fold"])
            if a.bai and n:
                api("bam-index-core", a.bam, n, "index-core", a.bai, compare=["core"])
                api("bam-index-decode", a.bam, n, "index-decode", a.bai, compare=["decode"])
            if a.bai and a.regions:
                api("bam-regions", a.bam, n, "regions", a.bai, *a.regions,
                    compare=["regions-default", "noodles-regions"])
                api("bam-regions-scan", a.bam, n, "regions-scan", a.bai, *a.regions,
                    compare=["regions", "noodles-regions"])
                if n:
                    api("bam-regions-fold", a.bam, n, "regions-fold", a.bai, *a.regions,
                        compare=["regions", "noodles-regions"])
        if a.variants:
            api("sites", a.variants, n, "sites", compare=["sites-full"])
            api("synced-sites", a.variants, n, "synced-sites", compare=["sites"])
            if a.gt:
                api("gt", a.variants, n, "gt")
                api("ac", a.variants, n, "ac", compare=["gt"])
                if n >= 2:
                    api("gt-fold", a.variants, n, "gt-fold", compare=["gt"])
        if not a.cli:
            continue
        for fmt, path in [("sam", a.sam), ("bam", a.bam), ("cram", a.cram)]:
            if path:
                count = ["-c", "-F", "4", "-q", "30"]
                cli(fmt + "-count", "ntools", path, n, count)
                if a.pipe:
                    cli(fmt + "-pipe", "ntools", path, n, count, pipe=True)
        if a.bam:
            cli("bam-sam", "ntools", a.bam, n, [])
            cli("bam-sam-filter", "ntools", a.bam, n, ["-F", "4", "-q", "30"])
        if a.cram and a.reference:
            cli("cram-sam-filter", "ntools", a.cram, n, ["-T", a.reference, "-F", "4", "-q", "30"])
            cli("cram-sam", "ntools", a.cram, n, ["-T", a.reference])
        if a.variants:
            cli("view", "vtools", a.variants, n, ["-H"])
            if a.filter:
                cli("select", "vtools", a.variants, n, ["-H", "-f", "PASS", "-i", a.filter])
            if enabled("query"):
                args = ["query", "--threads", str(n), "-f", r"%CHROM\t%POS\t%REF\t%ALT\n", a.variants]
                commands = {"pasta": [a.cli / "vtools", *args]}
                if a.before:
                    commands["before"] = [a.before / "vtools", *args]
                # --threads is a vtools extension for query. Compare the
                # standard syntax against bcftools only in the serial case.
                if n:
                    commands["serial"] = [a.cli / "vtools", "query", *args[3:]]
                elif a.hts:
                    commands["hts"] = [a.hts / "bcftools", "query", *args[3:]]
                suite.case(f"query-{n}", commands, a.variants)
        if a.regions and enabled("regions"):
            # Preserve argument order and repeated hits in overlapping regions.
            opts = ["view", "-c", "--threads", str(n), a.bam, *a.regions]
            commands = {"pasta": [a.cli / "ntools", *opts]}
            if a.before:
                commands["before"] = [a.before / "ntools", *opts]
            if a.hts:
                commands["hts"] = [a.hts / "samtools", *opts]
            suite.case(f"regions-{n}", commands, a.bam)

    missing = set(a.only or ()) - selected
    if not suite.count or missing:
        raise ValueError(f"no matching workload for {sorted(missing)}. Check inputs and --cli.")


def main():
    a = arguments()
    print(platform.platform(), platform.machine(), "cache advice", a.evict)
    if hasattr(os, "sched_getaffinity"):
        print("CPUs", sorted(os.sched_getaffinity(0)))
    a.csv.parent.mkdir(parents=True, exist_ok=True)
    with a.csv.open("x", newline="") as out:
        suite = Suite(out, a.rounds, a.gate, a.evict)
        cases(suite, a)
    if suite.failures:
        sys.exit("Confirmed regressions in " + ", ".join(suite.failures))


if __name__ == "__main__":
    main()
