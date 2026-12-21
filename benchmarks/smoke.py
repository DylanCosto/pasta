#!/usr/bin/env python3
"""Self-contained, untimed CI exercise. No network, datasets or installed HTS tools."""

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def fixtures(d, cli):
    ref = "ACGT" * 10000
    (d / "t.fa").write_text(">t\n" + ref + "\n")
    (d / "t.fa.fai").write_text(f"t\t{len(ref)}\t3\t{len(ref)}\t{len(ref)+1}\n")
    with (d / "t.sam").open("w") as sam:
        print(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:t\tLN:{len(ref)}", file=sam)
        for i in range(2048):
            print(f"r{i}\t0\tt\t{4*i+1}\t{i%60}\t80M\t*\t0\t0\t{ref[:80]}\t{'I'*80}"
                  f"\tXX:B:i,3,7\tML:B:C,0,1,{i % 256}", file=sam)
    with (d / "t.vcf").open("w") as vcf:
        print('##fileformat=VCFv4.3\n##contig=<ID=t,length=40000>\n'
              '##FILTER=<ID=Low,Description="Low quality">\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">', file=vcf)
        names = "\t".join(f"s{i}" for i in range(32))
        print(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}", file=vcf)
        for i in range(640):
            label = "PASS" if i % 5 else "Low"
            sample = ".:." if i % 7 == 0 else "0|1:10"
            depth = 50 if i % 3 else 1
            print(f"t\t{i//2+1}\ts{i}\tA\tC\t.\t{label}\t.\tGT:DP\t"
                  + (sample + "\t") * 31 + f"1/1:{depth}", file=vcf)
    for tool, args in [
        ("ntools", "view -b -o t.bam t.sam"),
        ("ntools", "index t.bam"),
        ("ntools", "view -C -T t.fa -o t.cram t.sam"),
        ("ntools", "index t.cram"),
        ("vtools", "view --no-version -Ob -o t.bcf t.vcf"),
        ("vtools", "view --no-version -Oz -o t.vcf.gz t.vcf"),
    ]:
        subprocess.run([cli / tool, *args.split()], check=True, cwd=d)


def smoke(d, cli, bench, hts_read=None, hts_gt=None):
    fixtures(d, cli)
    probe = bench / "pasta-io-bench"
    expected = sum(i % 60 >= 30 for i in range(2048))
    for op, src in [("scan", "t.bam"), ("core", "t.bam"), ("cram-scan", "t.cram")]:
        records, accepted, _ = subprocess.check_output([probe, op, src], cwd=d).split()
        if (int(records), int(accepted)) != (2048, expected):
            raise RuntimeError(f"unexpected counts in {src}")
    for op in ("core", "array", "decode", "cram-scan", "cram-array", "cram-scan-full"):
        path = "t.cram" if op.startswith("cram-") else "t.bam"
        args = [op, path, "2"]
        if op == "cram-scan-full":
            args.append("t.fa")
        control = subprocess.check_output([probe, *args], cwd=d)
        for hint in ("--sequential", "--prefetch"):
            if subprocess.check_output([probe, hint, *args], cwd=d) != control:
                raise RuntimeError(f"{hint} scan differs in {op}")
        if op in ("cram-scan", "cram-array"):
            checked = [probe, op + "-checked-index", path, "2", "t.cram.crai"]
            if subprocess.check_output(checked, cwd=d) != control:
                raise RuntimeError(f"checked indexed scan differs in {op}")
        if op == "cram-scan":
            random_index = [probe, "cram-scan-random-index", path, "2", "t.cram.crai"]
            if subprocess.check_output(random_index, cwd=d) != control:
                raise RuntimeError("random access hint changed the count")
    # One common API must produce the same ordered result across formats.
    reductions = set()
    for op, path in [("unified-flags", "t.sam"), ("unified-records", "t.sam"),
                     ("unified-flags", "t.bam"), ("unified-decode", "t.bam"),
                     ("unified-flags", "t.cram"), ("unified-records", "t.cram")]:
        args = [probe, op, path, "4"]
        if path == "t.cram" and op == "unified-records":
            args.append("t.fa")
        reductions.add(subprocess.check_output(args, cwd=d))
    if len(reductions) != 1:
        raise RuntimeError("alignment scans disagree")
    arrays = set()
    for op in ("array", "array-iter", "noodles-array", "cram-array", "cram-array-iter",
               "cram-array-owned", "cram-array-select", "cram-array-index"):
        path = "t.cram" if op.startswith("cram-") else "t.bam"
        cmd = [probe, op, path, "2"]
        if op == "cram-array-index":
            cmd.append("t.cram.crai")
        records, elements, digest = subprocess.check_output(cmd, cwd=d).split()
        arrays.add(digest)
        if (int(records), int(elements)) != (2048, 3 * 2048) or len(arrays) != 1:
            raise RuntimeError(f"unexpected array counts or digest in {op}")
    # t:1-70 includes 18 records, t:60-100 includes 25. Count the first
    # region twice, preserving every overlap in request order.
    for op in ("regions", "regions-default", "regions-scan", "regions-fold", "noodles-regions"):
        cmd = [probe, op, "t.bam", "2", "t.bam.bai", "t:1-70", "t:60-100", "t:1-70"]
        if int(subprocess.check_output(cmd, cwd=d).split()[0]) != 61:
            raise RuntimeError(f"unexpected indexed count in {op}")
    for src in ["t.bcf", "t.vcf.gz"]:
        gt = subprocess.check_output([probe, "gt", src], cwd=d).split()
        if int(gt[0]) != 640 or int(gt[1]) != sum(2 + 31 * (i % 7 != 0) for i in range(640)):
            raise RuntimeError(f"unexpected allele count in {src}")
        args = [sys.executable, HERE / "run.py", "--rounds", "0", "--workers", "0", "2",
                "--bench", bench, "--cli", cli, "--csv", src + ".csv",
                "--variants", src, "--gt", "--filter", "FMT/DP>40"]
        if hts_read:
            args.extend(["--hts-read", hts_read])
        if hts_gt:
            args.extend(["--hts-gt", hts_gt])
        if src == "t.bcf":
            args.extend(["--sam", "t.sam", "--bam", "t.bam", "--bai", "t.bam.bai", "--regions", "t:1-70", "t:60-100",
                         "--cram", "t.cram", "--crai", "t.cram.crai",
                         "--reference", "t.fa", "--pipe"])
        subprocess.run(args, check=True, cwd=d)
    for workers in ("0", "2"):
        subprocess.run(
            [sys.executable, HERE / "write.py", "--bench", bench, "--csv", f"write-{workers}.csv",
             "--workers", workers, "--rounds", "0", "t.bam"],
            cwd=d, check=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli", type=Path, default=HERE.parent / "target/debug")
    parser.add_argument("--bench", type=Path, default=HERE / "target/debug")
    parser.add_argument("--hts-read", type=Path)
    parser.add_argument("--hts-gt", type=Path)
    a = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        smoke(Path(directory), a.cli.resolve(), a.bench.resolve(),
              a.hts_read and a.hts_read.resolve(), a.hts_gt and a.hts_gt.resolve())
