#!/usr/bin/env python3
"""Create deterministic BCF fixtures covering genotype widths, padding and equal positions."""

import argparse
import itertools
import subprocess
from pathlib import Path

# The 64th ALT allele needs an Int16 genotype word. The other cases use Int8.
WIDE = ",".join("".join(x) for x in itertools.product("ACGT", repeat=3))
CASES = [
    ("mixed-ploidy", 3202, 32768, "G", ("0/0", "0|1", "1/1", "0/.", ".", "0/1", "./.")),
    ("multiallelic", 3202, 16384, ",".join(WIDE.split(",")[:11]),
     ("0/0", "0/0", "2/3", "9/10", "10/11", "./.")),
    ("wide-gt", 3202, 16384, WIDE, ("63|64", "0/0", ".|.", "2/0", "0/10")),
    ("haploid", 3202, 65536, "G", ("0", "1", ".", "0", "1")),
    ("few-samples", 8, 500000, "G", ("0/0", "0|1", "1/1", "./.", "0/.")),
]


def write_file(path, samples, rows, alt, values, *, coincident=False):
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=chrT,length=1000000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"s{i}" for i in range(samples))
        + "\n"
    )
    tails = []
    for shift in range(len(values)):
        calls = "\t".join(values[(j + shift) % len(values)] for j in range(samples))
        tails.append(f"\t.\tC\t{alt}\t.\tPASS\t.\tGT\t{calls}\n".encode())
    with subprocess.Popen(
        ["bcftools", "view", "--no-version", "-Ob", "-o", path, "-"],
        stdin=subprocess.PIPE,
    ) as child:
        with child.stdin as dst:
            dst.write(header.encode())
            if coincident:
                # Use distinct alleles so the checksum is sensitive to ordering.
                alts = itertools.product("AGT", repeat=10)
                for i in range(rows):
                    allele = "".join(next(alts))
                    dst.write(f"chrT\t1\tid{i}\tC\t{allele}\t.\tPASS\t.\tGT\t0/1\n".encode())
            else:
                for pos in range(1, rows + 1):
                    dst.write(f"chrT\t{pos}".encode() + tails[pos % len(tails)])
        if child.wait():
            raise RuntimeError(f"failed to create {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for the BCF files")
    parser.add_argument("--small", action="store_true", help="write just 64 rows of each")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    for name, samples, rows, alt, values in CASES:
        if args.small:
            rows = 64
        path = args.output / f"{name}.bcf"
        write_file(path, samples, rows, alt, values)
        print(name, rows, samples, path.stat().st_size, flush=True)
    rows = 64 if args.small else 50000
    path = args.output / "coincident.bcf"
    write_file(path, 1, rows, None, (), coincident=True)
    print("coincident", rows, 1, path.stat().st_size, flush=True)


if __name__ == "__main__":
    main()
