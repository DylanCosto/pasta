"""Take exactly 200,000 variant rows from an IGSR BGZF prefix. Keep all complete source blocks."""

import gzip
import struct
import subprocess
import sys


def block(stream):
    head = stream.read(18)
    if len(head) != 18 or head[12:14] != b"BC":
        raise ValueError("expected more BGZF blocks")
    n = struct.unpack_from("<H", head, 16)[0] + 1
    raw = head + stream.read(n - 18)
    return raw, gzip.decompress(raw)


with open(sys.argv[1], "rb") as inp, open(sys.argv[2], "xb") as out:
    left = 200000
    header = True
    while left:
        raw, data = block(inp)
        n = data.count(b"\n")
        if header:
            left += sum(row.startswith(b"#") for row in data.split(b"\n"))
            if b"#CHROM" in data:
                header = False
        if n < left:
            out.write(raw)
            left -= n
        else:
            last = b"\n".join(data.split(b"\n")[:left]) + b"\n"
            out.write(subprocess.check_output(["bgzip", "-c"], input=last))
            left = 0
