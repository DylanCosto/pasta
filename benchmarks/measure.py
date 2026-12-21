"""Paired process measurements and a noise-aware regression check (Linux and macOS)."""

import csv
import hashlib
import os
import random
import re
import subprocess
import sys
import tempfile
import time
from statistics import median


def memory_tool():
    # wait4 on the process started by Python can include the interpreter's
    # pre-exec memory high water mark. Let a tiny native program launch the
    # child on the verification pass. Keep the timed launches direct.
    path = "/usr/bin/time"
    if not os.access(path, os.X_OK):
        return [], None, 1
    if sys.platform == "darwin":
        return [path, "-l"], rb"(\d+)\s+maximum resident set size", 1
    version = subprocess.run([path, "--version"], capture_output=True, check=False)
    if b"GNU" in version.stdout + version.stderr:
        return [path, "-f", r"\nbench_rss=%M"], rb"bench_rss=(\d+)", 1024
    return [], None, 1


MEMORY_TOOL, RSS_PATTERN, RSS_UNIT = memory_tool()


def run(argv, *, verify, pipe=None, evict=None):
    """Record RSS and stdout once, then time the program without instrumentation."""
    if evict:
        # Advisory only. Never drop a machine's page cache.
        with open(evict, "rb") as src:
            os.posix_fadvise(src.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
    digest = hashlib.sha256()
    size = 0
    first = None
    with tempfile.TemporaryFile() as errors:
        start = time.monotonic_ns()
        feeder = None
        if pipe:
            with open(pipe, "rb") as source:
                feeder = subprocess.Popen(["cat"], stdin=source, stdout=subprocess.PIPE)
        try:
            child = subprocess.Popen(
                [*MEMORY_TOOL, *argv] if verify else argv,
                stdin=feeder.stdout if feeder else subprocess.DEVNULL,
                stdout=subprocess.PIPE if verify else subprocess.DEVNULL,
                bufsize=0, stderr=errors,
            )
        except BaseException:
            if feeder:
                feeder.stdout.close()
                feeder.wait()
            raise
        if feeder:
            feeder.stdout.close()
        if verify:
            with child.stdout as stream:
                while chunk := stream.read(256 * 1024):
                    if first is None:
                        first = (time.monotonic_ns() - start) / 1e9
                    size += len(chunk)
                    digest.update(chunk)
        _, status, usage = os.wait4(child.pid, 0)
        wall = (time.monotonic_ns() - start) / 1e9
        child.returncode = os.waitstatus_to_exitcode(status)
        if feeder and feeder.wait() != 0 and not child.returncode:
            raise RuntimeError(f"pipe input failed for {argv}")
        if child.returncode:
            errors.seek(0)
            raise RuntimeError(f"{argv} exited {child.returncode}\n{errors.read().decode(errors='replace')}")
        rss = None
        if verify and RSS_PATTERN:
            errors.seek(0)
            measurements = re.findall(RSS_PATTERN, errors.read())
            if measurements:
                rss = int(measurements[-1]) * RSS_UNIT
        return {
            "wall_s": wall, "cpu_s": usage.ru_utime + usage.ru_stime,
            "rss_bytes": rss,
            "first_output_s": first, "output_bytes": size if verify else None,
            "sha256": digest.hexdigest() if verify else None,
        }


def mad(data):
    center = median(data)
    return median(abs(x - center) for x in data)


def regression(before, after):
    """Require both a >5% median change and separation beyond paired noise."""
    if len(before) != len(after) or len(before) < 7:
        raise ValueError("a gate needs at least seven paired observations")
    ratios = [b / a for a, b in zip(before, after)]
    shift = median(ratios) - 1
    return median(after) > 1.05 * median(before) and shift > max(0.05, 3 * mad(ratios))


class Suite:
    def __init__(self, out, rounds, gate=False, evict=False):
        self.random = random.Random(20261219)
        self.rounds = rounds
        self.gate = gate
        self.evict = evict
        self.failures = []
        self.count = 0
        self.stream = out
        self.csv = csv.DictWriter(out, fieldnames=[
            "case", "method", "round", "wall_s", "cpu_s", "rss_bytes",
            "first_output_s", "output_bytes", "sha256", "command",
        ])
        self.csv.writeheader()

    def case(self, name, commands, path, pipe=False):
        """The first pass checks complete outputs. Only later passes count."""
        self.count += 1
        times = {key: [] for key in commands}
        expected = None
        for i in range(self.rounds + 1):
            methods = list(commands)
            self.random.shuffle(methods)
            for method in methods:
                argv = [os.fspath(arg) for arg in commands[method]]
                data = run(argv, verify=i == 0, pipe=path if pipe else None,
                           evict=path if self.evict else None)
                self.csv.writerow(dict(case=name, method=method, round=i, command=argv, **data))
                self.stream.flush()
                if i:
                    times[method].append(data["wall_s"])
                elif expected is None:
                    expected = data["sha256"]
                elif data["sha256"] != expected:
                    raise RuntimeError(f"{name} output differs for {method}. See the round-zero hashes.")
        if not self.rounds:
            print(name, "verified", flush=True)
            return
        print(name, *(f"{k} {median(v):.5f}s" for k, v in times.items()), flush=True)
        if self.gate and regression(times["before"], times["pasta"]):
            self.failures.append(name)
