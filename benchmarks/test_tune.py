"""Checks for the standalone whole-file worker comparison."""

import contextlib
import csv
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from tune import choose_modes, measure, report, run_scan


class TestTuning(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "sample file.bam"
        self.path.write_bytes(b"BAM\x01")
        self.args = SimpleNamespace(
            input=self.path,
            task="flags",
            workers=[1, 4],
            rounds=2,
            indexed=False,
            selective_cram=False,
            sequential=False,
            prefetch=False,
        )

    def test_access_modes_are_explicit(self):
        self.assertEqual(choose_modes(self.args), ["alignments"])
        self.args.sequential = True
        self.assertEqual(choose_modes(self.args), ["alignments", "alignments-seq"])
        self.args.indexed = True
        with self.assertRaisesRegex(ValueError, "missing associated index"):
            choose_modes(self.args)
        Path(str(self.path) + ".csi").touch()
        self.assertIn("bam-indexed", choose_modes(self.args))
        self.args.selective_cram = True
        with self.assertRaisesRegex(ValueError, "CRAM input"):
            choose_modes(self.args)
        self.path.write_bytes(b"CRAM")
        Path(str(self.path) + ".crai").touch()
        with patch("sys.platform", "linux"):
            self.assertEqual(
                choose_modes(self.args)[-3:],
                ["cram-select", "cram-indexed", "cram-indexed-random"],
            )
        self.args.selective_cram = False
        self.assertEqual(
            choose_modes(self.args),
            ["alignments", "alignments-seq", "cram-indexed-checked"],
        )
        self.args.task = "ml"
        with self.assertRaisesRegex(ValueError, "common reader"):
            choose_modes(self.args)
        self.args.indexed = self.args.selective_cram = False
        self.assertEqual(choose_modes(self.args), ["ml-sum", "ml-sum-seq"])
        self.args.prefetch = True
        self.assertEqual(
            choose_modes(self.args), ["ml-sum", "ml-sum-seq", "ml-sum-prefetch"]
        )

    @patch("tune.warmup_command", return_value=(["time"], None, 1))
    def test_round_zero_is_recorded_and_excluded(self, _):
        def scan(cmd, monitor):
            if monitor[0]:
                return 1, 55, 8 << 20
            return (105 if cmd[-1] == "1" else 100), 55, None

        stream = io.StringIO()
        dest = self.path.with_suffix(".csv")
        with patch("tune.run_scan", scan), contextlib.redirect_stderr(io.StringIO()):
            groups, trials = measure(self.args, ["alignments"], "scan")
        self.assertEqual(groups[("alignments", 1)], [105, 105])
        self.assertEqual(groups[("alignments", 4)], [100, 100])
        with contextlib.redirect_stdout(stream):
            report(groups, trials, dest)
        self.assertIn("1 was the smallest", stream.getvalue())
        with dest.open() as src:
            rows = list(csv.DictReader(src))
        self.assertEqual(len(rows), 6)
        self.assertEqual(
            [r["warmup_peak_bytes"] for r in rows], [str(8 << 20)] * 2 + [""] * 4
        )
        with self.assertRaises(FileExistsError):
            report(groups, trials, dest)

    @patch("tune.warmup_command", return_value=([], None, 1))
    def test_inconsistent_result_fails(self, _):
        with (
            patch("tune.run_scan", side_effect=[(1, 2, None), (1, 3, None)]),
            self.assertRaisesRegex(ValueError, "expected 2"),
            contextlib.redirect_stderr(io.StringIO()),
        ):
            measure(self.args, ["alignments"], "scan")

    @patch("tune.warmup_command", return_value=([], None, 1))
    def test_input_must_stay_unchanged(self, _):
        def scan(cmd, monitor):
            self.path.write_bytes(b"more data")
            return 1, 2, None

        with (
            patch("tune.run_scan", scan),
            contextlib.redirect_stderr(io.StringIO()),
            self.assertRaisesRegex(ValueError, "input changed"),
        ):
            measure(self.args, ["alignments"], "scan")

    @patch("tune.warmup_command", return_value=([], None, 1))
    def test_index_must_stay_unchanged(self, _):
        self.args.indexed = True
        index = Path(str(self.path) + ".csi")
        index.touch()

        def scan(cmd, monitor):
            Path(str(self.path) + ".bai").touch()
            return 1, 2, None

        with (
            patch("tune.run_scan", scan),
            contextlib.redirect_stderr(io.StringIO()),
            self.assertRaisesRegex(ValueError, "input changed"),
        ):
            measure(self.args, choose_modes(self.args), "scan")

    def test_subprocess_result(self):
        plain = ([], None, 1)
        cmd = [sys.executable, "-c"]
        ns, value, rss = run_scan([*cmd, "print(179)"], plain)
        self.assertGreater(ns, 0)
        self.assertEqual(value, 179)
        self.assertIsNone(rss)
        with self.assertRaisesRegex(ValueError, "invalid result"):
            run_scan([*cmd, "print('2 3')"], plain)
        with self.assertRaises(subprocess.CalledProcessError):
            run_scan([*cmd, "raise SystemExit(7)"], plain)
