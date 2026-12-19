import io
import sys
import tempfile
import unittest

from measure import MEMORY_TOOL, Suite, regression, run


class TestMeasurements(unittest.TestCase):
    def test_gate(self):
        self.assertTrue(regression([1] * 7, [1.06] * 7))
        self.assertFalse(regression([1] * 7, [1.04] * 7))
        self.assertFalse(regression([1] * 7, [0.9, 1.2, 1.3, 1.1, 1.1, 0.8, 1.0]))
        self.assertFalse(regression([1] * 7, [0.9] * 7))
        with self.assertRaises(ValueError):
            regression([1], [1.2])

    def test_different_outputs_fail(self):
        suite = Suite(io.StringIO(), 0)
        with self.assertRaisesRegex(RuntimeError, "output differs"):
            suite.case("mismatch", {"a": ["printf", "x"], "b": ["printf", "y"]}, None)

    def test_report_failures_and_usage(self):
        with self.assertRaisesRegex(RuntimeError, "exited 9"):
            run([sys.executable, "-c", "raise SystemExit(9)"], verify=True)
        data = run(["printf", "abc"], verify=True)
        self.assertEqual(data["output_bytes"], 3)
        self.assertGreater(data["wall_s"], 0)
        self.assertGreater(data["first_output_s"], 0)
        if MEMORY_TOOL:
            self.assertIsInstance(data["rss_bytes"], int)

    def test_pipe_and_timed_output(self):
        with tempfile.NamedTemporaryFile() as f:
            f.write(b"abc")
            f.flush()
            data = run(["cat"], verify=True, pipe=f.name)
            self.assertEqual(data["output_bytes"], 3)
            timed = run(["cat"], verify=False, pipe=f.name)
            for field in ("rss_bytes", "output_bytes", "first_output_s", "sha256"):
                self.assertIsNone(timed[field])

    def test_gate_reports_a_regression(self):
        from unittest.mock import patch
        suite = Suite(io.StringIO(), 7, gate=True)
        with patch("measure.run", side_effect=lambda cmd, **kw: {
                "wall_s": float(cmd[0]), "sha256": "same"}):
            suite.case("slower", {"before": ["1"], "pasta": ["2"]}, None)
        self.assertEqual(suite.failures, ["slower"])


class TestSummary(unittest.TestCase):
    def test_summary_keeps_verification_separate(self):
        from summarize import summarize
        rows = [
            {"method": m, "round": i, "case": "read", "wall_s": v, "cpu_s": i,
             "output_bytes": 42, "sha256": "ok"}
            for m, values in [("pasta", [150, 1, 3]), ("before", [200, 4, 4])]
            for i, v in enumerate(values)
        ]
        first = next(summarize(reversed(rows), "scans"))
        self.assertEqual(first["method"], "before")
        result = next(summarize(rows, "scans"))
        self.assertEqual(result["median_wall_s"], 2)
        self.assertEqual(result["mad_wall_s"], 1)
        self.assertEqual(result["median_cpu_s"], 1.5)
        self.assertEqual(result["speedup_vs_before"], 2)
        self.assertIsNone(result["regression"])
        for bad in [rows[:-1], rows[1:], rows + rows, [dict(rows[0], sha256="bad"), *rows[1:]]]:
            with self.assertRaises(ValueError):
                list(summarize(bad, "scans"))

    def test_write_and_verification_only(self):
        from summarize import summarize
        rows = [{"method": "pasta", "level": 5, "round": 0, "input_bytes": 8, "output_bytes": 12}]
        result = next(summarize(rows, "compression"))
        self.assertEqual(result["output_bytes"], 12)
        self.assertIsNone(result["median_wall_s"])
        self.assertIsNone(result["regression"])
