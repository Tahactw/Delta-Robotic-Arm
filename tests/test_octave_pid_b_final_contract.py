"""Static contract test for octave-pid-B final report/video (Issue #365).

Verifies the final report and evidence video exist, the report cites its
evidence sources and explicit not-measured bounds, and the size/hash
stated in the report match the tracked video file. No simulation, no
Octave rerun. Agent 17.
"""
import hashlib
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FINAL = ROOT / "octave-pid-b" / "final"
REPORT = FINAL / "FINAL-REPORT-octave-pid-B.md"
VIDEO = FINAL / "octave-pid-B-final-evidence.mp4"


class OctavePidBFinalContractTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = REPORT.read_text(encoding="utf-8") if REPORT.exists() else ""

    def test_report_and_video_exist(self):
        self.assertTrue(REPORT.is_file(), "final report missing")
        self.assertTrue(VIDEO.is_file(), "evidence video missing")
        self.assertGreater(VIDEO.stat().st_size, 0)

    def test_report_cites_evidence_sources(self):
        for needle in ("pid_compare.json", "control_log_seed7.csv",
                       "control_log_seed42.csv", "GNU Octave 8.4.0",
                       "octave-pid-B-final-evidence.mp4"):
            self.assertIn(needle, self.report)

    def test_not_measured_bounds_explicit(self):
        self.assertGreaterEqual(self.report.count("not-measured"), 5)
        self.assertIn("PD (ki=0) Gazebo", self.report)
        self.assertIn("bench/analytic only", self.report)
        self.assertIn("No new Gazebo simulation", self.report)

    def test_stated_video_size_matches_tracked_file(self):
        match = re.search(r"([\d,]+) bytes", self.report)
        self.assertIsNotNone(match, "report states no video size")
        stated = int(match.group(1).replace(",", ""))
        self.assertEqual(stated, VIDEO.stat().st_size)

    def test_stated_video_hash_matches_tracked_file(self):
        match = re.search(r"SHA-256\s*`([0-9a-f]{64})`", self.report)
        self.assertIsNotNone(match, "report states no SHA-256")
        digest = hashlib.sha256(VIDEO.read_bytes()).hexdigest()
        self.assertEqual(match.group(1), digest)


if __name__ == "__main__":
    unittest.main()
