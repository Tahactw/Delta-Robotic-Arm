"""Exact static contract for octave-pid-b/04-metrics-A19.md (#591).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-b" / "04-metrics-A19.md"


class TestOctaveMetricsA19ExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 4192)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "ad17cab6dab10ff3102e8dc2e01209e7f1da2a40b22df999492b55bde5ffe153")

    def test_title_and_ordered_headings(self):
        headings = [ln for ln in self.txt.splitlines()
                    if ln.startswith("#")]
        self.assertEqual(headings, [
            "# PD/PID metrics table — Agent 19 (octave-pid-B, Issue #188)",
            "## Measured (Gazebo reference runs, current plugin = PID ki=1.2)",
            "## Analytic (single-joint step, NOT Gazebo-measured)",
            "## Octave computation",
            "## Gaps (explicit)",
        ])


if __name__ == "__main__":
    unittest.main()
