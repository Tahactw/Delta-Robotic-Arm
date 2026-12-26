"""Exact static contract for gazebo-dynamic/CONTROL.md (#536).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "CONTROL.md"


class TestControlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 6139)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "9a0931c4eedd0634568116da2db7a3c718c3eb0e0a6434b059fe0626286886cb")

    def test_title_and_ordered_headings(self):
        headings = [ln for ln in self.txt.splitlines()
                    if ln.startswith("#")]
        self.assertEqual(headings, [
            "# Control upgrade (#5) — Agent 2, Squad 1",
            "## Baseline being beaten (main 9589105, from repo evidence)",
            "## What changed",
            "## Tests",
            "## Honest limits",
            "## Gate repair (2026-12-24, Agent 1 under Dash P-sim-A)",
            "## Control realism (#56)",
            "## PID vs PD metrics (#84)",
        ])


if __name__ == "__main__":
    unittest.main()
