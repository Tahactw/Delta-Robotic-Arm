"""Exact static contract for pickplace/ENV.md (#574).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "ENV.md"


class TestPickplaceEnvExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 9092)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "e47f67abcdd22806c4cfb2a99e08de02c0b2ca6986e6bd014fdc7a72d27c723c")

    def test_title_and_ordered_headings(self):
        lines = self.txt.splitlines()
        self.assertEqual(
            lines[0],
            "# Gazebo Harmonic runtime — env setup (verified 2026-12-22)")
        headings = [ln for ln in lines if ln.startswith("## ")]
        self.assertEqual(headings, [
            "## Installed versions",
            "## Apt repo (already added on this VM)",
            "## Required env exports (source before every run)",
            "## Verified working",
            "## System plugins available (73, in "
            "`/usr/lib/x86_64-linux-gnu/gz-sim-8/plugins/`)",
            "## Workarounds applied on this VM",
        ])


if __name__ == "__main__":
    unittest.main()
