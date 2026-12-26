"""Exact static contract for pickplace/README.md (#562).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "README.md"


class TestPickplaceReadmeExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 10494)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "8246de615ba3f31c3da02af8a0d582ae66320ebf4c4a2aa60abc83aa1323102b")

    def test_title_and_ordered_headings(self):
        headings = [ln for ln in self.txt.splitlines()
                    if ln.startswith("#")]
        self.assertEqual(headings, [
            "# Delta Robot — Vision-Guided Pick & Place (Gazebo Harmonic)",
            "## How to run it yourself (Ubuntu 24.04)",
            "### 1. Install Gazebo Harmonic + tools (one time)",
            "### 2. Clone and run",
            "### 3. Change the scene",
            "### Troubleshooting",
            "## Architecture",
            "## Physics — honest split",
            '## Mesh quality (faceted/"high-poly" fix, 2026-12-22)',
            "## Scene",
            "## Files",
            "## Vision calibration (issue #4)",
        ])


if __name__ == "__main__":
    unittest.main()
