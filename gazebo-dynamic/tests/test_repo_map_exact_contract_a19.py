"""Exact static contract for root REPO_MAP.md (#514).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/rewording fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "REPO_MAP.md"


class TestRepoMapExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 5208)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "4dec33779f3b4b07a6d09f388f3c4540e71365c8cacffc9b454dba0956476e35")

    def test_title_refresh_headings(self):
        self.assertTrue(self.txt.startswith("# REPO_MAP.md\n"))
        self.assertIn(
            "Refreshed by Agent 2 (A2) 2026-12-26 against main cd37d04 (#167).",
            self.txt)
        headings = [ln for ln in self.txt.splitlines()
                    if ln.startswith("## ")]
        self.assertEqual(headings, ["## Top-level areas", "## Key files"])

    def test_top_level_counts(self):
        counts = re.findall(r"^- `([^`]+)` — (\d+) tracked paths$",
                            self.txt, re.M)
        self.assertEqual(counts, [
            ("(root)", "6"), (".github/", "5"), ("cad/", "1"),
            ("gazebo-dynamic/", "86"), ("models/", "22"),
            ("octave-pid-a/", "10"), ("octave-pid-b/", "4"),
            ("pickplace/", "33"), ("ros2/", "14"), ("scripts/", "7"),
            ("worlds/", "1"),
        ])


if __name__ == "__main__":
    unittest.main()
