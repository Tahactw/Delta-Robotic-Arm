"""Exact static contract test for SPEC.md (#1696, Agent 17).

Bytes/text only. Pins whole source by size + SHA-256 plus lines and
first/last lines so any append, removal, reordering, duplicate, or
same-length alteration fails; restored source passes.
"""
import hashlib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "SPEC.md"
SIZE = 5994
SHA256 = "85c0cd1fde79b19e113c1bf8b3a8c990e542872816495f54e3e02a10c49760f6"
LINES = 54
FIRST = "# SPEC.md — Delta Robot shared specification"
PENULTIMATE = "### 4. Metrics"
LAST = ("- Report Physics-Verified Merges, Core-to-Fallback Ratio, Queue "
        "Depth, First-Pass Yield, Rework Rate, and Blocked Agent Time. "
        "Ticket count alone is not progress.")


class SpecMdExactContractTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = SOURCE.read_bytes()
        cls.lines = cls.raw.decode("utf-8").splitlines()

    def test_exact_size_and_sha256(self):
        self.assertEqual(len(self.raw), SIZE)
        self.assertEqual(hashlib.sha256(self.raw).hexdigest(), SHA256)

    def test_lines_and_edges(self):
        self.assertEqual(len(self.lines), LINES)
        self.assertEqual(self.lines[0], FIRST)
        self.assertEqual(self.lines[-2], PENULTIMATE)
        self.assertEqual(self.lines[-1], LAST)


if __name__ == "__main__":
    unittest.main()
