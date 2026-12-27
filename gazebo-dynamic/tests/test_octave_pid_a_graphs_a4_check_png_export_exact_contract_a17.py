"""Exact static contract test for check_png_export.py (#1111, Agent 17).

Bytes/text only; never executes/imports the source. Pins whole source
by size + SHA-256 plus lines and first/last lines so any append,
removal, reordering, duplicate, or same-length alteration fails.
"""
import hashlib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "octave-pid-a/graphs-A4/check_png_export.py"
SIZE = 3309
SHA256 = "d19429c0f3f9afb7e285c2104cbbcfc02ca4912d570bf0b05cf31506f773b2f1"
LINES = 94
FIRST = "#!/usr/bin/env python3"
SECOND = '"""Validate Octave PNG exports against the Team A formatting standard.'
PENULTIMATE = "        print(__doc__)"
LAST = "        sys.exit(2)"


class CheckPngExportExactContractTest(unittest.TestCase):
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
        self.assertEqual(self.lines[1], SECOND)
        self.assertEqual(self.lines[-2], PENULTIMATE)
        self.assertEqual(self.lines[-1], LAST)


if __name__ == "__main__":
    unittest.main()
