"""Exact static contract test for rod_3_1.obj (Issue #902, Agent 17).

Reads the source as bytes/text only. Never executes/loads it, no
simulation. Pins whole source by size + SHA-256 plus structured
line/record counts and first/last lines, so any append, removal,
reordering, duplicate, or same-length alteration fails.
"""
import hashlib
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "pickplace/models/DeltaFixed/meshes/rod_3_1.obj"

SIZE = 671140
SHA256 = "a03fc62a36c3c597dbe997d5ae9dd1d410013dc9cc75dd18f7fa76cb178df08f"
LINES = 21993
RECORDS = {"#": 1, "v": 6264, "vn": 6264, "f": 9464}
FIRST = ("# Delta Robot link mesh, STEP per-component tessellation "
         "(fine 0.6mm/0.25rad), smooth normals crease 45deg")
SECOND = "v -7.2117 -0.8101 -0.5507"
PENULTIMATE = "f 1074//1074 920//920 1091//1091"
LAST = "f 1074//1074 1056//1056 1027//1027"


class Rod31ObjExactContractTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = SOURCE.read_bytes()
        cls.lines = cls.raw.decode("utf-8").splitlines()

    def test_exact_size_and_sha256(self):
        self.assertEqual(len(self.raw), SIZE)
        self.assertEqual(hashlib.sha256(self.raw).hexdigest(), SHA256)

    def test_line_and_record_counts(self):
        self.assertEqual(len(self.lines), LINES)
        counts = Counter(
            line.split()[0] if line.split() else "" for line in self.lines)
        self.assertEqual(dict(counts), RECORDS)

    def test_first_and_last_lines(self):
        self.assertEqual(self.lines[0], FIRST)
        self.assertEqual(self.lines[1], SECOND)
        self.assertEqual(self.lines[-2], PENULTIMATE)
        self.assertEqual(self.lines[-1], LAST)


if __name__ == "__main__":
    unittest.main()
