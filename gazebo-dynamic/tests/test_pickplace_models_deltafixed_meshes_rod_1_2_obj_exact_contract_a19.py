"""Exact static contract for pickplace rod_1_2.obj (#892).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes/text read only, no simulation.
"""
import hashlib
import pathlib
import unittest
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "models" / "DeltaFixed" / "meshes" / "rod_1_2.obj"


class TestRod12ObjExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 676069)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "19e55dffccbdc6e116579802d4b57b5500dcbf655f886e2f72726c2615f0c199")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 21993)
        self.assertTrue(self.lines[0].startswith("# Delta Robot link mesh"))
        self.assertEqual(self.lines[-1], "f 3394//3394 3408//3408 3457//3457")
        counts = Counter(
            line.split()[0] if line.split() else "" for line in self.lines)
        self.assertEqual(counts["v"], 6264)
        self.assertEqual(counts["vn"], 6264)
        self.assertEqual(counts["f"], 9464)


if __name__ == "__main__":
    unittest.main()
