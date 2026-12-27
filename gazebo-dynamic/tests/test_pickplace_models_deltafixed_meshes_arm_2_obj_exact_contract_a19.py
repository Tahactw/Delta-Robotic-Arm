"""Exact static contract for pickplace arm_2.obj (#963).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes/text read only, no simulation.
"""
import hashlib
import pathlib
import unittest
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "models" / "DeltaFixed" / "meshes" / "arm_2.obj"


class TestArm2ObjExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 3830302)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "adcd20519baedc1d63519d8827608d87ed942d068103aa88cd880b64092b3113")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 119149)
        self.assertTrue(self.lines[0].startswith("# Delta Robot link mesh"))
        self.assertEqual(
            self.lines[-1], "f 23301//23301 23336//23336 23374//23374")
        counts = Counter(
            line.split()[0] if line.split() else "" for line in self.lines)
        self.assertEqual((counts["v"], counts["vn"], counts["f"]),
                         (36828, 36828, 45492))


if __name__ == "__main__":
    unittest.main()
