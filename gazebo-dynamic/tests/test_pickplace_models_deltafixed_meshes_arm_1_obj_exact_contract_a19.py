"""Exact static contract for pickplace arm_1.obj (#920).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes/text read only, no simulation.
"""
import hashlib
import pathlib
import unittest
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "models" / "DeltaFixed" / "meshes" / "arm_1.obj"


class TestArm1ObjExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 3807946)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "7399cd31ad24bc6064d2bd0c592646de3c8e7553d95993fb579d13b104023706")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 119157)
        self.assertTrue(self.lines[0].startswith("# Delta Robot link mesh"))
        self.assertEqual(
            self.lines[-1], "f 34319//34319 34329//34329 34306//34306")
        counts = Counter(
            line.split()[0] if line.split() else "" for line in self.lines)
        self.assertEqual((counts["v"], counts["vn"], counts["f"]),
                         (36830, 36830, 45496))


if __name__ == "__main__":
    unittest.main()
