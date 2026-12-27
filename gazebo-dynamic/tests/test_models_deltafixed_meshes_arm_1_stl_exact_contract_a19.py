"""Exact static contract for models/DeltaFixed/meshes/arm_1.stl (#830).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes read only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "DeltaFixed" / "meshes" / "arm_1.stl"


class TestArm1StlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 778684)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "b964c28ccab64c3158f923dd6df86d4171cd6dd87b9ff3eb882210477ff455cf")

    def test_structured_pins(self):
        self.assertEqual(self.data[:80], b"\x00" * 80)
        triangles = struct.unpack("<I", self.data[80:84])[0]
        self.assertEqual(triangles, 15572)
        self.assertEqual(84 + 50 * triangles, len(self.data))


if __name__ == "__main__":
    unittest.main()
