"""Exact static contract for models/DeltaFixed/meshes/effector.stl (#846).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes read only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "DeltaFixed" / "meshes" / "effector.stl"


class TestEffectorStlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 738984)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "270659ffaed63a872cb1bba5a15ad9634062d414a815bcf13b216a2b2017f3af")

    def test_structured_pins(self):
        self.assertEqual(self.data[:80], b"\x00" * 80)
        triangles = struct.unpack("<I", self.data[80:84])[0]
        self.assertEqual(triangles, 14778)
        self.assertEqual(84 + 50 * triangles, len(self.data))


if __name__ == "__main__":
    unittest.main()
