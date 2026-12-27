"""Exact static contract for models/DeltaFixed/meshes/rod_2_2.stl (#854).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes read only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "DeltaFixed" / "meshes" / "rod_2_2.stl"


class TestRod22StlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 155684)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "6e74c9b04a051512c7a952318056315c8154ea81f77d24ad170e36eb648af84b")

    def test_structured_pins(self):
        self.assertEqual(self.data[:80], b"\x00" * 80)
        triangles = struct.unpack("<I", self.data[80:84])[0]
        self.assertEqual(triangles, 3112)
        self.assertEqual(84 + 50 * triangles, len(self.data))


if __name__ == "__main__":
    unittest.main()
