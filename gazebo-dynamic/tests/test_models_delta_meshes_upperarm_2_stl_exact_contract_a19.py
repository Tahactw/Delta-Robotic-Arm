"""Exact static contract for models/Delta/meshes/Upperarm-2.stl (#826).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes read only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "Delta" / "meshes" / "Upperarm-2.stl"


class TestUpperarm2StlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 123884)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "4d110b94a4c4a6d82ce0a3f85598cd4aaa59eb28bfb0bf4dddd7ba790c99abd7")

    def test_structured_pins(self):
        self.assertTrue(self.data[:18].startswith(b"STLB ATF 15.17.0.0"))
        triangles = struct.unpack("<I", self.data[80:84])[0]
        self.assertEqual(triangles, 2476)
        self.assertEqual(84 + 50 * triangles, len(self.data))


if __name__ == "__main__":
    unittest.main()
