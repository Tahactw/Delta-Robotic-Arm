"""Exact static contract for models/Delta/meshes/DummyLink.stl (#808).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes read only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "models" / "Delta" / "meshes" / "DummyLink.stl"


class TestDummyLinkStlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 443584)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "479ac7977933c0f6df24558dc5c0ab4f76d19c8458bbc09f6076479b1b21675b")

    def test_structured_pins(self):
        self.assertTrue(self.data[:18].startswith(b"STLB ATF 15.17.0.0"))
        triangles = struct.unpack("<I", self.data[80:84])[0]
        self.assertEqual(triangles, 8870)
        self.assertEqual(84 + 50 * triangles, len(self.data))


if __name__ == "__main__":
    unittest.main()
