"""Exact static contract for octave-pid-a/graphs-A3/response.png (#1027).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes read only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-a" / "graphs-A3" / "response.png"


class TestResponsePngExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 161663)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "58afa71dbb7a3d7af5a43e98b3cde68f5ac066f2cfb793d87e10800d473c347f")

    def test_structured_pins(self):
        self.assertEqual(self.data[:8], bytes.fromhex("89504e470d0a1a0a"))
        self.assertEqual(struct.unpack(">IIBBBBB", self.data[16:29]),
                         (3000, 1875, 8, 6, 0, 0, 0))
        chunks = []
        offset = 8
        while offset < len(self.data):
            length = struct.unpack(">I", self.data[offset:offset + 4])[0]
            kind = self.data[offset + 4:offset + 8].decode("ascii")
            chunks.append((kind, length))
            offset += 12 + length
        self.assertEqual(chunks, [
            ("IHDR", 13), ("tEXt", 57), ("pHYs", 9), ("IDAT", 65536),
            ("IDAT", 65536), ("IDAT", 30420), ("IEND", 0)])


if __name__ == "__main__":
    unittest.main()
