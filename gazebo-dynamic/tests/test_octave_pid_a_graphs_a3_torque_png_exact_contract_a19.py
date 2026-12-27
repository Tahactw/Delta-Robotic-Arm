"""Exact static contract for octave-pid-a/graphs-A3/torque.png (#1109).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Bytes read only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-a" / "graphs-A3" / "torque.png"


class TestTorquePngExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 126958)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "dd6f971c92e076978fbee4cbf82b66cfe71e240842ae7f06bb397d54b5d5f4b9")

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
            ("IDAT", 61263), ("IEND", 0)])


if __name__ == "__main__":
    unittest.main()
