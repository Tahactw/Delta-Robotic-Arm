"""Exact static contract for bench_01_overshoot_pct.png (#613).

Exact whole-file pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static bytes only, no simulation.
"""
import hashlib
import pathlib
import struct
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "octave-pid-b" / "graphs-A17" / "bench_01_overshoot_pct.png"


class TestBench01OvershootPngExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 12377)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "0d8b524009885e43cbefb769d1feede6a06bb02cee57ce11bea03108866935ab")

    def test_png_ihdr(self):
        self.assertEqual(self.data[:8], b"\x89PNG\r\n\x1a\n")
        self.assertEqual(self.data[12:16], b"IHDR")
        width, height, bit_depth, colour_type = struct.unpack(
            ">IIBB", self.data[16:26])
        self.assertEqual((width, height, bit_depth, colour_type),
                         (418, 314, 8, 2))


if __name__ == "__main__":
    unittest.main()
