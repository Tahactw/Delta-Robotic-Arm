"""Static contract: pickplace still PNG trio headers (#582)."""
import struct
import unittest
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EXPECT = {
    "pickplace/delta_pickplace_still_1.png": 412593,
    "pickplace/delta_pickplace_still_2.png": 408882,
    "pickplace/delta_pickplace_still_3.png": 374172,
}


def png_errors(data, size):
    errors = []
    if len(data) != size:
        errors.append(f"size {len(data)} != {size}")
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return errors + ["signature"]
    width, height, depth, colour = struct.unpack(">IIBB", data[16:26])
    if (width, height, depth, colour) != (1280, 720, 8, 2):
        errors.append(f"IHDR {width}x{height} d{depth} c{colour}")
    if zlib.crc32(data[12:29]) & 0xFFFFFFFF != struct.unpack(">I", data[29:33])[0]:
        errors.append("IHDR CRC")
    if b"IEND" not in data[-12:]:
        errors.append("IEND missing")
    return errors


class TestPickplaceStillsPngContract(unittest.TestCase):
    def test_contract(self):
        for rel, size in EXPECT.items():
            with self.subTest(rel=rel):
                self.assertEqual(png_errors((ROOT / rel).read_bytes(), size), [])

    def test_mutation_fails(self):
        data = bytearray((ROOT / "pickplace/delta_pickplace_still_1.png").read_bytes())
        data[20] ^= 0xFF
        self.assertTrue(png_errors(
            bytes(data), EXPECT["pickplace/delta_pickplace_still_1.png"]))


if __name__ == "__main__":
    unittest.main()
