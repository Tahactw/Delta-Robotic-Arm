"""Static contract: octave-pid-b graphs-A17 PNG set headers (#581)."""
import struct
import unittest
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "octave-pid-b" / "graphs-A17"
EXPECT = {
    "bench_01_overshoot_pct.png": 12377,
    "bench_02_settling_time_s.png": 13758,
    "bench_03_steady-state_error_mrad.png": 16585,
    "bench_04_rms_error_mrad.png": 13064,
    "bench_05_rms_torque_nm.png": 14979,
}


def png_errors(data, size):
    errors = []
    if len(data) != size:
        errors.append(f"size {len(data)} != {size}")
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return errors + ["signature"]
    if data[12:16] != b"IHDR":
        errors.append("first chunk not IHDR")
    if struct.unpack(">I", data[8:12])[0] != 13:
        errors.append("IHDR length != 13")
    width, height, depth, colour = struct.unpack(">IIBB", data[16:26])
    if (width, height, depth, colour) != (418, 314, 8, 2):
        errors.append(f"IHDR {width}x{height} d{depth} c{colour}")
    crc_stored = struct.unpack(">I", data[29:33])[0]
    if zlib.crc32(data[12:29]) & 0xFFFFFFFF != crc_stored:
        errors.append("IHDR CRC")
    if b"IEND" not in data[-12:]:
        errors.append("IEND missing")
    return errors


class TestGraphsA17PngContract(unittest.TestCase):
    def test_contract(self):
        names = {p.name for p in DIR.glob("*.png")}
        self.assertEqual(names, set(EXPECT))
        for name, size in EXPECT.items():
            with self.subTest(name=name):
                self.assertEqual(png_errors((DIR / name).read_bytes(), size), [])

    def test_mutation_fails(self):
        data = bytearray((DIR / "bench_01_overshoot_pct.png").read_bytes())
        data[19] ^= 0xFF
        self.assertTrue(png_errors(bytes(data), EXPECT["bench_01_overshoot_pct.png"]))


if __name__ == "__main__":
    unittest.main()
