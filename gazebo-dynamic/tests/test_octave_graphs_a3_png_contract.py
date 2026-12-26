"""Static contract: graphs-A3 PNG trio headers (#471). No decode."""
import binascii
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
A3 = ROOT / "octave-pid-a" / "graphs-A3"
FILES = ["error.png", "response.png", "torque.png"]


def check(data):
    errors = []
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return ["PNG signature missing"]
    chunks, off = [], 8
    while off + 8 <= len(data):
        ln, typ = struct.unpack(">I4s", data[off:off + 8])
        if off + 12 + ln > len(data):
            return ["chunk walk overruns file"]
        crc = struct.unpack(">I", data[off + 8 + ln:off + 12 + ln])[0]
        if binascii.crc32(data[off + 4:off + 8 + ln]) & 0xFFFFFFFF != crc:
            errors.append(f"{typ} CRC invalid")
        chunks.append((typ.decode(), data[off + 8:off + 8 + ln]))
        off += 12 + ln
    if off != len(data):
        errors.append("chunk walk does not exactly consume file")
    if not chunks or chunks[0][0] != "IHDR" or len(chunks[0][1]) != 13:
        errors.append("first chunk not IHDR/13")
    else:
        w, h, depth, colour = struct.unpack(">IIBB", chunks[0][1][:10])
        if (w, h, depth, colour) != (3000, 1875, 8, 6):
            errors.append(f"IHDR {w}x{h} depth {depth} colour {colour}")
    if not chunks or chunks[-1][0] != "IEND":
        errors.append("terminating IEND missing")
    phys = [c for t, c in chunks if t == "pHYs"]
    if len(phys) != 1:
        errors.append("pHYs missing/not unique")
    else:
        ppux, ppuy, unit = struct.unpack(">IIB", phys[0])
        if (ppux, ppuy, unit) != (11811, 11811, 1):
            errors.append(f"pHYs {ppux}x{ppuy} unit {unit} != 300 dpi")
    return errors


class TestOctaveGraphsA3PngContract(unittest.TestCase):
    def test_contract(self):
        for name in FILES:
            with self.subTest(name=name):
                self.assertEqual(check((A3 / name).read_bytes()), [])

    def test_mutations_fail(self):
        data = bytearray((A3 / "response.png").read_bytes())
        data[29] ^= 0xFF  # IHDR CRC byte
        self.assertTrue(check(bytes(data)))
        self.assertTrue(check(bytes(data[:-12])))  # drop IEND


if __name__ == "__main__":
    unittest.main()
