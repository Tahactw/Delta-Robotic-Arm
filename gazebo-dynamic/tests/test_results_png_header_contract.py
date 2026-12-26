"""Static contract: results PNG headers (#490). No decode/render."""
import binascii
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "gazebo-dynamic" / "results"
DIMS = {"final_frame.png": (1280, 720), "pid_compare.png": (1430, 910)}


def check(data, want_dims):
    errors = []
    if not data or data[:8] != b"\x89PNG\r\n\x1a\n":
        return ["PNG signature missing / LFS pointer"]
    chunks, off = [], 8
    while off + 8 <= len(data):
        ln, typ = struct.unpack(">I4s", data[off:off + 8])
        if off + 12 + ln > len(data):
            return ["chunk length overruns file"]
        crc = struct.unpack(">I", data[off + 8 + ln:off + 12 + ln])[0]
        if binascii.crc32(data[off + 4:off + 8 + ln]) & 0xFFFFFFFF != crc:
            errors.append(f"{typ} CRC invalid")
        chunks.append((typ.decode(), data[off + 8:off + 8 + ln]))
        off += 12 + ln
    if off != len(data):
        errors.append("trailing bytes after chunk walk")
    if not chunks or chunks[0][0] != "IHDR":
        errors.append("first chunk not IHDR")
    else:
        w, h, depth, colour, comp, filt, inter = struct.unpack(
            ">IIBBBBB", chunks[0][1][:13])
        if (w, h) != want_dims:
            errors.append(f"dims {w}x{h} != {want_dims}")
        if depth not in (8, 16) or colour not in (0, 2, 3, 4, 6) \
                or comp != 0 or filt != 0 or inter not in (0, 1):
            errors.append("IHDR depth/colour/compression/filter/interlace invalid")
    if not any(t == "IDAT" for t, _ in chunks):
        errors.append("IDAT missing")
    if not chunks or chunks[-1][0] != "IEND":
        errors.append("file does not end with IEND")
    return errors


class TestResultsPngHeaderContract(unittest.TestCase):
    def test_contract(self):
        for name, dims in DIMS.items():
            with self.subTest(name=name):
                self.assertEqual(check((RESULTS / name).read_bytes(), dims), [])

    def test_mutations_fail(self):
        data = bytearray((RESULTS / "final_frame.png").read_bytes())
        data[19] ^= 0xFF  # IHDR width byte
        self.assertTrue(check(bytes(data), DIMS["final_frame.png"]))
        self.assertTrue(check(bytes(data[:-12]), DIMS["final_frame.png"]))


if __name__ == "__main__":
    unittest.main()
