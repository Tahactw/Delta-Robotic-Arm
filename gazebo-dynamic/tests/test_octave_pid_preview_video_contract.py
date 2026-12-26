"""Static contract: pid_pd_preview.mp4 container (#470). No decoding."""
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VIDEO = ROOT / "octave-pid-a" / "graphs-A3" / "pid_pd_preview.mp4"


def check(data):
    errors = []
    boxes, off = [], 0
    while off + 8 <= len(data):
        size, kind = struct.unpack(">I4s", data[off:off + 8])
        if size < 8 or off + size > len(data):
            return ["top-level box walk overruns file"]
        boxes.append((kind.decode("latin1"), off, size))
        off += size
    if off != len(data):
        errors.append("box walk does not exactly consume file")
    kinds = {k: (o, s) for k, o, s in boxes}
    if "ftyp" not in kinds or "moov" not in kinds:
        return errors + ["ftyp/moov missing"]
    fo, fs = kinds["ftyp"]
    brands = [data[fo + 8 + 4 * i:fo + 12 + 4 * i] for i in range((fs - 8) // 4)]
    if brands != [b"isom", b"\x00\x00\x02\x00", b"isom", b"iso2", b"avc1", b"mp41"]:
        errors.append(f"ftyp brands {brands}")
    mo, ms = kinds["moov"]
    moov = data[mo:mo + ms]
    if moov.count(b"trak") != 1:
        errors.append("not exactly one track")
    j = moov.find(b"avc1")
    if j < 0:
        errors.append("avc1 sample entry missing")
    else:
        w, h = struct.unpack(">HH", moov[j + 28:j + 32])
        if (w, h) != (1600, 1000):
            errors.append(f"avc1 dims {w}x{h} != 1600x1000")
    for tag, want in [(b"mvhd", (1000, 15000)), (b"mdhd", (15360, 230400))]:
        i = moov.find(tag)
        if i < 0:
            errors.append(f"{tag} missing")
            continue
        ts, dur = struct.unpack(">II", moov[i + 16:i + 24])
        if (ts, dur) != want or abs(dur / ts - 15.0) > 0.01:
            errors.append(f"{tag} timescale/duration {ts}/{dur} != {want}")
    return errors


class TestOctavePidPreviewVideoContract(unittest.TestCase):
    def setUp(self):
        self.data = VIDEO.read_bytes()

    def test_contract(self):
        self.assertEqual(check(self.data), [])

    def test_mutations_fail(self):
        moov = self.data.find(b"moov")
        self.assertTrue(check(self.data[:moov + 100]))
        bad = bytearray(self.data)
        j = self.data.find(b"avc1", moov)
        bad[j:j + 4] = b"xxxx"
        self.assertTrue(check(bytes(bad)))


if __name__ == "__main__":
    unittest.main()
