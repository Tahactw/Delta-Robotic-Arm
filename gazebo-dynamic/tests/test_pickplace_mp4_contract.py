"""Static contract: pickplace/delta_pickplace.mp4 boxes/codec (#605).

Box headers only; the video is never decoded.
"""
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "pickplace" / "delta_pickplace.mp4"
EXPECTED_SIZE = 3753086
EXPECTED_TOP = [("ftyp", 32), ("free", 8), ("mdat", 3740575),
                ("moov", 12471)]


def top_boxes(data):
    boxes = []
    i = 0
    while i + 8 <= len(data):
        size, typ = struct.unpack(">I4s", data[i:i + 8])
        if size == 1:
            size = struct.unpack(">Q", data[i + 8:i + 16])[0]
        elif size == 0:
            size = len(data) - i
        if size < 8 or i + size > len(data):
            break
        boxes.append((typ.decode("latin1"), i, size))
        i += size
    return boxes, i


def find(data, start, end, wanted):
    i = start
    while i + 8 <= end:
        size, typ = struct.unpack(">I4s", data[i:i + 8])
        if size < 8 or i + size > end:
            return None
        if typ.decode("latin1") == wanted:
            return i, size
        i += size
    return None


def check(data, expected_size=EXPECTED_SIZE, expected_top=EXPECTED_TOP):
    errors = []
    if len(data) != expected_size:
        errors.append(f"size {len(data)} != {expected_size}")
    boxes, consumed = top_boxes(data)
    if [(t, s) for t, _, s in boxes] != expected_top:
        errors.append(f"top boxes {[(t, s) for t, _, s in boxes]}")
    if consumed != len(data):
        errors.append(f"boxes consume {consumed} of {len(data)} bytes")
    if not boxes or boxes[0][0] != "ftyp":
        return errors + ["missing ftyp"]
    ftyp = data[8:boxes[0][2]]
    if ftyp[:4] != b"isom" or b"avc1" not in ftyp or b"mp41" not in ftyp:
        errors.append(f"ftyp brands {ftyp!r}")
    moov = next((b for b in boxes if b[0] == "moov"), None)
    if moov is None:
        return errors + ["missing moov"]
    _, moov_off, moov_size = moov
    mvhd = find(data, moov_off + 8, moov_off + moov_size, "mvhd")
    trak = find(data, moov_off + 8, moov_off + moov_size, "trak")
    if mvhd is None or trak is None:
        return errors + ["missing mvhd/trak"]
    off, _ = mvhd
    if data[off + 8] != 0:
        errors.append("mvhd version != 0")
    _, _, timescale, duration = struct.unpack(">IIII", data[off + 12:off + 28])
    if (timescale, duration) != (1000, 32400):
        errors.append(f"mvhd timescale/duration {(timescale, duration)}")
    if timescale and duration / timescale != 32.4:
        errors.append("duration != 32.4s")
    trak_off, trak_size = trak
    tkhd = find(data, trak_off + 8, trak_off + trak_size, "tkhd")
    mdia = find(data, trak_off + 8, trak_off + trak_size, "mdia")
    if tkhd is None or mdia is None:
        return errors + ["missing tkhd/mdia"]
    off, size = tkhd
    width, height = struct.unpack(">II", data[off + size - 8:off + size])
    if (width >> 16, height >> 16) != (1280, 720):
        errors.append(f"tkhd dimensions {(width >> 16, height >> 16)}")
    mdia_off, mdia_size = mdia
    mdhd = find(data, mdia_off + 8, mdia_off + mdia_size, "mdhd")
    hdlr = find(data, mdia_off + 8, mdia_off + mdia_size, "hdlr")
    minf = find(data, mdia_off + 8, mdia_off + mdia_size, "minf")
    if mdhd is None or hdlr is None or minf is None:
        return errors + ["missing mdhd/hdlr/minf"]
    off, _ = mdhd
    _, _, m_scale, m_dur = struct.unpack(">IIII", data[off + 12:off + 28])
    if (m_scale, m_dur) != (15360, 497664):
        errors.append(f"mdhd timescale/duration {(m_scale, m_dur)}")
    off, size = hdlr
    if data[off + 16:off + 20] != b"vide":
        errors.append("hdlr handler != vide")
    minf_off, minf_size = minf
    stbl = find(data, minf_off + 8, minf_off + minf_size, "stbl")
    if stbl is None:
        return errors + ["missing stbl"]
    stbl_off, stbl_size = stbl
    stsd = find(data, stbl_off + 8, stbl_off + stbl_size, "stsd")
    if stsd is None:
        return errors + ["missing stsd"]
    off, size = stsd
    if struct.unpack(">I", data[off + 12:off + 16])[0] != 1:
        errors.append("stsd entry count != 1")
    if data[off + 20:off + 24] != b"avc1":
        errors.append(f"codec tag {data[off + 20:off + 24]!r} != avc1")
    return errors


class TestPickplaceMp4Contract(unittest.TestCase):
    def setUp(self):
        self.data = FILE.read_bytes()

    def test_contract(self):
        self.assertEqual(check(self.data), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.data, expected_size=EXPECTED_SIZE + 1))
        mutated = bytearray(self.data)
        mutated[8:12] = b"xxxx"  # ftyp major brand
        self.assertTrue(check(bytes(mutated)))


if __name__ == "__main__":
    unittest.main()
