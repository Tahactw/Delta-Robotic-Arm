"""Static contract: seed7 MP4 container structure, no decoding (#346)."""
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VIDEO = ROOT / "gazebo-dynamic" / "results" / "delta_gazebo_seed7.mp4"


def top_boxes(data):
    boxes, off = [], 0
    while off + 8 <= len(data):
        size, kind = struct.unpack(">I4s", data[off:off + 8])
        header = 8
        if size == 1:
            size = struct.unpack(">Q", data[off + 8:off + 16])[0]
            header = 16
        elif size == 0:
            size = len(data) - off
        if size < header or off + size > len(data):
            return None
        boxes.append((kind.decode("latin1"), off, size))
        off += size
    return boxes if off == len(data) else None


def find(data, kind, start, end):
    off = start
    while off + 8 <= end:
        size, k = struct.unpack(">I4s", data[off:off + 8])
        if size < 8 or off + size > end:
            return None
        if k == kind:
            return off, size
        off += size
    return None


def check(data):
    errors = []
    boxes = top_boxes(data)
    if boxes is None:
        return ["top-level boxes do not sum to file size"]
    kinds = {k: (o, s) for k, o, s in boxes}
    for need in ["ftyp", "moov", "mdat"]:
        if need not in kinds:
            errors.append(f"{need} missing")
    if errors:
        return errors
    brand = data[kinds["ftyp"][0] + 8:kinds["ftyp"][0] + 12]
    if not all(32 <= b < 127 for b in brand):
        errors.append("ftyp major brand not printable")
    moov_off, moov_size = kinds["moov"]
    moov = data[moov_off:moov_off + moov_size]
    if b"avc1" not in moov:
        errors.append("avc1 sample entry missing in moov")
    mvhd = find(data, b"mvhd", moov_off + 8, moov_off + moov_size)
    if not mvhd:
        errors.append("mvhd missing")
    else:
        off = mvhd[0] + 8
        version = data[off]
        if version == 1:
            timescale, duration = struct.unpack(">IQ", data[off + 20:off + 32])
        else:
            timescale, duration = struct.unpack(">II", data[off + 12:off + 20])
        if timescale == 0 or duration == 0:
            errors.append("movie duration not > 0")
    tkhd = find(data, b"trak", moov_off + 8, moov_off + moov_size)
    if not tkhd:
        errors.append("trak missing")
    else:
        inner = find(data, b"tkhd", tkhd[0] + 8, tkhd[0] + tkhd[1])
        if not inner:
            errors.append("tkhd missing")
        else:
            w, h = struct.unpack(">II", data[inner[0] + inner[1] - 8:inner[0] + inner[1]])
            w, h = w >> 16, h >> 16
            if w <= 0 or h <= 0 or w % 2 or h % 2:
                errors.append(f"track dims {w}x{h} not positive even")
    return errors


class TestSeed7VideoContract(unittest.TestCase):
    def setUp(self):
        self.data = VIDEO.read_bytes()

    def test_contract(self):
        self.assertEqual(check(self.data), [])

    def test_mutations_fail(self):
        boxes = dict((k, (o, s)) for k, o, s in top_boxes(self.data))
        off, _ = boxes["moov"]
        truncated = bytearray(self.data)
        struct.pack_into(">I", truncated, off, 16)
        self.assertTrue(check(bytes(truncated)))
        self.assertTrue(check(self.data.replace(b"avc1", b"xxxx")))
        foff, fsize = boxes["ftyp"]
        self.assertTrue(check(self.data[:foff] + self.data[foff + fsize:]))


if __name__ == "__main__":
    unittest.main()
