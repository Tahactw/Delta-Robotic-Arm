"""Static contract: delta_gazebo_seed7.mp4 MP4 box/codec structure (#346).

Stdlib binary box parsing only; reads headers/box sizes, never
decodes frames, no ffmpeg. Container structure only -- this proves
nothing about the physics in the video.
"""
import struct
import unittest
from pathlib import Path

GAZEBO = Path(__file__).resolve().parents[1]
VIDEO = GAZEBO / "results" / "delta_gazebo_seed7.mp4"
CONTAINERS = {b"moov", b"trak", b"mdia", b"minf", b"stbl", b"edts", b"dinf"}


def boxes(data, start, end):
    """Yield (type, box_start, box_size, payload_start) in data[start:end]."""
    pos = start
    while pos + 8 <= end:
        size, typ = struct.unpack(">I4s", data[pos:pos + 8])
        header = 8
        if size == 1:
            if pos + 16 > end:
                raise ValueError(f"truncated largesize box {typ!r}")
            size = struct.unpack(">Q", data[pos + 8:pos + 16])[0]
            header = 16
        elif size == 0:
            size = end - pos
        if size < header or pos + size > end:
            raise ValueError(f"box {typ!r} size {size} out of bounds")
        yield typ, pos, size, pos + header
        pos += size
    if pos != end:
        raise ValueError(f"box walk ended at {pos}, expected {end}")


def find(data, start, end, wanted, found):
    for typ, pos, size, payload in boxes(data, start, end):
        if typ in wanted:
            found.setdefault(typ, []).append((pos, size, payload))
        if typ in CONTAINERS:
            find(data, payload, pos + size, wanted, found)
        elif typ == b"stsd":  # version/flags + entry_count, then entries
            find(data, payload + 8, pos + size, wanted, found)


def duration(data, payload):
    version = data[payload]
    if version == 1:
        timescale, dur = struct.unpack(">IQ", data[payload + 20:payload + 32])
    else:
        timescale, dur = struct.unpack(">II", data[payload + 12:payload + 20])
    return timescale, dur


def errors(data):
    errs = []
    try:
        top = list(boxes(data, 0, len(data)))
    except ValueError as exc:
        return [str(exc)]
    if sum(size for _t, _p, size, _h in top) != len(data):
        errs.append("top-level box sizes do not sum to file size")
    types = [typ for typ, _p, _s, _h in top]
    for required in (b"ftyp", b"moov", b"mdat"):
        if required not in types:
            errs.append(f"top-level {required.decode()} box missing")
    if errs:
        return errs
    ftyp = top[types.index(b"ftyp")]
    brand = data[ftyp[3]:ftyp[3] + 4]
    if len(brand) != 4 or not all(32 <= b < 127 for b in brand):
        errs.append(f"ftyp major brand not printable: {brand!r}")
    moov = top[types.index(b"moov")]
    found = {}
    try:
        find(data, moov[3], moov[1] + moov[2],
             {b"avc1", b"mvhd", b"tkhd"}, found)
    except ValueError as exc:
        return [str(exc)]
    if b"avc1" not in found:
        errs.append("no avc1 sample entry inside moov")
    if b"mvhd" not in found:
        errs.append("no mvhd inside moov")
    else:
        timescale, dur = duration(data, found[b"mvhd"][0][2])
        if timescale <= 0 or dur <= 0:
            errs.append(f"mvhd timescale/duration {timescale}/{dur} not > 0")
    if b"tkhd" not in found:
        errs.append("no tkhd inside moov")
    else:
        for pos, size, _payload in found[b"tkhd"]:
            width, height = struct.unpack(
                ">II", data[pos + size - 8:pos + size])
            width, height = width >> 16, height >> 16  # 16.16 fixed point
            if width <= 0 or height <= 0 or width % 2 or height % 2:
                errs.append(f"tkhd width/height {width}x{height} "
                            "not positive even")
    return errs


class Seed7VideoContract(unittest.TestCase):
    def setUp(self):
        self.data = VIDEO.read_bytes()

    def test_seed7_video_contract(self):
        self.assertEqual(errors(self.data), [])

    def test_mutations_fail(self):
        moov_at = self.data.find(b"moov") - 4
        truncated = bytearray(self.data)
        struct.pack_into(">I", truncated, moov_at, 16)  # moov size shrunk
        self.assertTrue(errors(bytes(truncated)))
        self.assertTrue(errors(self.data.replace(b"avc1", b"xxxx")))
        ftyp_size = struct.unpack(">I", self.data[:4])[0]
        self.assertTrue(errors(self.data[ftyp_size:]))


if __name__ == "__main__":
    unittest.main()
