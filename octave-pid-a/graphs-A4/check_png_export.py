#!/usr/bin/env python3
"""Validate Octave PNG exports against the Team A formatting standard.

Stdlib only. Checks: PNG signature, dimensions >= 1600x1000, pHYs DPI
>= 200 (300 target; Octave -r300 writes ~300), file size >= 10 KiB
(non-blank proxy). Visual checks (labels/legend/clipping) stay human;
see README-A4.md checklist.

Usage: check_png_export.py file.png [file2.png ...]  (exit 1 on failure)
       check_png_export.py --self-test
"""
import struct
import sys
import zlib
from pathlib import Path

MIN_W, MIN_H, MIN_DPI, MIN_BYTES = 1600, 1000, 200, 10 * 1024


def png_info(data: bytes):
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG")
    pos, width, height, dpi = 8, None, None, None
    while pos + 8 <= len(data):
        (length,) = struct.unpack(">I", data[pos:pos + 4])
        ctype = data[pos + 4:pos + 8]
        chunk = data[pos + 8:pos + 8 + length]
        if ctype == b"IHDR":
            width, height = struct.unpack(">II", chunk[:8])
        elif ctype == b"pHYs" and len(chunk) >= 9:
            ppux, _ppuy, unit = struct.unpack(">IIB", chunk[:9])
            if unit == 1:  # pixels per metre
                dpi = ppux * 0.0254
        pos += 12 + length
        if ctype == b"IEND":
            break
    return width, height, dpi


def check(path: Path):
    data = path.read_bytes()
    width, height, dpi = png_info(data)
    problems = []
    if width is None or width < MIN_W or height < MIN_H:
        problems.append(f"dimensions {width}x{height} < {MIN_W}x{MIN_H}")
    if dpi is None:
        problems.append("no pHYs DPI metadata (export with -r300)")
    elif dpi < MIN_DPI:
        problems.append(f"DPI {dpi:.0f} < {MIN_DPI}")
    if len(data) < MIN_BYTES:
        problems.append(f"size {len(data)} B < {MIN_BYTES} B (blank?)")
    return problems


def _synthetic_png(width, height, dpi):
    def chunk(ctype, payload):
        return (struct.pack(">I", len(payload)) + ctype + payload
                + struct.pack(">I", zlib.crc32(ctype + payload) & 0xFFFFFFFF))
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    ppm = int(dpi / 0.0254)
    phys = struct.pack(">IIB", ppm, ppm, 1)
    raw = b"".join(b"\x00" + bytes([x % 251, 128, 200]) * width
                   for x in range(height))
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr)
            + chunk(b"pHYs", phys)
            + chunk(b"IDAT", zlib.compress(raw, 9))
            + chunk(b"IEND", b""))


def self_test():
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        good = Path(tmp) / "good.png"
        good.write_bytes(_synthetic_png(3000, 1875, 300))
        assert check(good) == [], check(good)
        small = Path(tmp) / "small.png"
        small.write_bytes(_synthetic_png(800, 500, 96))
        assert len(check(small)) == 3, check(small)
    print("self-test PASS")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    elif len(sys.argv) > 1:
        failed = False
        for name in sys.argv[1:]:
            problems = check(Path(name))
            print(f"{name}: {'FAIL ' + '; '.join(problems) if problems else 'PASS'}")
            failed = failed or bool(problems)
        sys.exit(1 if failed else 0)
    else:
        print(__doc__)
        sys.exit(2)
