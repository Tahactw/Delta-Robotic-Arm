"""Exact static contract for octave-pid-a/graphs-A3/error.png (Delta #1108).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "octave-pid-a/graphs-A3/error.png"
CHUNKS = [("IHDR", 13), ("tEXt", 57), ("pHYs", 9), ("IDAT", 65536), ("IDAT", 65536), ("IDAT", 23368), ("IEND", 0)]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 154611, len(b)
    assert hashlib.sha256(b).hexdigest() == "45e5499e425a2e5cfbfdf8b3d9f3cf74e675d8f5c537ef7c82e97b2067c97a9f"
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    assert struct.unpack(">IIBBBBB", b[16:29]) == (3000, 1875, 8, 6, 0, 0, 0)
    chunks, i = [], 8
    while i < len(b):
        ln = struct.unpack(">I", b[i:i+4])[0]
        chunks.append((b[i+4:i+8].decode(), ln))
        i += 12 + ln
    assert i == len(b)
    assert chunks == CHUNKS, chunks

if __name__ == "__main__":
    test_contract()
    print("PASS error.png exact contract")
