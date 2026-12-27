"""Exact static contract for pid_compare.png (Delta #650).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, no sim/decode.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[1] / "results/pid_compare.png"
CHUNKS = [("IHDR", 13), ("tEXt", 57), ("pHYs", 9), ("IDAT", 65536), ("IDAT", 25938), ("IEND", 0)]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 91633, len(b)
    assert hashlib.sha256(b).hexdigest() == "f27f1673f8ef5211b92cac737a875605a8cd48a3bef94d48f2bf0947b9f79d61"
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    assert struct.unpack(">II", b[16:24]) == (1430, 910)
    i, chunks = 8, []
    while i < len(b):
        ln = struct.unpack(">I", b[i:i+4])[0]
        chunks.append((b[i+4:i+8].decode(), ln))
        i += 12 + ln
    assert chunks == CHUNKS, chunks
    assert i == len(b)

if __name__ == "__main__":
    test_contract()
    print("PASS pid_compare png exact contract")
