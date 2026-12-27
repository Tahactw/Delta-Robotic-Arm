"""Exact static contract for delta_gazebo_seed7.mp4 (Delta #654).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, no sim/decode.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[1] / "results/delta_gazebo_seed7.mp4"
BOXES = [("ftyp", 32), ("moov", 12688), ("free", 8), ("mdat", 1669430)]
FTYP = b"isom\x00\x00\x02\x00isomiso2avc1mp41"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 1682158, len(b)
    assert hashlib.sha256(b).hexdigest() == "30e341e4fc9fbae32bdd31b21ca7553588e002744daec58ed32c01ad8b161758"
    assert b[8:32] == FTYP
    i, boxes = 0, []
    while i < len(b):
        ln = struct.unpack(">I", b[i:i+4])[0]
        boxes.append((b[i+4:i+8].decode(), ln))
        i += ln
    assert boxes == BOXES, boxes
    assert i == len(b) == sum(ln for _, ln in BOXES)

if __name__ == "__main__":
    test_contract()
    print("PASS seed7 mp4 exact contract")
