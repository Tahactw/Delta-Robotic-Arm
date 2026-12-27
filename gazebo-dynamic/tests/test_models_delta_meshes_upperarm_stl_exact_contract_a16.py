"""Exact static contract for models/Delta/meshes/Upperarm.stl (Delta #824).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "models/Delta/meshes/Upperarm.stl"
FIRST = "000000bfd7b35dbfcf307d27a8eb48c3bd97a042d2491644ab3741c3afb29742f5bf14442d3b3bc31dc9904257e816449b73"
LAST = "ba99233fcb841bbecc0641bfa84f25c3bf52e8423b6613441a7825c3a717e842265f134497de25c300bde942d33e13449b73"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 123884, len(b)
    assert hashlib.sha256(b).hexdigest() == "7df88c0222daa91e6949f1277834e46e3c51672b834bf11b5d3b32c14218b6a1"
    assert b[:18] == b"STLB ATF 15.17.0.0"
    n = struct.unpack("<I", b[80:84])[0]
    assert n == 2476, n
    assert 84 + 50 * n == len(b)
    assert b[84:134].hex() == FIRST
    assert b[-50:].hex() == LAST

if __name__ == "__main__":
    test_contract()
    print("PASS Upperarm.stl exact contract")
