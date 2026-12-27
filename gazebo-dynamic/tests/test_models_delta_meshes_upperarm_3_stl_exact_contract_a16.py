"""Exact static contract for models/Delta/meshes/Upperarm-3.stl (Delta #828).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "models/Delta/meshes/Upperarm-3.stl"
FIRST = "000080bf0bd3bfa8a22853286e6b8941e7b750c3c71314446e6b89412aa651c3562f14446e6b8941c49f50c3894514449b73"
LAST = "a25aa530c7841ebefce97c3f88afafbfb732c0c299821a44ab83833fc2e442c3dba31644ab83833fb732c0c299821a449b73"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 137284, len(b)
    assert hashlib.sha256(b).hexdigest() == "47f90d5b8534a39431d045b2b1fc173fb93b81005571dfd7f26c81670a10cb82"
    assert b[:18] == b"STLB ATF 15.17.0.0"
    n = struct.unpack("<I", b[80:84])[0]
    assert n == 2744, n
    assert 84 + 50 * n == len(b)
    assert b[84:134].hex() == FIRST
    assert b[-50:].hex() == LAST

if __name__ == "__main__":
    test_contract()
    print("PASS Upperarm-3.stl exact contract")
