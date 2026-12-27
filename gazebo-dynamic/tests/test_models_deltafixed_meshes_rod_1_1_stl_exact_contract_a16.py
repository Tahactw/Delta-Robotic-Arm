"""Exact static contract for models/DeltaFixed/meshes/rod_1_1.stl (Delta #848).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "models/DeltaFixed/meshes/rod_1_1.stl"
FIRST = "070e40bfb58326bf202af3bdde96aac035a6b240892a57c1f120c0c08d1cc840dae74dc1ae9ca4c294690a43e0c07ec30000"
LAST = "8c82d8be5f813b3fb498083f701b4140d6431541e61da3c1d7d06140e7e20f41562f9cc1a1a24b40a47d194165f9a4c10000"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 155684, len(b)
    assert hashlib.sha256(b).hexdigest() == "bb5d87b164c33bece1bb0406513f1c510e9cb4c27fe048eac245714a5206a2cb"
    assert b[:80] == b"\x00" * 80
    n = struct.unpack("<I", b[80:84])[0]
    assert n == 3112, n
    assert 84 + 50 * n == len(b)
    assert b[84:134].hex() == FIRST
    assert b[-50:].hex() == LAST

if __name__ == "__main__":
    test_contract()
    print("PASS rod_1_1.stl exact contract")
