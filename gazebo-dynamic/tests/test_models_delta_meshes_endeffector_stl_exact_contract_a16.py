"""Exact static contract for models/Delta/meshes/EndEffector.stl (Delta #806).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "models/Delta/meshes/EndEffector.stl"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 512684, len(b)
    assert hashlib.sha256(b).hexdigest() == "af934a1a11002186d4b864912facb0095cda7a25213badec712704fb2379e036"
    assert b[:18] == b"STLB ATF 15.17.0.0"
    n = struct.unpack("<I", b[80:84])[0]
    assert n == 10252, n
    assert 84 + 50 * n == len(b)

if __name__ == "__main__":
    test_contract()
    print("PASS EndEffector.stl exact contract")
