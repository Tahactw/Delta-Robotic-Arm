"""Exact static contract for models/DeltaFixed/meshes/rod_2_1.stl (Delta #852).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import hashlib, pathlib, struct

SRC = pathlib.Path(__file__).resolve().parents[2] / "models/DeltaFixed/meshes/rod_2_1.stl"
FIRST = "b13b703f5222a6be302af3bd5b011ec05f5be5c0892a57c1c3a32dc0f05e01c1dae74dc1bd079ec29f3e0cc3e0c07ec30000"
LAST = "4983d8be26813bbfb698083f69321ec169c7e7bfe61da3c1a1a01dc1869c99bf562f9cc12f2c23c16e72e6bf65f9a4c10000"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 155684, len(b)
    assert hashlib.sha256(b).hexdigest() == "f86b150aa18b22e8f900c666d22e4d88a43eb1ba870c4e159f0c2891a43b6bac"
    assert b[:80] == b"\x00" * 80
    n = struct.unpack("<I", b[80:84])[0]
    assert n == 3112, n
    assert 84 + 50 * n == len(b)
    assert b[84:134].hex() == FIRST
    assert b[-50:].hex() == LAST

if __name__ == "__main__":
    test_contract()
    print("PASS rod_2_1.stl exact contract")
