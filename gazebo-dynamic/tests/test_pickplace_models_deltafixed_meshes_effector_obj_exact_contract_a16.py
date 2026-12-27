"""Exact static contract for pickplace/models/DeltaFixed/meshes/effector.obj (Delta #972).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import collections, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/models/DeltaFixed/meshes/effector.obj"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 4706491, len(b)
    assert hashlib.sha256(b).hexdigest() == "99e7fb2e2219867cce1304ecef650fb3a240c1a2afbd5072876a5f11a42bd2e0"
    lines = b.decode().splitlines()
    assert len(lines) == 145255, len(lines)
    assert lines[0] == "# Delta Robot link mesh, STEP per-component tessellation (fine 0.6mm/0.25rad), smooth normals crease 45deg"
    assert lines[-1] == "f 5169//5169 5025//5025 5101//5101"
    counts = collections.Counter(l.split()[0] if l.split() else "" for l in lines)
    assert counts == {"#": 1, "v": 43153, "vn": 43153, "f": 58948}, counts

if __name__ == "__main__":
    test_contract()
    print("PASS effector.obj exact contract")
