"""Exact static contract for pickplace/models/DeltaFixed/meshes/rod_1_1.obj (Delta #862).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import collections, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/models/DeltaFixed/meshes/rod_1_1.obj"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 673705, len(b)
    assert hashlib.sha256(b).hexdigest() == "0cbef02d277f5ab39ca1746828727f8d9fd1f620e254503cde8e287f8e4e59bb"
    lines = b.decode().splitlines()
    assert len(lines) == 21991, len(lines)
    assert lines[0] == "# Delta Robot link mesh, STEP per-component tessellation (fine 0.6mm/0.25rad), smooth normals crease 45deg"
    assert lines[-1] == "f 5764//5764 5746//5746 5734//5734"
    counts = collections.Counter(l.split()[0] if l.split() else "" for l in lines)
    assert counts == {"#": 1, "v": 6263, "vn": 6263, "f": 9464}, counts

if __name__ == "__main__":
    test_contract()
    print("PASS rod_1_1.obj exact contract")
