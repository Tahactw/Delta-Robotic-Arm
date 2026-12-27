"""Exact static contract for pickplace/models/DeltaFixed/meshes/rod_2_2.obj (Delta #900).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never load into Gazebo.
"""
import collections, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/models/DeltaFixed/meshes/rod_2_2.obj"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 679441, len(b)
    assert hashlib.sha256(b).hexdigest() == "984d302f85f70b1868147176fd931fbb9ea70671b959edb4fba4336007943749"
    lines = b.decode().splitlines()
    assert len(lines) == 21991, len(lines)
    assert lines[0] == "# Delta Robot link mesh, STEP per-component tessellation (fine 0.6mm/0.25rad), smooth normals crease 45deg"
    assert lines[-1] == "f 4482//4482 4463//4463 4457//4457"
    counts = collections.Counter(l.split()[0] if l.split() else "" for l in lines)
    assert counts == {"#": 1, "v": 6263, "vn": 6263, "f": 9464}, counts

if __name__ == "__main__":
    test_contract()
    print("PASS rod_2_2.obj exact contract")
