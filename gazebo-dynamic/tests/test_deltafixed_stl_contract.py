"""Static contract: DeltaFixed binary STL mesh structure (#347).

Stdlib binary-header parsing only; reads each 84-byte header and the
file size, never loads or renders meshes. Structure only, no
mesh/geometry change.
"""
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MESHES = ROOT / "models" / "DeltaFixed" / "meshes"
EXPECTED = {
    "arm_1.stl", "arm_2.stl", "arm_3.stl", "effector.stl",
    "rod_1_1.stl", "rod_1_2.stl", "rod_2_1.stl", "rod_2_2.stl",
    "rod_3_1.stl", "rod_3_2.stl", "static.stl",
}
HEADER = 84  # 80-byte header + uint32 triangle count
RECORD = 50  # bytes per triangle record
LFS_POINTER = b"version https://git-lfs.github.com"


def entry_errors(name, size, header):
    errs = []
    if len(header) < HEADER:
        return [f"{name}: shorter than the {HEADER}-byte binary header"]
    if header.startswith(b"solid"):
        errs.append(f"{name}: ASCII STL header, expected binary")
    if header.startswith(LFS_POINTER):
        errs.append(f"{name}: Git-LFS pointer, not a mesh")
    count = struct.unpack("<I", header[80:84])[0]
    if count <= 0:
        errs.append(f"{name}: triangle_count {count} not > 0")
    if size != HEADER + RECORD * count:
        errs.append(f"{name}: size {size} != {HEADER} + {RECORD}*{count}")
    return errs


def errors(mesh_dir):
    errs = []
    present = {p.name for p in mesh_dir.glob("*.stl")}
    if present != EXPECTED:
        errs.append(f"mesh set {sorted(present)} != {sorted(EXPECTED)}")
    for name in sorted(EXPECTED & present):
        path = mesh_dir / name
        with path.open("rb") as handle:
            header = handle.read(HEADER)
        errs.extend(entry_errors(name, path.stat().st_size, header))
    return errs


class DeltaFixedStlContract(unittest.TestCase):
    def test_deltafixed_stl_contract(self):
        self.assertEqual(errors(MESHES), [])

    def test_mutations_fail(self):
        path = MESHES / "rod_1_1.stl"
        size = path.stat().st_size
        with path.open("rb") as handle:
            header = bytearray(handle.read(HEADER))
        self.assertEqual(entry_errors(path.name, size, bytes(header)), [])
        bumped = bytearray(header)
        count = struct.unpack("<I", bumped[80:84])[0]
        struct.pack_into("<I", bumped, 80, count + 1)
        self.assertTrue(entry_errors(path.name, size, bytes(bumped)))
        self.assertTrue(entry_errors(path.name, size - RECORD, bytes(header)))
        ascii_header = b"solid rod_1_1" + bytes(header[13:])
        self.assertTrue(entry_errors(path.name, size, ascii_header))


if __name__ == "__main__":
    unittest.main()
