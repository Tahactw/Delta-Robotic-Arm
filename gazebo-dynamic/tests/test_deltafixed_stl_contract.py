"""Static contract: DeltaFixed binary STL structure (#347)."""
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MESHES = ROOT / "models" / "DeltaFixed" / "meshes"
EXPECTED = {"arm_1.stl", "arm_2.stl", "arm_3.stl", "effector.stl",
            "rod_1_1.stl", "rod_1_2.stl", "rod_2_1.stl", "rod_2_2.stl",
            "rod_3_1.stl", "rod_3_2.stl", "static.stl"}


def check_one(header, size):
    errors = []
    if len(header) < 84:
        return ["header truncated"]
    if header[:5] == b"solid":
        errors.append("ASCII STL header")
    if header.startswith(b"version https://git-lfs.github.com"):
        errors.append("Git-LFS pointer")
    count = struct.unpack("<I", header[80:84])[0]
    if count <= 0:
        errors.append("triangle_count not > 0")
    if size != 84 + 50 * count:
        errors.append(f"size {size} != 84 + 50*{count}")
    return errors


def check(names, entries):
    errors = []
    if set(names) != EXPECTED:
        errors.append(f"mesh set {sorted(names)} != expected 11")
    for name, (header, size) in entries.items():
        errors += [f"{name}: {e}" for e in check_one(header, size)]
    return errors


class TestDeltaFixedStlContract(unittest.TestCase):
    def setUp(self):
        self.entries = {}
        for p in sorted(MESHES.glob("*.stl")):
            with p.open("rb") as fh:
                self.entries[p.name] = (fh.read(84), p.stat().st_size)

    def test_contract(self):
        self.assertEqual(check(list(self.entries), self.entries), [])

    def test_mutations_fail(self):
        name = "arm_1.stl"
        header, size = self.entries[name]
        count = struct.unpack("<I", header[80:84])[0]
        bad = bytearray(header)
        struct.pack_into("<I", bad, 80, count + 1)
        self.assertTrue(check_one(bytes(bad), size))
        self.assertTrue(check_one(header, size - 50))
        self.assertTrue(check_one(b"solid ascii" + header[11:], size))


if __name__ == "__main__":
    unittest.main()
