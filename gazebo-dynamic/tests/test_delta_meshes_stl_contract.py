"""Static contract: models/Delta binary STL meshes (#469)."""
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MESHES = ROOT / "models" / "Delta" / "meshes"
EXPECTED = {"DummyLink.stl", "EndEffector.stl", "Forearm.stl", "Shaft.stl",
            "Upperarm.stl", "Upperarm-2.stl", "Upperarm-3.stl"}


def check_one(header, size):
    errors = []
    if size == 0 or len(header) < 84:
        return ["zero-byte/truncated mesh"]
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
        errors.append(f"mesh inventory {sorted(names)} != expected 7")
    for name, (header, size) in entries.items():
        errors += [f"{name}: {e}" for e in check_one(header, size)]
    return errors


class TestDeltaMeshesStlContract(unittest.TestCase):
    def setUp(self):
        self.entries = {}
        for p in sorted(MESHES.glob("*.stl")):
            with p.open("rb") as fh:
                self.entries[p.name] = (fh.read(84), p.stat().st_size)

    def test_contract(self):
        self.assertEqual(check(list(self.entries), self.entries), [])

    def test_mutations_fail(self):
        header, size = self.entries["Forearm.stl"]
        self.assertTrue(check_one(header, size - 50))
        bad = bytearray(header)
        bad[80] ^= 0x01
        self.assertTrue(check_one(bytes(bad), size))


if __name__ == "__main__":
    unittest.main()
