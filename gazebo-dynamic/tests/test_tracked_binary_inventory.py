"""Tracked large-binary inventory audit (#350). Filesystem walk, header only."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
THRESHOLD = 1048576
PINNED_LARGE = {
    "pickplace/models/DeltaFixed/meshes/static.obj": 29498305,
    "cad/Delta_X_1_-_v2.STEP": 15335695,
    "models/DeltaFixed/meshes/static.stl": 5678334,
    "pickplace/models/DeltaFixed/meshes/effector.obj": 4706491,
    "pickplace/models/DeltaFixed/meshes/arm_2.obj": 3830302,
    "pickplace/models/DeltaFixed/meshes/arm_3.obj": 3823183,
    "pickplace/models/DeltaFixed/meshes/arm_1.obj": 3807946,
    "pickplace/delta_pickplace.mp4": 3753086,
    "gazebo-dynamic/results/delta_gazebo_seed7.mp4": 1682158,
}
PINNED_LIBS = {"pickplace/plugin/libPickPlace.so": 437704}
LIB_EXTS = {".so", ".dll", ".dylib", ".exe"}
ELF_MAGIC = bytes([0x7F, 0x45, 0x4C, 0x46])


def inventory(root):
    large, libs = {}, {}
    for p in root.rglob("*"):
        if not p.is_file() or ".git" in p.parts:
            continue
        rel = str(p.relative_to(root))
        size = p.stat().st_size
        if size > THRESHOLD:
            large[rel] = size
        if p.suffix.lower() in LIB_EXTS:
            libs[rel] = size
    return large, libs


def errors(large, libs):
    errs = []
    if large != PINNED_LARGE:
        errs.append(f"large-file inventory drift: {large} != pinned")
    if libs != PINNED_LIBS:
        errs.append(f"library/executable inventory drift: {libs} != pinned")
    return errs


class BinaryInventory(unittest.TestCase):
    def test_inventory_pinned(self):
        large, libs = inventory(ROOT)
        self.assertEqual(errors(large, libs), [])
        with open(ROOT / "pickplace/plugin/libPickPlace.so", "rb") as fh:
            self.assertEqual(fh.read(4), ELF_MAGIC)

    def test_mutations_fail(self):
        large = dict(PINNED_LARGE); large["new/blob.bin"] = 2000000
        self.assertTrue(errors(large, dict(PINNED_LIBS)))
        large = dict(PINNED_LARGE); large["cad/Delta_X_1_-_v2.STEP"] += 1
        self.assertTrue(errors(large, dict(PINNED_LIBS)))
        libs = dict(PINNED_LIBS); libs["x/evil.dll"] = 10
        self.assertTrue(errors(dict(PINNED_LARGE), libs))


if __name__ == "__main__":
    unittest.main()
