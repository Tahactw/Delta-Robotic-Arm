"""Static contract: pickplace DeltaFixed OBJ inventory/headers (#604)."""
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "pickplace" / "models" / "DeltaFixed" / "meshes"
EXPECT = {"arm_1.obj": 3807946, "arm_2.obj": 3830302, "arm_3.obj": 3823183,
          "effector.obj": 4706491, "rod_1_1.obj": 673705,
          "rod_1_2.obj": 676069, "rod_2_1.obj": 681281,
          "rod_2_2.obj": 679441, "rod_3_1.obj": 671140,
          "rod_3_2.obj": 667183, "static.obj": 29498305}
HEADER = "# Delta Robot link mesh"


def check_file(path, size):
    errors = []
    if path.stat().st_size != size:
        errors.append(f"{path.name} size {path.stat().st_size} != {size}")
    vertices = faces = 0
    with path.open("rb") as fh:
        first = fh.readline().decode("ascii", "replace")
        if not first.startswith(HEADER):
            errors.append(f"{path.name} header {first[:40]!r}")
        for raw in fh:
            if raw.startswith(b"v "):
                vertices += 1
                if vertices <= 100:
                    try:
                        coords = [float(x) for x in raw.split()[1:4]]
                    except ValueError:
                        errors.append(f"{path.name} bad vertex")
                        break
                    if len(coords) != 3 or not all(
                            math.isfinite(c) for c in coords):
                        errors.append(f"{path.name} non-finite vertex")
                        break
            elif raw.startswith(b"f "):
                faces += 1
    if vertices == 0 or faces == 0:
        errors.append(f"{path.name} v={vertices} f={faces}")
    return errors


class TestDeltaFixedObjContract(unittest.TestCase):
    def test_contract(self):
        self.assertEqual({p.name for p in DIR.glob("*.obj")}, set(EXPECT))
        for name, size in EXPECT.items():
            with self.subTest(name=name):
                self.assertEqual(check_file(DIR / name, size), [])

    def test_mutation_fails(self):
        self.assertTrue(check_file(DIR / "arm_1.obj", EXPECT["arm_1.obj"] + 1))


if __name__ == "__main__":
    unittest.main()
