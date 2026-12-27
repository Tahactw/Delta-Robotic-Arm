"""Static contract: make_assets outputs vs DeltaFixed meshes (#979).

Divergence pinned exactly: make_assets.py writes presentation stills/GIF
to results/assets, it does not write DeltaFixed meshes.
"""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "gazebo-dynamic" / "scripts" / "make_assets.py"
MESHES = ROOT / "models" / "DeltaFixed" / "meshes"
EXPECT_MESHES = {"arm_1.stl", "arm_2.stl", "arm_3.stl", "effector.stl",
                 "rod_1_1.stl", "rod_1_2.stl", "rod_2_1.stl", "rod_2_2.stl",
                 "rod_3_1.stl", "rod_3_2.stl", "static.stl"}


def check(text, mesh_names):
    errors = []
    for anchor in ['"results", "assets"', 'f"still_{name}.png"',
                   '"contact_sheet_1fps.png"', '"pick_clip.gif"',
                   '"delta_gazebo.mp4"']:
        if anchor not in text:
            errors.append(f"output anchor {anchor} missing")
    if ".stl" in text or "DeltaFixed" in text:
        errors.append("make_assets unexpectedly writes meshes")
    if mesh_names != EXPECT_MESHES:
        errors.append(f"mesh inventory {sorted(mesh_names ^ EXPECT_MESHES)}")
    return errors


class TestMakeAssetsOutputsContract(unittest.TestCase):
    def setUp(self):
        self.text = SCRIPT.read_text()
        self.meshes = {p.name for p in MESHES.glob("*.stl")}

    def test_contract(self):
        self.assertEqual(check(self.text, self.meshes), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("pick_clip.gif", "clip.gif"),
                              self.meshes))
        self.assertTrue(check(self.text, self.meshes | {"extra.stl"}))


if __name__ == "__main__":
    unittest.main()
