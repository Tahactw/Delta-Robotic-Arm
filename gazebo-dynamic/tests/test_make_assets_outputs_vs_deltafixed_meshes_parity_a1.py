"""make_assets outputs vs DeltaFixed mesh inventory pin (#979, A1).

Static only: AST-parse gazebo-dynamic/scripts/make_assets.py and
list models/DeltaFixed/meshes/; never import or execute
make_assets. Pins current divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAKE_ASSETS = ROOT / "gazebo-dynamic" / "scripts" / "make_assets.py"
MESHES = ROOT / "models" / "DeltaFixed" / "meshes"

EXPECTED_MESHES = [
    "arm_1.stl", "arm_2.stl", "arm_3.stl", "effector.stl",
    "rod_1_1.stl", "rod_1_2.stl", "rod_2_1.stl", "rod_2_2.stl",
    "rod_3_1.stl", "rod_3_2.stl", "static.stl",
]


class MakeAssetsMeshesParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = MAKE_ASSETS.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.src)
        cls.meshes = sorted(p.name for p in MESHES.iterdir()
                             if p.is_file())
        cls.strings = {n.value for n in ast.walk(cls.tree)
                       if isinstance(n, ast.Constant)
                       and isinstance(n.value, str)}

    def test_mesh_inventory(self):
        self.assertEqual(self.meshes, EXPECTED_MESHES)
        self.assertEqual(len(self.meshes), 11)
        self.assertTrue(all(name.endswith(".stl")
                            for name in self.meshes))

    def test_make_assets_output_names(self):
        # Presentation stills/clip only: three moment stills, one
        # 1 fps contact sheet, one GIF, under results/assets.
        self.assertIn("still_{name}.png", self.src)
        for name in ("contact_sheet_1fps.png", "pick_clip.gif",
                     "delta_gazebo.mp4", "run_result.json"):
            self.assertIn(name, self.strings)
        moments = [n for n in ast.walk(self.tree)
                   if isinstance(n, ast.Dict)
                   and {k.value for k in n.keys
                        if isinstance(k, ast.Constant)}
                   == {"pick", "carry", "place"}]
        # Default moments and the event-time override share the
        # same pick/carry/place key set.
        self.assertEqual(len(moments), 2)

    def test_no_mesh_references(self):
        # Divergence, pinned as-is: make_assets never references the
        # DeltaFixed meshes -- no mesh filename, no .stl/.obj output,
        # no DeltaFixed/meshes path anywhere in the source.
        self.assertEqual(set(EXPECTED_MESHES) & self.strings, set())
        for token in ("DeltaFixed", "meshes", ".stl", ".obj"):
            self.assertNotIn(token, self.src)

    def test_output_location_divergence(self):
        # Outputs go to results/assets (OUT), inputs come from
        # results/delta_gazebo.mp4 -- neither is under models/.
        assigns = {}
        for node in self.tree.body:
            if (isinstance(node, ast.Assign)
                    and isinstance(node.targets[0], ast.Name)):
                assigns[node.targets[0].id] = ast.dump(node.value)
        self.assertIn("'results'", assigns["OUT"])
        self.assertIn("'assets'", assigns["OUT"])
        self.assertIn("'results'", assigns["VIDEO"])
        self.assertIn("'delta_gazebo.mp4'", assigns["VIDEO"])
        self.assertNotIn("models", assigns["OUT"])


if __name__ == "__main__":
    unittest.main()
