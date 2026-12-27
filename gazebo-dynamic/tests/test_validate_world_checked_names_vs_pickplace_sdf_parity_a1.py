"""validate_world checked names vs pickplace.sdf pin (#978, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/validate_world.py and
parse gazebo-dynamic/worlds/pickplace.sdf as XML; never import or
execute validate_world. Pins current divergence exactly.
"""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VALIDATE = ROOT / "gazebo-dynamic" / "scripts" / "validate_world.py"
PICKPLACE = ROOT / "gazebo-dynamic" / "worlds" / "pickplace.sdf"

EXPECTED_MODELS = [
    "ground", "studio", "conveyor", "rail-1", "rail1", "box_red",
    "box_green", "box_blue", "sort_table", "delta_robot",
    "cube_0_red", "cube_1_green", "cube_2_blue", "cube_3_red",
    "cube_4_green", "cube_5_blue", "main_cam", "vision_cam",
    "closeup_cam",
]


def _module_sets(tree):
    out = {}
    for node in tree.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and isinstance(node.value, ast.Set)):
            out[node.targets[0].id] = {
                e.value for e in node.value.elts
                if isinstance(e, ast.Constant)}
    return out


class ValidateWorldPickplaceParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree = ast.parse(VALIDATE.read_text(encoding="utf-8"))
        cls.sets = _module_sets(cls.tree)
        cls.sdf = ET.parse(PICKPLACE).getroot()
        cls.world = cls.sdf.find("world")

    def test_checked_name_tag_sets(self):
        self.assertEqual(self.sets["REQUIRED_NAME_TAGS"],
                         {"world", "model", "link", "joint", "sensor"})
        self.assertEqual(self.sets["SCOPED_NAME_TAGS"],
                         {"world", "model", "link", "joint", "sensor",
                          "frame", "collision", "visual", "light",
                          "actor"})
        # Every required-name tag is also scoped-uniqueness checked.
        self.assertTrue(self.sets["REQUIRED_NAME_TAGS"]
                        <= self.sets["SCOPED_NAME_TAGS"])

    def test_pickplace_model_inventory(self):
        self.assertEqual(self.sdf.tag, "sdf")
        self.assertEqual(self.sdf.get("version"), "1.9")
        self.assertEqual(self.world.get("name"), "delta_world")
        models = [m.get("name") for m in self.world.findall("model")]
        self.assertEqual(models, EXPECTED_MODELS)
        self.assertEqual(len(models), len(set(models)))

    def test_validator_hardcodes_no_model_names(self):
        # Divergence, pinned as-is: validate_world is generic -- none
        # of pickplace.sdf's world/model names appears as a string
        # literal in it; it checks tag-level name rules only.
        strings = {n.value for n in ast.walk(self.tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, str)}
        self.assertEqual(set(EXPECTED_MODELS) & strings, set())
        self.assertNotIn("delta_world", strings)

    def test_required_names_present_in_sdf(self):
        # The tags validate_world requires names on: world and every
        # model carry one in pickplace.sdf, as do delta_robot links.
        self.assertTrue(self.world.get("name"))
        for model in self.world.findall("model"):
            self.assertTrue(model.get("name"))
        robot = self.world.find("model[@name='delta_robot']")
        self.assertEqual([l.get("name") for l in robot.findall("link")],
                         ["base", "upper0", "rod0_0", "rod0_1",
                          "upper1", "rod1_0", "rod1_1", "upper2",
                          "rod2_0", "rod2_1", "platform"])


if __name__ == "__main__":
    unittest.main()
