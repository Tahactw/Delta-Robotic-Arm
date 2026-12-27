"""Static contract: validate_world names vs pickplace.sdf models (#978)."""
import ast
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VALIDATOR = ROOT / "gazebo-dynamic" / "scripts" / "validate_world.py"
SDF = ROOT / "gazebo-dynamic" / "worlds" / "pickplace.sdf"
MODELS = {"box_blue", "box_green", "box_red", "closeup_cam", "conveyor",
          "cube_0_red", "cube_1_green", "cube_2_blue", "cube_3_red",
          "cube_4_green", "cube_5_blue", "delta_robot", "ground", "main_cam",
          "rail-1", "rail1", "sort_table", "studio", "vision_cam"}


def check(validator_text, sdf_text):
    errors = []
    tree = ast.parse(validator_text)
    consts = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and \
                isinstance(node.targets[0], ast.Name):
            try:
                consts[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    if consts.get("REQUIRED_NAME_TAGS") != {"world", "model", "link",
                                            "joint", "sensor"}:
        errors.append("REQUIRED_NAME_TAGS drift")
    if "model" not in consts.get("SCOPED_NAME_TAGS", set()):
        errors.append("model not in SCOPED_NAME_TAGS")
    try:
        root = ET.fromstring(sdf_text)
    except ET.ParseError as exc:
        return errors + [f"SDF XML: {exc}"]
    models = [el.get("name") for el in root.iter("model")]
    if set(models) != MODELS:
        errors.append(f"model names {sorted(set(models) ^ MODELS)}")
    if len(models) != len(set(models)):
        errors.append("duplicate model names")
    if any(not m for m in models):
        errors.append("unnamed model")
    return errors


class TestValidateWorldSdfNamesContract(unittest.TestCase):
    def setUp(self):
        self.validator = VALIDATOR.read_text()
        self.sdf = SDF.read_text()

    def test_contract(self):
        self.assertEqual(check(self.validator, self.sdf), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.validator,
                              self.sdf.replace('name="delta_robot"',
                                               'name="delta_bot"', 1)))
        self.assertTrue(check(self.validator.replace(
            '"world", "model", "link", "joint", "sensor"',
            '"world", "link", "joint", "sensor"', 1), self.sdf))


if __name__ == "__main__":
    unittest.main()
