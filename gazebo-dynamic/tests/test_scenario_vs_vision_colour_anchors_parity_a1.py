"""Cross-file colour-anchor parity pin (#937, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/scenario.py and
gazebo-dynamic/scripts/vision.py; never import or execute either.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gazebo-dynamic" / "scripts"


def _tree(name):
    return ast.parse((SCRIPTS / name).read_text(encoding="utf-8"))


def _assign_node(tree, name):
    for node in tree.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == name):
            return node.value
    raise AssertionError(f"{name} not assigned at module level")


def _literal(tree, name):
    return ast.literal_eval(_assign_node(tree, name))


class ScenarioVisionColourParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scenario = _tree("scenario.py")
        cls.vision = _tree("vision.py")

    def test_scenario_colour_table_pinned(self):
        self.assertEqual(_literal(self.scenario, "COLORS"), {
            "red": (0.85, 0.08, 0.08),
            "green": (0.08, 0.70, 0.15),
            "blue": (0.08, 0.25, 0.90),
            "yellow": (0.95, 0.80, 0.10),
        })
        self.assertEqual(_literal(self.scenario, "COLOR_ORDER"),
                         ["red", "green", "blue", "yellow"])

    def test_vision_hsv_ranges_pinned(self):
        self.assertEqual(_literal(self.vision, "HSV_RANGES"), {
            "red": [((0, 90, 60), (8, 255, 255)),
                    ((168, 90, 60), (180, 255, 255))],
            "green": [((38, 70, 50), (88, 255, 255))],
            "blue": [((95, 90, 50), (130, 255, 255))],
        })

    def test_colour_set_divergence_is_exactly_yellow(self):
        # Divergence, pinned as-is: scenario knows four colours, the
        # vision detector only has HSV anchors for the first three.
        # The validated 3-colour set agrees exactly and in order.
        order = _literal(self.scenario, "COLOR_ORDER")
        hsv = _literal(self.vision, "HSV_RANGES")
        self.assertEqual(order[:3], ["red", "green", "blue"])
        self.assertEqual(sorted(hsv), ["blue", "green", "red"])
        self.assertEqual(set(order) - set(hsv), {"yellow"})
        self.assertEqual(set(hsv) - set(order), set())
        # Scenario's 3-colour box layout keys are exactly the HSV set.
        box_centers = next(
            n for n in ast.walk(self.scenario)
            if isinstance(n, ast.FunctionDef) and n.name == "box_centers")
        xs_dicts = [n for n in ast.walk(box_centers)
                    if isinstance(n, ast.Dict)
                    and all(isinstance(k, ast.Constant)
                            and isinstance(k.value, str)
                            for k in n.keys)]
        self.assertEqual(len(xs_dicts), 1)
        xs = ast.literal_eval(xs_dicts[0])
        self.assertEqual(xs, {"red": -0.115, "green": 0.0, "blue": 0.115})
        self.assertEqual(set(xs), set(hsv))

    def test_cube_geometry_anchors_agree(self):
        # Vision's cube anchors match scenario's defaults: 40 mm edge,
        # cube top = belt top (0.18) + edge (0.04) = 0.22.
        self.assertEqual(_literal(self.vision, "CUBE_SIZE_M"), 0.040)
        self.assertEqual(_literal(self.vision, "CUBE_TOP_Z"), 0.22)
        self.assertEqual(_literal(self.scenario, "BELT_TOP_Z"), 0.18)
        self.assertAlmostEqual(
            _literal(self.scenario, "BELT_TOP_Z")
            + _literal(self.vision, "CUBE_SIZE_M"),
            _literal(self.vision, "CUBE_TOP_Z"), places=10)
        # Scenario default cube size is 40 mm (CUBE_SIZE_MM default in
        # Scenario.__init__), i.e. the same 0.040 m vision assumes.
        init = next(n for n in ast.walk(self.scenario)
                    if isinstance(n, ast.FunctionDef) and n.name == "__init__")
        size_calls = [n for n in ast.walk(init)
                      if isinstance(n, ast.Call)
                      and any(isinstance(a, ast.Constant)
                              and a.value == "CUBE_SIZE_MM"
                              for a in n.args)]
        self.assertEqual(len(size_calls), 1)
        self.assertEqual(ast.literal_eval(size_calls[0].args[2]), 40)


if __name__ == "__main__":
    unittest.main()
