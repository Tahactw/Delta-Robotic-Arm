"""Cross-file belt/box constants parity pin (#938, Agent 1).

Static only: AST/text-parse gazebo-dynamic/scripts/gen_world.py and
gazebo-dynamic/scripts/scenario.py; never import or execute either,
and no world edits. Pins current agreement/divergence exactly.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gazebo-dynamic" / "scripts"


def _tree(name):
    return ast.parse((SCRIPTS / name).read_text(encoding="utf-8"))


def _literal(tree, name):
    for node in tree.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == name):
            return ast.literal_eval(node.value)
    raise AssertionError(f"{name} not assigned at module level")


def _function(tree, name):
    return next(n for n in tree.body
                if isinstance(n, ast.FunctionDef) and n.name == name)


def _defaults(fn):
    args = fn.args.args
    defaults = fn.args.defaults
    return {a.arg: ast.literal_eval(d)
            for a, d in zip(args[len(args) - len(defaults):], defaults)}


class GenWorldScenarioBeltBoxParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gen = _tree("gen_world.py")
        cls.gen_text = (SCRIPTS / "gen_world.py").read_text(encoding="utf-8")
        cls.scenario = _tree("scenario.py")

    def test_belt_speed_default_agrees(self):
        # gen_world.world(belt=0.10) vs scenario's BELT_SPEED default
        # 0.10 (and its REGATE anchor 0.100): one speed, three pins.
        self.assertEqual(_defaults(_function(self.gen, "world"))["belt"],
                         0.10)
        init = next(n for n in ast.walk(self.scenario)
                    if isinstance(n, ast.FunctionDef) and n.name == "__init__")
        belt_assign = next(
            n for n in ast.walk(init)
            if isinstance(n, ast.Assign)
            and any(isinstance(t, ast.Attribute) and t.attr == "belt_speed"
                    for t in n.targets))
        # _f(env, "BELT_SPEED", env.get("BELT", 0.10))
        self.assertEqual(ast.literal_eval(belt_assign.value.args[2].args[1]),
                         0.10)
        self.assertEqual(_literal(self.scenario, "REGATE")["belt_speed"],
                         0.100)

    def test_belt_geometry_anchors(self):
        # Scenario owns belt length/centre; gen_world delegates to it
        # instead of restating numbers.
        self.assertEqual(_literal(self.scenario, "LEGACY_BELT_LENGTH_M"), 3.6)
        self.assertEqual(_literal(self.scenario, "BELT_DOWNSTREAM_X"), 0.55)
        self.assertEqual(_literal(self.scenario, "BELT_TOP_Z"), 0.18)
        world_src = ast.dump(_function(self.gen, "world"))
        self.assertIn("belt_length", world_src)
        self.assertIn("belt_center_x", world_src)
        # Belt link pose z 0.165 + 0.03 thickness/2 = scenario top 0.18;
        # belt width 0.17, frame width 0.20, rails at y=+-0.072, z=0.20
        # exist only as gen_world literals (no scenario counterpart).
        self.assertIn('<link name="belt"><pose>{belt_cx} 0 0.165 0 0 0</pose>',
                      self.gen_text)
        self.assertIn("box(belt_len,0.17,0.03)", self.gen_text)
        self.assertIn("box(belt_len,0.20,0.14)", self.gen_text)
        self.assertIn("{sgn*0.072} 0.20", self.gen_text)
        self.assertAlmostEqual(0.165 + 0.03 / 2,
                               _literal(self.scenario, "BELT_TOP_Z"),
                               places=10)

    def test_box_constants_agree(self):
        # gen_world.boxbin defaults/literals vs scenario BOX_* pins.
        self.assertEqual(_defaults(_function(self.gen, "boxbin"))["width"],
                         0.105)
        boxbin = _function(self.gen, "boxbin")
        wht = next(n for n in ast.walk(boxbin)
                   if isinstance(n, ast.Assign)
                   and isinstance(n.targets[0], ast.Tuple)
                   and [e.id for e in n.targets[0].elts] == ["W", "H", "T"])
        # W,H,T = width,0.055,0.006
        self.assertEqual([ast.literal_eval(e) for e in wht.value.elts[1:]],
                         [0.055, 0.006])
        self.assertIn("<pose>{x} {y} 0.22 0 0 0</pose>", self.gen_text)
        self.assertEqual(_literal(self.scenario, "BOX_WALL_H"), 0.055)
        self.assertEqual(_literal(self.scenario, "BOX_WALL_T"), 0.006)
        self.assertEqual(_literal(self.scenario, "BOX_Z"), 0.22)
        self.assertEqual(_literal(self.scenario, "BOX_Y"), -0.165)
        # Sort table sits at scenario's BOX_Y; box placement itself is
        # delegated to scenario box_centers()/box_width().
        self.assertIn('<model name="sort_table"><static>true</static>'
                      '<pose>0 -0.165 0 0 0 0</pose>', self.gen_text)
        world_src = ast.dump(_function(self.gen, "world"))
        self.assertIn("box_centers", world_src)
        self.assertIn("box_width", world_src)
        # Scenario box width: 0.105 at 3 colours (= boxbin default),
        # 0.090 at 4 colours (no gen_world literal for that branch).
        box_width = next(n for n in ast.walk(self.scenario)
                         if isinstance(n, ast.FunctionDef)
                         and n.name == "box_width")
        ret = next(n for n in ast.walk(box_width)
                   if isinstance(n, ast.Return))
        self.assertEqual(ast.literal_eval(ret.value.body), 0.105)
        self.assertEqual(ast.literal_eval(ret.value.orelse), 0.090)

    def test_cube_defaults_agree(self):
        # gen_world.cube defaults vs scenario stream defaults:
        # z 0.20 = belt top 0.18 + 40 mm/2, mass 0.05 kg, size 0.04 m.
        cube_defaults = _defaults(_function(self.gen, "cube"))
        self.assertEqual(
            {k: cube_defaults[k] for k in ("z", "mass", "size")},
            {"z": 0.20, "mass": 0.05, "size": 0.04})
        self.assertAlmostEqual(
            _literal(self.scenario, "BELT_TOP_Z") + cube_defaults["size"] / 2,
            cube_defaults["z"], places=10)


if __name__ == "__main__":
    unittest.main()
