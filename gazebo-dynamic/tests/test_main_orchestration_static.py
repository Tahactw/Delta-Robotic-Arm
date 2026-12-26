"""Static contract test for gazebo-dynamic/scripts/main.py (Issue #366).

AST-only: never imports or executes main.py, no simulation.
Covers imports, entry point, argument/default handling, call surface.
"""
import ast
import pathlib
import unittest

MAIN = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "main.py"


def tree():
    return ast.parse(MAIN.read_text(encoding="utf-8"))


class TestMainOrchestrationStatic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t = tree()
        cls.src = MAIN.read_text(encoding="utf-8")

    def test_imports(self):
        mods = set()
        for n in ast.walk(self.t):
            if isinstance(n, ast.Import):
                mods.update(a.name for a in n.names)
            elif isinstance(n, ast.ImportFrom) and n.module:
                mods.add(n.module)
        for expected in ("os", "sys", "time", "json", "argparse", "numpy",
                         "kinematics", "control", "scenario", "cv2",
                         "gz.transport13", "gz.sim8", "vision"):
            self.assertIn(expected, mods)

    def test_entry_point_is_module_level_orchestration(self):
        # main.py is a script: argparse + Server construction at module level,
        # no if __name__ guard required by contract.
        calls = [n.func.attr if isinstance(n.func, ast.Attribute) else
                 getattr(n.func, "id", "") for n in ast.walk(self.t)
                 if isinstance(n, ast.Call)]
        self.assertIn("ArgumentParser", calls)
        self.assertIn("parse_args", calls)
        self.assertIn("Server", calls)
        self.assertIn("ServerConfig", calls)

    def test_argument_defaults(self):
        defaults = {}
        for n in ast.walk(self.t):
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) \
                    and n.func.attr == "add_argument" and n.args \
                    and isinstance(n.args[0], ast.Constant):
                kw = {k.arg: k.value for k in n.keywords}
                defaults[n.args[0].value] = kw
        for flag in ("--seed", "--cubes", "--belt", "--max-sim"):
            self.assertIn(flag, defaults)
            d = defaults[flag].get("default")
            self.assertIsInstance(d, ast.Constant)
            self.assertIsNone(d.value)  # env/scenario supplies the default
        self.assertEqual(defaults["--video"]["default"].value,
                         "results/delta_gazebo.mp4")
        for flag in ("--no-video", "--vision-realism", "--control-realism"):
            self.assertEqual(defaults[flag]["action"].value, "store_true")

    def test_env_override_wiring(self):
        for token in ("SEED", "CUBES", "BELT_SPEED", "VISION_REALISM",
                      "CONTROL_REALISM"):
            self.assertIn(token, self.src)
        self.assertIn("sc_mod.Scenario", self.src)
        self.assertIn("SC.max_sim_time()", self.src)

    def test_call_surface_topics(self):
        for topic in ("/delta/joint_cmd", "/delta/suction", "/delta/phase",
                      "/model/conveyor/link/belt/track_cmd_vel",
                      "/main_cam", "/vision_cam", "/closeup_cam",
                      "/world/delta_world/pose/info"):
            self.assertIn(topic, self.src)
        self.assertIn("node.advertise", self.src)
        self.assertIn("node.subscribe", self.src)
        self.assertIn("server.run", self.src)
        self.assertIn("worlds/pickplace.sdf", self.src)

    def test_no_subprocess_surface(self):
        # Orchestration is in-process gz Server; no shelling out.
        self.assertNotIn("subprocess", self.src)
        self.assertNotIn("os.system", self.src)
        self.assertNotIn("Popen", self.src)


if __name__ == "__main__":
    unittest.main()
