"""ros2_verify.py check names vs ROS2.md verification anchors (#1230)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FUNCS = {"read", "check", "self_test", "main"}


def errors(script, md):
    errs = []
    funcs = {n.name for n in ast.walk(ast.parse(script))
             if isinstance(n, ast.FunctionDef)}
    if funcs != FUNCS:
        errs.append(f"ros2_verify functions drifted: {sorted(funcs)}")
    # ROS2.md anchors: honest-limit + bridge structure, no verify script named.
    for pin in ("Jazzy", "Harmonic", "1.40"):
        if pin not in md:
            errs.append(f"ROS2.md anchor missing: {pin}")
    if "ros2_verify" in md:
        errs.append("ROS2.md now names ros2_verify; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/ros2_verify.py").read_text()
        self.md = (GD / "ROS2.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.md), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s.replace("def self_test(", "def selftest("), self.md))


if __name__ == "__main__":
    unittest.main()
