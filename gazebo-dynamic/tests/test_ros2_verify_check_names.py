"""ROS2_VERIFY.md checks vs ros2_verify.py check names (#1053)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FUNCS = {"read", "check", "self_test", "main"}


def errors(md, script):
    errs = []
    funcs = {n.name for n in ast.walk(ast.parse(script))
             if isinstance(n, ast.FunctionDef)}
    if funcs != FUNCS:
        errs.append(f"ros2_verify.py functions drifted: {sorted(funcs)}")
    for pin in ("scripts/ros2_verify.py", "--self-test"):
        if pin not in md:
            errs.append(f"ROS2_VERIFY.md pin missing: {pin}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.md = (GD / "ROS2_VERIFY.md").read_text()
        self.s = (GD / "scripts/ros2_verify.py").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.md, self.s), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.md, self.s.replace("def check(", "def verify(")))
        self.assertTrue(errors(self.md.replace("--self-test", "--selftest"), self.s))


if __name__ == "__main__":
    unittest.main()
