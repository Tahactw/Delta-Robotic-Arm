"""Static AST contract for scripts/drive.py (Issue #444).

Never imports or executes the target (importing it would drive motors);
source is read as text and parsed with ast only.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / "scripts" / "drive.py"


def load():
    src = TARGET.read_text(encoding="utf-8")
    return src, ast.parse(src)


class RootDriveAstContract(unittest.TestCase):
    def test_top_level_names_and_entry_guard(self):
        src, tree = load()
        names = [n.name for n in tree.body
                 if isinstance(n, (ast.FunctionDef, ast.ClassDef))]
        self.assertEqual(names, ["_smoothstep", "target",
                                 "joint_commands", "Publisher"])
        self.assertIn('if __name__ == "__main__":', src)
        publisher = next(n for n in tree.body
                         if isinstance(n, ast.ClassDef)
                         and n.name == "Publisher")
        methods = [n.name for n in publisher.body
                   if isinstance(n, ast.FunctionDef)]
        self.assertEqual(methods, ["__init__", "publish"])

    def test_docstring_geometry(self):
        _, tree = load()
        doc = ast.get_docstring(tree) or ""
        self.assertIn("home = 8.83 deg", doc)
        self.assertIn("r=40 mm", doc)

    def test_numeric_literals_and_constants(self):
        _, tree = load()
        assigns = {}
        for n in tree.body:
            if isinstance(n, ast.Assign) and len(n.targets) == 1 \
                    and isinstance(n.targets[0], ast.Name):
                assigns[n.targets[0].id] = n.value
        self.assertEqual(ast.literal_eval(assigns["DURATION"]), 12.0)
        self.assertEqual(ast.literal_eval(assigns["RATE"]), 30.0)
        numbers = {n.value for n in ast.walk(tree)
                   if isinstance(n, ast.Constant)
                   and isinstance(n.value, (int, float))}
        for value in (0.040, 0.015, 1.5, 9.0, 1.0, 3.0, 2.0):
            self.assertIn(value, numbers)

    def test_referenced_topics_and_imports(self):
        src, tree = load()
        self.assertIn("/delta/motor_", src)
        self.assertIn("/cmd_pos", src)
        self.assertIn("gz.msgs.Double", src)
        imported = set()
        for n in ast.walk(tree):
            if isinstance(n, ast.ImportFrom) and n.module == "delta_kinematics":
                imported.update(a.name for a in n.names)
        self.assertEqual(imported, {"inverse_kinematics", "EFF_HOME_Z"})


if __name__ == "__main__":
    unittest.main()
