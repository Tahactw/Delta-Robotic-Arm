"""validate_world.py module constants vs RUNBOOK.md (#1509).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


def constant_names():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    names = set()
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(
                n.targets[0], ast.Name):
            names.add(n.targets[0].id)
        if isinstance(n, ast.AnnAssign) and isinstance(
                n.target, ast.Name):
            names.add(n.target.id)
    return names


class ValidateWorldConstants(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.names = constant_names()
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_names_exact(self):
        self.assertEqual(self.names, {
            "SCOPED_NAME_TAGS", "REQUIRED_NAME_TAGS",
            "BOOLEAN_TAGS", "NUMERIC_ARITY", "POSITIVE_TAGS",
            "NON_NEGATIVE_TAGS", "COLOR_TAGS", "NONFINITE_RE",
            "SYSTEM_PLUGIN_RE"})

    def test_required_tags_value(self):
        self.assertIn(
            'REQUIRED_NAME_TAGS = {"world", "model", "link", '
            '"joint", "sensor"}', self.script)

    def test_absent_from_runbook(self):
        for name in ("REQUIRED_NAME_TAGS", "NONFINITE_RE",
                     "validate_world"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
