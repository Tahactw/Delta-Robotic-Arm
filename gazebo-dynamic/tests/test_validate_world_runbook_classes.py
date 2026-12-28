"""validate_world.py top-level classes vs RUNBOOK.md (#1539).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


def classes():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: ([ast.unparse(b) for b in n.bases],
                     [ast.unparse(d) for d in n.decorator_list])
            for n in tree.body if isinstance(n, ast.ClassDef)}


class ValidateWorldClasses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.classes = classes()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_classes_exact(self):
        self.assertEqual(self.classes, {
            "Reference": ([], ["dataclass"]),
            "FileReport": ([], ["dataclass"]),
            "ReferenceResolver": ([], [])})

    def test_no_bases(self):
        for bases, _ in self.classes.values():
            self.assertEqual(bases, [])

    def test_absent_from_runbook(self):
        for name in ("ReferenceResolver", "FileReport",
                     "validate_world"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
