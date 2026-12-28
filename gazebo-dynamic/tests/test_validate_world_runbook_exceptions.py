"""validate_world.py raised exceptions vs RUNBOOK.md (#1386).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


def raised_and_caught():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    raised, caught = set(), set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Raise) and isinstance(n.exc, ast.Call) \
                and isinstance(n.exc.func, ast.Name):
            raised.add(n.exc.func.id)
        if isinstance(n, ast.ExceptHandler) and n.type is not None:
            for sub in ast.walk(n.type):
                if isinstance(sub, ast.Name):
                    caught.add(sub.id)
                if isinstance(sub, ast.Attribute):
                    caught.add(f"{sub.value.id}.{sub.attr}"
                               if isinstance(sub.value, ast.Name)
                               else sub.attr)
    return raised, caught


class ValidateWorldExceptions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raised, cls.caught = raised_and_caught()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_raised_set_exact(self):
        # Only SystemExit(main()) is raised; validation problems
        # are reported, not raised.
        self.assertEqual(self.raised, {"SystemExit"})

    def test_caught_set(self):
        for name in ("OSError", "ValueError", "ET.ParseError"):
            self.assertIn(name, self.caught)

    def test_absent_from_runbook(self):
        for name in ("SystemExit", "ParseError", "validate_world"):
            self.assertNotIn(name, self.runbook)
        self.assertIn("gz sdf -k worlds/pickplace.sdf", self.runbook)


if __name__ == "__main__":
    unittest.main()
