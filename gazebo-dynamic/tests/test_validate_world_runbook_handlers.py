"""validate_world.py exception handlers vs RUNBOOK.md (#1599).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


def handlers():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(
        ast.unparse(n.type) if n.type else "<bare>"
        for n in ast.walk(tree)
        if isinstance(n, ast.ExceptHandler))


class ValidateWorldHandlers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.handlers = handlers()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_handlers_exact(self):
        self.assertEqual(self.handlers, Counter({
            "OSError": 3,
            "(OSError, ValueError)": 1,
            "ET.ParseError": 1,
            "ValueError": 2}))

    def test_no_bare(self):
        self.assertNotIn("<bare>", self.handlers)

    def test_absent_from_runbook(self):
        for name in ("ET.ParseError", "validate_world"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
