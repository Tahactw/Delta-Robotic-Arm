"""validate_world.py return annotations vs RUNBOOK.md (#1449).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


def returns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: ast.unparse(n.returns) if n.returns else None
            for n in tree.body if isinstance(n, ast.FunctionDef)}


class ValidateWorldReturns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rets = returns()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_returns_exact(self):
        self.assertEqual(self.rets, {
            "discover_inputs": "list[Path]",
            "element_path": "str", "env_paths": "list[Path]",
            "validate_file": "FileReport",
            "render_text": "str",
            "build_parser": "argparse.ArgumentParser",
            "main": "int"})

    def test_all_annotated(self):
        self.assertNotIn(None, self.rets.values())

    def test_absent_from_runbook(self):
        for name in ("FileReport", "ArgumentParser",
                     "validate_world"):
            self.assertNotIn(name, self.runbook)
        self.assertIn("gz sdf -k worlds/pickplace.sdf", self.runbook)


if __name__ == "__main__":
    unittest.main()
