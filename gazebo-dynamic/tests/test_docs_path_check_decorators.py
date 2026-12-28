"""docs_path_check.py decorators vs DOCS_AUDIT.md anchors parity (#1559)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DECORATORS = [('extract_paths', []), ('missing_paths', []), ('main', [])]


def decorators(script):
    return [(n.name, [ast.unparse(d) for d in n.decorator_list])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.FunctionDef, ast.ClassDef))]


def errors(script, doc):
    errs = []
    if decorators(script) != DECORATORS:
        errs.append(f"decorators drifted: {decorators(script)}")
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\n@staticmethod\ndef extra():\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
