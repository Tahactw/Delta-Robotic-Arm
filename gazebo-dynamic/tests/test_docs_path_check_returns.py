"""docs_path_check.py return annotations vs DOCS_AUDIT.md anchors parity (#1442)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RETURNS = [('extract_paths', None), ('missing_paths', None), ('main', None)]


def returns(script):
    return [(n.name, ast.unparse(n.returns) if n.returns else None)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if returns(script) != RETURNS:
        errs.append(f"return annotations drifted: {returns(script)}")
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
        self.assertTrue(errors(self.s + "\ndef extra() -> int:\n    return 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
