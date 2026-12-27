"""docs_path_check.py raise statements vs DOCS_AUDIT.md anchors parity (#1809)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RAISES = []


def raises(script):
    return [ast.unparse(n.exc) if n.exc else None
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Raise)]


def errors(script, doc):
    errs = []
    if raises(script) != RAISES:
        errs.append(f"raises drifted: {raises(script)}")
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
        self.assertTrue(errors(self.s + "\nraise RuntimeError('x')\n", self.d))


if __name__ == "__main__":
    unittest.main()
