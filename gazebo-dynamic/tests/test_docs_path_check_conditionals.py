"""docs_path_check.py conditional expressions vs DOCS_AUDIT.md anchors parity (#2052)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
CONDITIONALS = [('argv is None', 'sys.argv[1:]', 'argv'), ('bad', '1', '0'), ("rel.startswith('./')", 'rel[2:]', 'rel'), ('bad', "'DRIFT'", "'OK'")]


def conditionals(script):
    return [(ast.unparse(n.test), ast.unparse(n.body), ast.unparse(n.orelse))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.IfExp)]


def errors(script, doc):
    errs = []
    if conditionals(script) != CONDITIONALS:
        errs.append(f"conditionals drifted: {conditionals(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = 1 if q else 0\n", self.d))


if __name__ == "__main__":
    unittest.main()
