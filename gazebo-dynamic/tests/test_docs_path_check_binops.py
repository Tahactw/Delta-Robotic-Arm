"""docs_path_check.py binops vs DOCS_AUDIT.md anchors parity (#1991)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BINOPS = [('Div', "root / 'gazebo-dynamic'", "'DOCS_AUDIT.md'"), ('Div', "root / 'gazebo-dynamic'", "'FILE_MAP.md'"), ('Div', 'root', "'gazebo-dynamic'"), ('Div', 'root', "'gazebo-dynamic'"), ('Div', 'repo_root', 'clean'), ('Div', 'doc.parent', 'clean')]


def binops(script):
    return [(type(n.op).__name__, ast.unparse(n.left), ast.unparse(n.right))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.BinOp)]


def errors(script, doc):
    errs = []
    if binops(script) != BINOPS:
        errs.append(f"binops drifted: {binops(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q + r\n", self.d))


if __name__ == "__main__":
    unittest.main()
