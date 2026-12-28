"""docs_path_check.py import statements vs DOCS_AUDIT.md anchors parity (#2443)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IMPORT_STMTS = [('import', ['re', 'sys']), ('from', 'pathlib', ['Path'])]


def import_stmts(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Import):
            out.append(("import", [a.name for a in n.names]))
        elif isinstance(n, ast.ImportFrom):
            out.append(("from", n.module, [a.name for a in n.names]))
    return out


def errors(script, doc):
    errs = []
    if import_stmts(script) != IMPORT_STMTS:
        errs.append(f"import stmts drifted: {import_stmts(script)}")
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
        self.assertTrue(errors(self.s + "\nimport os\n", self.d))


if __name__ == "__main__":
    unittest.main()
