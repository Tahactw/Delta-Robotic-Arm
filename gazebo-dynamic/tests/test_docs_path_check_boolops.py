"""docs_path_check.py bool ops vs DOCS_AUDIT.md anchors parity (#1929)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BOOLOPS = [('Or', ['[Path(a) for a in argv]', "[root / 'gazebo-dynamic' / 'DOCS_AUDIT.md', root / 'gazebo-dynamic' / 'FILE_MAP.md']"]), ('Or', ["'/' not in tok", "'=' in tok", "'$' in tok", 'tok']), ('Or', ['EXT', 'tok']), ('Or', ['(repo_root / clean).exists()', '(doc.parent / clean).exists()'])]


def boolops(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.BoolOp):
            roots = []
            for v in n.values:
                x = v
                while isinstance(x, (ast.Attribute, ast.Subscript, ast.Call)):
                    x = x.value if not isinstance(x, ast.Call) else x.func
                roots.append(x.id if isinstance(x, ast.Name) else ast.unparse(v))
            out.append((type(n.op).__name__, roots))
    return out


def errors(script, doc):
    errs = []
    if boolops(script) != BOOLOPS:
        errs.append(f"bool ops drifted: {boolops(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q or r\n", self.d))


if __name__ == "__main__":
    unittest.main()
