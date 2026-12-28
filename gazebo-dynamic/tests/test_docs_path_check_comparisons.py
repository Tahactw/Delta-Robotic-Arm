"""docs_path_check.py comparisons vs DOCS_AUDIT.md anchors parity (#1961)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COMPARISONS = [(['Eq'], ['__name__', "'__main__'"]), (['Is'], ['argv', 'None']), (['NotIn'], ["'/'", 'tok']), (['In'], ["'='", 'tok']), (['In'], ["'$'", 'tok'])]


def comparisons(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Compare):
            out.append(([type(o).__name__ for o in n.ops],
                        [ast.unparse(n.left)] +
                        [ast.unparse(c) for c in n.comparators]))
    return out


def errors(script, doc):
    errs = []
    if comparisons(script) != COMPARISONS:
        errs.append(f"comparisons drifted: {comparisons(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q < r\n", self.d))


if __name__ == "__main__":
    unittest.main()
