"""config_check.py AST subtree heights vs CONTROL.md anchors parity (#3738)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
HEIGHT_COUNT = 1821
TOP_HEIGHTS = [('Module', 13), ('FunctionDef', 12), ('FunctionDef', 11), ('FunctionDef', 11), ('ClassDef', 10), ('Expr', 10), ('For', 10), ('FunctionDef', 10)]
HEIGHT_HISTOGRAM = {1: 826, 2: 429, 3: 220, 4: 131, 5: 87, 6: 52, 7: 35, 8: 22, 9: 10, 10: 5, 11: 2, 12: 1, 13: 1}


def subtree_heights(script):
    def height(node):
        children = list(ast.iter_child_nodes(node))
        return 1 if not children else 1 + max(height(c) for c in children)

    return sorted(((type(n).__name__, height(n))
                   for n in ast.walk(ast.parse(script))),
                  key=lambda x: (-x[1], x[0]))


def errors(script, doc):
    errs = []
    vals = subtree_heights(script)
    if len(vals) != HEIGHT_COUNT:
        errs.append(f"AST height count drifted: {len(vals)}")
    if vals[:8] != TOP_HEIGHTS:
        errs.append("AST top subtree heights drifted; update pin deliberately")
    if dict(sorted(Counter(x for _, x in vals).items())) != HEIGHT_HISTOGRAM:
        errs.append("AST height histogram drifted; update pin deliberately")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = ((((1))))\n", self.d))


if __name__ == "__main__":
    unittest.main()
