"""docs_path_check.py AST subtree heights vs DOCS_AUDIT.md anchors parity (#3736)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
HEIGHT_COUNT = 370
TOP_HEIGHTS = [('Module', 12), ('FunctionDef', 11), ('For', 10), ('FunctionDef', 9), ('If', 9), ('Assign', 8), ('For', 8), ('FunctionDef', 8)]
HEIGHT_HISTOGRAM = {1: 166, 2: 91, 3: 43, 4: 26, 5: 21, 6: 9, 7: 5, 8: 4, 9: 2, 10: 1, 11: 1, 12: 1}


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
        self.assertTrue(errors(self.s + "\nq = ((((1))))\n", self.d))


if __name__ == "__main__":
    unittest.main()
