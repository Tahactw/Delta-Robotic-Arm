"""hw_interface_check.py AST subtree heights vs HARDWARE_INTERFACE.md anchors parity (#3737)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
HEIGHT_COUNT = 738
TOP_HEIGHTS = [('Module', 15), ('FunctionDef', 14), ('Assign', 13), ('FunctionDef', 13), ('For', 12), ('IfExp', 12), ('Call', 11), ('FunctionDef', 11)]
HEIGHT_HISTOGRAM = {1: 332, 2: 160, 3: 85, 4: 53, 5: 38, 6: 24, 7: 15, 8: 8, 9: 7, 10: 6, 11: 4, 12: 2, 13: 2, 14: 1, 15: 1}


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
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = ((((1))))\n", self.d))


if __name__ == "__main__":
    unittest.main()
