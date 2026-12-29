"""hw_interface_check.py AST subtree sizes vs HARDWARE_INTERFACE.md anchors parity (#3617)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TOP_SUBTREES = [('Module', 738), ('FunctionDef', 463), ('FunctionDef', 134), ('FunctionDef', 104), ('If', 99), ('FunctionDef', 90), ('If', 69), ('For', 58)]
SUBTREE_COUNT = 738
SUBTREE_SHA256 = "3454699547f097e079caa2e720b68c45ac091b9ff40a22f9b624da4c16c4be40"


def subtree_sizes(script):
    def size(node):
        return 1 + sum(size(c) for c in ast.iter_child_nodes(node))

    return sorted(((type(n).__name__, size(n))
                   for n in ast.walk(ast.parse(script))),
                  key=lambda x: (-x[1], x[0]))


def errors(script, doc):
    errs = []
    vals = subtree_sizes(script)
    if vals[:8] != TOP_SUBTREES:
        errs.append("AST top subtree sizes drifted; update pin deliberately")
    if len(vals) != SUBTREE_COUNT:
        errs.append(f"AST subtree count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != SUBTREE_SHA256:
        errs.append("AST subtree sizes drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
