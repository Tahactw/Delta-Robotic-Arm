"""config_check.py AST subtree sizes vs CONTROL.md anchors parity (#3618)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TOP_SUBTREES = [('Module', 1821), ('FunctionDef', 688), ('FunctionDef', 340), ('FunctionDef', 274), ('FunctionDef', 122), ('FunctionDef', 114), ('ClassDef', 113), ('If', 98)]
SUBTREE_COUNT = 1821
SUBTREE_SHA256 = "f5083f2f5722d5bb104faa5c0e889c8af93f787c3c98a683cd20eb4ffb9bc9d9"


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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
