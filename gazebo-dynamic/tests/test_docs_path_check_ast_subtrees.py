"""docs_path_check.py AST subtree sizes vs DOCS_AUDIT.md anchors parity (#3616)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TOP_SUBTREES = [('Module', 370), ('FunctionDef', 125), ('FunctionDef', 106), ('FunctionDef', 89), ('For', 75), ('For', 72), ('Assign', 34), ('If', 33)]
SUBTREE_COUNT = 370
SUBTREE_SHA256 = "80190c2e233620dd3e73b6a18e0cd93849640a1316118d1ddd7ca90db62c2bab"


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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
