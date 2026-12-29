"""config_check.py AST edges vs CONTROL.md anchors parity (#3558)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
EDGE_COUNT = 1820
EDGE_SHA256 = "098586fb5262b77a611679a5b0028b7ff09133cb513c6d2a7cba442c40f52f19"
EDGE_KINDS = 168


def edge_kinds(script):
    return [f"{type(node).__name__}->{type(child).__name__}"
            for node in ast.walk(ast.parse(script))
            for child in ast.iter_child_nodes(node)]


def errors(script, doc):
    errs = []
    vals = edge_kinds(script)
    if len(vals) != EDGE_COUNT:
        errs.append(f"AST edge count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != EDGE_SHA256:
        errs.append("AST edges drifted; update pin deliberately")
    if len(set(vals)) != EDGE_KINDS:
        errs.append("AST edge kinds drifted; update pin deliberately")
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
