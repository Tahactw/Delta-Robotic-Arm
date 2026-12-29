"""hw_interface_check.py AST edges vs HARDWARE_INTERFACE.md anchors parity (#3557)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
EDGE_COUNT = 737
EDGE_SHA256 = "3180355a61ce68cec98687d81a81d14a5512549a000213627814ca07b664a655"
EDGE_KINDS = 130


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
