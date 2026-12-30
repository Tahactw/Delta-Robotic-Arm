"""control.py identifier consonant clusters vs CONTROL.md anchors parity (#4366)."""
import ast
import hashlib
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
CLUSTER_COUNT = 2264
DISTINCT_CLUSTERS = 117
CLUSTER_SHA256 = "9c701146ebece91dccb35d3ce9b7b858fbe915a24978ade6fc29c57a2c059ce3"


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def consonant_clusters(vals):
    out = []
    for v in vals:
        out += re.findall(r"[^aeiouAEIOU_0-9]+", v)
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    clusters = consonant_clusters(vals)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(clusters) != CLUSTER_COUNT or len(set(clusters)) != DISTINCT_CLUSTERS:
        errs.append("identifier consonant-cluster counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(clusters)).encode()).hexdigest()
    if digest != CLUSTER_SHA256:
        errs.append("identifier consonant-cluster distribution drifted; update pin")
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nbcdfg = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
