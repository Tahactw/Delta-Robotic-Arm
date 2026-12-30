"""docs_path_check.py identifier vowel clusters vs DOCS_AUDIT.md anchors parity (#4337)."""
import ast
import hashlib
import json
import re
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
CLUSTER_COUNT = 160
CLUSTER_HISTOGRAM = {'A': 2, 'E': 10, 'O': 2, 'a': 31, 'ai': 2, 'e': 39, 'ea': 7, 'i': 25, 'o': 31, 'oo': 8, 'ou': 3}
CLUSTER_SHA256 = "05fc13524a0de1749e15a2c4625ef6c421ea8afe3931d1eece878353edb808bf"


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def vowel_clusters(vals):
    out = []
    for v in vals:
        out += re.findall(r"[aeiouAEIOU]+", v)
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    clusters = vowel_clusters(vals)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(clusters) != CLUSTER_COUNT:
        errs.append("identifier vowel-cluster count drifted; update pin")
    if dict(sorted(Counter(clusters).items())) != CLUSTER_HISTOGRAM:
        errs.append("identifier vowel-cluster histogram drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(clusters)).encode()).hexdigest()
    if digest != CLUSTER_SHA256:
        errs.append("identifier vowel-cluster distribution drifted; update pin")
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
        self.assertTrue(errors(self.s + "\naeiou = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
