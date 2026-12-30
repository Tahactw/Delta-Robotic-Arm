"""control.py identifier vowel clusters vs CONTROL.md anchors parity (#4336)."""
import ast
import hashlib
import json
import re
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
CLUSTER_COUNT = 1531
CLUSTER_HISTOGRAM = {'A': 4, 'O': 3, 'UE': 3, 'a': 395, 'ai': 4, 'au': 11, 'e': 541, 'eE': 1, 'ea': 19, 'ee': 7, 'i': 194, 'ia': 5, 'ie': 14, 'io': 26, 'o': 114, 'oa': 29, 'oi': 7, 'ou': 8, 'u': 78, 'ua': 10, 'ue': 24, 'ueE': 13, 'ui': 21}
CLUSTER_SHA256 = "48e8c6beb3e568e7eb21c59348d2322db7abcab76cd60010f568fa8d3a60e450"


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
        self.assertTrue(errors(self.s + "\naeiou = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
