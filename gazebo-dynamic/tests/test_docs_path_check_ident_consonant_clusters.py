"""docs_path_check.py identifier consonant clusters vs DOCS_AUDIT.md anchors parity (#4367)."""
import ast
import hashlib
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
CLUSTER_COUNT = 240
DISTINCT_CLUSTERS = 50
CLUSTER_SHA256 = "c352124a1fd7c44356c12be395c4b30ffc43fd7ab65aef2a997845fb107a02ae"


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
        self.assertTrue(errors(self.s + "\nbcdfg = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
