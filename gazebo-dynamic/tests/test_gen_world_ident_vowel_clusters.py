"""gen_world.py identifier vowel clusters vs README.md anchors parity (#4338)."""
import ast
import hashlib
import json
import re
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
CLUSTER_COUNT = 742
CLUSTER_HISTOGRAM = {'A': 3, 'Ao': 2, 'E': 13, 'Eo': 3, 'I': 2, 'O': 9, 'a': 213, 'au': 4, 'e': 158, 'ea': 1, 'ee': 9, 'eo': 4, 'i': 129, 'ia': 8, 'io': 6, 'o': 119, 'oa': 7, 'oi': 1, 'ou': 10, 'u': 34, 'ua': 6, 'ueE': 1}
CLUSTER_SHA256 = "532743b942b92575a50a20f6264a60048a57f6b11f46a4c4e9489f848226637b"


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
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\naeiou = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
