"""docs_path_check.py identifier quadgrams vs DOCS_AUDIT.md anchors parity (#4247)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
QUADGRAM_COUNT = 107
DISTINCT_QUADGRAMS = 107
QUADGRAM_SHA256 = "5338f7f76fd630c06d617cb5f655a5bc87dc14ada5985b31613ddd834e4134a0"
ROOT_COUNT = 41
ROOT_SHA256 = "2e38a10b6caf7a40a57b2bdcbcfa25d1b8cca41447b7d3bb40783f48a4ecd168"


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    quads = [" ".join(vals[i:i + 4]) for i in range(len(vals) - 3)]
    roots = sorted({q.split()[0] for q in quads})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(quads) != QUADGRAM_COUNT or len(set(quads)) != DISTINCT_QUADGRAMS:
        errs.append("identifier quadgram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(quads)).encode()).hexdigest()
    if digest != QUADGRAM_SHA256:
        errs.append("identifier quadgram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier quadgram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier quadgram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_quad = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
