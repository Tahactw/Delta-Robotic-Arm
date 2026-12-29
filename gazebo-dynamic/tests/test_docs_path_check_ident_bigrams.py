"""docs_path_check.py identifier bigrams vs DOCS_AUDIT.md anchors parity (#4126)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
BIGRAM_COUNT = 109
DISTINCT_BIGRAMS = 104
BIGRAM_SHA256 = "a3f3e6522c4fe49f833fc80bab7b2da346cd7c9de846680cb164d4b592a86a14"
ROOT_COUNT = 42
ROOT_SHA256 = "4a8264c4fed8f7bbefffc5b6343b4765d75b0a19286af0e85c0508d5c241e322"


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
    bigrams = [f"{vals[i]} {vals[i + 1]}" for i in range(len(vals) - 1)]
    roots = sorted({b.split()[0] for b in bigrams})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(bigrams) != BIGRAM_COUNT or len(set(bigrams)) != DISTINCT_BIGRAMS:
        errs.append("identifier bigram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(bigrams)).encode()).hexdigest()
    if digest != BIGRAM_SHA256:
        errs.append("identifier bigram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier bigram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier bigram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_bigram = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
