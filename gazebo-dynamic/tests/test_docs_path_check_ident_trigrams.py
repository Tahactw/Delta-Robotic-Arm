"""docs_path_check.py identifier trigrams vs DOCS_AUDIT.md anchors parity (#4157)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
TRIGRAM_COUNT = 108
DISTINCT_TRIGRAMS = 107
TRIGRAM_SHA256 = "f581401747bfa9b89e94faf7515f6ec701fb6aab37c3da7d8ca68f2534175e2c"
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
    trigrams = [f"{vals[i]} {vals[i + 1]} {vals[i + 2]}"
                for i in range(len(vals) - 2)]
    roots = sorted({t.split()[0] for t in trigrams})
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if len(trigrams) != TRIGRAM_COUNT or len(set(trigrams)) != DISTINCT_TRIGRAMS:
        errs.append("identifier trigram counts drifted; update pin")
    digest = hashlib.sha256(json.dumps(sorted(trigrams)).encode()).hexdigest()
    if digest != TRIGRAM_SHA256:
        errs.append("identifier trigram set drifted; update pin deliberately")
    if len(roots) != ROOT_COUNT:
        errs.append("identifier trigram root count drifted; update pin")
    rdigest = hashlib.sha256(json.dumps(roots).encode()).hexdigest()
    if rdigest != ROOT_SHA256:
        errs.append("identifier trigram roots drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nzz_trigram = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
