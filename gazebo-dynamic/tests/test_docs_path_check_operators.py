"""docs_path_check.py operator tokens vs DOCS_AUDIT.md anchors parity (#3253)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
OP_COUNT = 156
OP_SHA256 = "3cb21c578ed95490ede9c430219c382d90340de751083270b8962207f1bef0aa"


def operators(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.OP]


def errors(script, doc):
    errs = []
    vals = operators(script)
    if len(vals) != OP_COUNT:
        errs.append(f"operator count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != OP_SHA256:
        errs.append("operator list drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = 1 + 2\n", self.d))


if __name__ == "__main__":
    unittest.main()
