"""docs_path_check.py string tokens vs DOCS_AUDIT.md anchors parity (#3346)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
STRING_COUNT = 23
STRING_SHA256 = "427390353d85d0a0e81a5b271fdf9f2f2959376d1b17c8d37e183997a1b1f227"


def string_tokens(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.STRING]


def errors(script, doc):
    errs = []
    vals = string_tokens(script)
    if len(vals) != STRING_COUNT:
        errs.append(f"string token count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != STRING_SHA256:
        errs.append("string token list drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = 'x'\n", self.d))


if __name__ == "__main__":
    unittest.main()
