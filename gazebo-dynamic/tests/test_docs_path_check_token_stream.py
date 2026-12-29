"""docs_path_check.py token stream vs DOCS_AUDIT.md anchors parity (#3466)."""
import hashlib
import io
import json
import tokenize
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TOKEN_COUNT = 401
TOKEN_SHA256 = "878ed45b894b7e522c01d3a566773bb281cb02c2ea98bff331c522ec02ff2bdd"
TOKEN_TYPES = {'COMMENT': 2, 'NL': 1, 'STRING': 23, 'NEWLINE': 33, 'NAME': 159, 'OP': 156, 'INDENT': 8, 'DEDENT': 8, 'NUMBER': 7, 'FSTRING_START': 1, 'FSTRING_MIDDLE': 1, 'FSTRING_END': 1, 'ENDMARKER': 1}


def token_stream(script):
    return [tokenize.tok_name[tok.type]
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)]


def errors(script, doc):
    errs = []
    vals = token_stream(script)
    if len(vals) != TOKEN_COUNT:
        errs.append(f"token stream count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != TOKEN_SHA256:
        errs.append("token stream drifted; update pin deliberately")
    if dict(Counter(vals)) != TOKEN_TYPES:
        errs.append("token type counts drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
