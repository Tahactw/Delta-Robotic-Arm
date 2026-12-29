"""config_check.py token stream vs CONTROL.md anchors parity (#3468)."""
import hashlib
import io
import json
import tokenize
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TOKEN_COUNT = 2261
TOKEN_SHA256 = "54c754b53c7234505b8ced025a1935c7d6b2ca32ccf62f838491378a004e5161"
TOKEN_TYPES = {'COMMENT': 13, 'NL': 109, 'STRING': 139, 'NEWLINE': 157, 'NAME': 716, 'OP': 888, 'NUMBER': 25, 'INDENT': 52, 'DEDENT': 52, 'FSTRING_START': 26, 'FSTRING_MIDDLE': 57, 'FSTRING_END': 26, 'ENDMARKER': 1}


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
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
