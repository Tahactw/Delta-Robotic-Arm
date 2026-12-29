"""hw_interface_check.py token stream vs HARDWARE_INTERFACE.md anchors parity (#3467)."""
import hashlib
import io
import json
import tokenize
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TOKEN_COUNT = 864
TOKEN_SHA256 = "55c0d286cc69e056ab2e76b3b18d3f54f13fa528254f6a9cbd6d460843b98515"
TOKEN_TYPES = {'COMMENT': 1, 'NL': 9, 'STRING': 52, 'NEWLINE': 64, 'NAME': 283, 'OP': 365, 'NUMBER': 17, 'INDENT': 22, 'FSTRING_START': 8, 'FSTRING_MIDDLE': 12, 'FSTRING_END': 8, 'DEDENT': 22, 'ENDMARKER': 1}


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
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
