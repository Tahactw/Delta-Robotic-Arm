"""config_check.py string tokens vs CONTROL.md anchors parity (#3348)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
STRING_COUNT = 139
STRING_SHA256 = "465e280cf7d450ba81ffce19d5e34204ce410cbafbcfc09ca20a4b60b5445fd5"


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
        self.assertTrue(errors(self.s + "\nq = 'x'\n", self.d))


if __name__ == "__main__":
    unittest.main()
