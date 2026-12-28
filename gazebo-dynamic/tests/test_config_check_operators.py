"""config_check.py operator tokens vs CONTROL.md anchors parity (#3255)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
OP_COUNT = 888
OP_SHA256 = "e60db9bd69e6cd3c0c461be1677d15a65c2fa472aea53a6bc4337f81ae6ee20d"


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
        self.assertTrue(errors(self.s + "\nq = 1 + 2\n", self.d))


if __name__ == "__main__":
    unittest.main()
