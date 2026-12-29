"""config_check.py name tokens vs CONTROL.md anchors parity (#3285)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NAME_COUNT = 716
NAME_SHA256 = "8010ddd0dd557f63e7ab202b8452ff5da2c0ac77a8761a12bfaaf417bb67fc10"


def names(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NAME]


def errors(script, doc):
    errs = []
    vals = names(script)
    if len(vals) != NAME_COUNT:
        errs.append(f"name count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != NAME_SHA256:
        errs.append("name list drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = r\n", self.d))


if __name__ == "__main__":
    unittest.main()
