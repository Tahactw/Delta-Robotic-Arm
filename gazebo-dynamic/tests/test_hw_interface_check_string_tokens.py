"""hw_interface_check.py string tokens vs HARDWARE_INTERFACE.md anchors parity (#3347)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
STRING_COUNT = 52
STRING_SHA256 = "84e2c1bc45e04635d948a0b72c330ae0045b1e87f80ceb5e844ffb1d434ca310"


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
        self.assertTrue(errors(self.s + "\nq = 'x'\n", self.d))


if __name__ == "__main__":
    unittest.main()
