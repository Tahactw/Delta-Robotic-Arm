"""hw_interface_check.py operator tokens vs HARDWARE_INTERFACE.md anchors parity (#3254)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
OP_COUNT = 365
OP_SHA256 = "f7c74fb69ebf687bb4d24cf1bb85df4c9be4968cf75550b1d2d08cfca1cf5e78"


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
        self.assertTrue(errors(self.s + "\nq = 1 + 2\n", self.d))


if __name__ == "__main__":
    unittest.main()
