"""hw_interface_check.py name tokens vs HARDWARE_INTERFACE.md anchors parity (#3284)."""
import hashlib
import io
import json
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NAME_COUNT = 283
NAME_SHA256 = "91c1be1ba909ef93e7e61c0abc6bc53ca7d007adfc53c4b952c6c8571d748aa4"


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
        self.assertTrue(errors(self.s + "\nq = r\n", self.d))


if __name__ == "__main__":
    unittest.main()
